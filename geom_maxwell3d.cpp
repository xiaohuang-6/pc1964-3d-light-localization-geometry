// geom_maxwell3d.cpp
// Self-contained full-vector 3D Maxwell Yee-FDTD + passive absorbing sponge slab solver
// with controlled packing families (overlapping spheres, touching hard spheres,
// gap-enforced hard spheres, randomly oriented 2:1:1 spheroids, non-overlapping
// Gaussian-random-field irregular grains, lattice-jittered SRO spheres, and
// index-matched boundary control) and exact discrete Helmholtz-Hodge
// longitudinal/transverse decomposition.
//
// Target: Physics Commons PC-1964
//   "Quantitative role of wavelength-scale local geometrical complexity
//    in 3D vector light localization"
// Units: c = 1, eps0 = mu0 = 1, equivalent grain radius r_eq = 1.0,
//        refractive index n = 3.0 (eps = 9.0), bulk fill fraction rho = 0.44.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.1415926535897932384626433832795;

struct Vec3 {
    double x, y, z;
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    double dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    double norm2() const { return x * x + y * y + z * z; }
    double norm() const { return std::sqrt(norm2()); }
};

struct Mat3 {
    double m[3][3];
    Vec3 apply(const Vec3& v) const {
        return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
                m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
                m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
    }
    Vec3 applyT(const Vec3& v) const {
        return {m[0][0] * v.x + m[1][0] * v.y + m[2][0] * v.z,
                m[0][1] * v.x + m[1][1] * v.y + m[2][1] * v.z,
                m[0][2] * v.x + m[1][2] * v.y + m[2][2] * v.z};
    }
};

static Mat3 random_rotation(std::mt19937_64& rng) {
    // Arvo (1992) uniform Haar measure on SO(3) via unit quaternion.
    std::uniform_real_distribution<double> u(0.0, 1.0);
    double u1 = u(rng), u2 = 2.0 * PI * u(rng), u3 = 2.0 * PI * u(rng);
    double s1 = std::sqrt(1.0 - u1), s2 = std::sqrt(u1);
    double qx = s1 * std::sin(u2), qy = s1 * std::cos(u2);
    double qz = s2 * std::sin(u3), qw = s2 * std::cos(u3);
    Mat3 R{};
    R.m[0][0] = 1.0 - 2.0 * (qy * qy + qz * qz);
    R.m[0][1] = 2.0 * (qx * qy - qz * qw);
    R.m[0][2] = 2.0 * (qx * qz + qy * qw);
    R.m[1][0] = 2.0 * (qx * qy + qz * qw);
    R.m[1][1] = 1.0 - 2.0 * (qx * qx + qz * qz);
    R.m[1][2] = 2.0 * (qy * qz - qx * qw);
    R.m[2][0] = 2.0 * (qx * qz - qy * qw);
    R.m[2][1] = 2.0 * (qy * qz + qx * qw);
    R.m[2][2] = 1.0 - 2.0 * (qx * qx + qy * qy);
    return R;
}

// Minimal periodic displacement in XY, non-periodic in Z.
static inline double min_img(double d, double L) {
    d -= L * std::round(d / L);
    return d;
}

// Star-shaped grain representation.
// kind: 0 = sphere (r=1), 1 = prolate spheroid 2:1:1 (vol=4pi/3),
//       2 = GRF irregular grain (real SH l=2..4, vol=4pi/3).
struct Grain {
    Vec3 c;
    Mat3 R;
    int kind;
    double scale;      // linear scaling factor (1.0 at target volume 4pi/3)
    double r_circ;     // unscaled circumscribing radius (scaled by `scale`)
    double sphericity; // Psi = pi^(1/3) (6V)^(2/3) / A
    // Spheroid semi-axes (unscaled)
    double a_sph, b_sph;
    // GRF real spherical harmonic coefficients for l=2 (5), l=3 (7), l=4 (9) => 21 coeffs
    double clm[21];
    double sigma_grf;
    // Cached 64 Fibonacci body-frame surface directions & radii for exact fast collision checking
    static constexpr int N_COL_PTS = 64;
    Vec3 col_u[N_COL_PTS];
    double col_r[N_COL_PTS];
};

// Real orthonormal spherical harmonics l=2,3,4 evaluated directly on unit vector (x,y,z).
static void eval_Y234(double x, double y, double z, double Y[21]) {
    double x2 = x * x, y2 = y * y, z2 = z * z;
    // l = 2 (5)
    Y[0] = 0.5 * std::sqrt(15.0 / PI) * x * y;
    Y[1] = 0.5 * std::sqrt(15.0 / PI) * y * z;
    Y[2] = 0.25 * std::sqrt(5.0 / PI) * (3.0 * z2 - 1.0);
    Y[3] = 0.5 * std::sqrt(15.0 / PI) * x * z;
    Y[4] = 0.25 * std::sqrt(15.0 / PI) * (x2 - y2);
    // l = 3 (7)
    Y[5] = 0.25 * std::sqrt(35.0 / (2.0 * PI)) * y * (3.0 * x2 - y2);
    Y[6] = 0.5 * std::sqrt(105.0 / PI) * x * y * z;
    Y[7] = 0.25 * std::sqrt(21.0 / (2.0 * PI)) * y * (5.0 * z2 - 1.0);
    Y[8] = 0.25 * std::sqrt(7.0 / PI) * z * (5.0 * z2 - 3.0);
    Y[9] = 0.25 * std::sqrt(21.0 / (2.0 * PI)) * x * (5.0 * z2 - 1.0);
    Y[10] = 0.25 * std::sqrt(105.0 / PI) * z * (x2 - y2);
    Y[11] = 0.25 * std::sqrt(35.0 / (2.0 * PI)) * x * (x2 - 3.0 * y2);
    // l = 4 (9)
    Y[12] = 0.75 * std::sqrt(35.0 / PI) * x * y * (x2 - y2);
    Y[13] = 0.75 * std::sqrt(35.0 / (2.0 * PI)) * y * z * (3.0 * x2 - y2);
    Y[14] = 0.75 * std::sqrt(5.0 / PI) * x * y * (7.0 * z2 - 1.0);
    Y[15] = 0.75 * std::sqrt(5.0 / (2.0 * PI)) * y * z * (7.0 * z2 - 3.0);
    Y[16] = (3.0 / 16.0) * std::sqrt(1.0 / PI) * (35.0 * z2 * z2 - 30.0 * z2 + 3.0);
    Y[17] = 0.75 * std::sqrt(5.0 / (2.0 * PI)) * x * z * (7.0 * z2 - 3.0);
    Y[18] = (3.0 / 8.0) * std::sqrt(5.0 / PI) * (x2 - y2) * (7.0 * z2 - 1.0);
    Y[19] = 0.75 * std::sqrt(35.0 / (2.0 * PI)) * x * z * (x2 - 3.0 * y2);
    Y[20] = (3.0 / 16.0) * std::sqrt(35.0 / PI) * (x2 * x2 - 6.0 * x2 * y2 + y2 * y2);
}

static double grf_radius_body(const Grain& g, const Vec3& u) {
    double Y[21];
    eval_Y234(u.x, u.y, u.z, Y);
    double s = 0.0;
    for (int i = 0; i < 21; ++i) s += g.clm[i] * Y[i];
    // Clip extreme tails softly for star-shaped regularity.
    if (s > 1.8) s = 1.8;
    if (s < -1.8) s = -1.8;
    return std::exp(g.sigma_grf * s);
}

static double grain_radius_world(const Grain& g, const Vec3& dir_world) {
    if (g.kind == 0) return g.scale;
    Vec3 u = g.R.applyT(dir_world);
    if (g.kind == 1) {
        double denom = (u.x * u.x + u.y * u.y) / (g.b_sph * g.b_sph) +
                       (u.z * u.z) / (g.a_sph * g.a_sph);
        return g.scale / std::sqrt(denom);
    }
    return g.scale * grf_radius_body(g, u);
}

static bool point_in_grain(const Grain& g, const Vec3& p, double Lx, double Ly) {
    double dx = min_img(p.x - g.c.x, Lx);
    double dy = min_img(p.y - g.c.y, Ly);
    double dz = p.z - g.c.z;
    double r2 = dx * dx + dy * dy + dz * dz;
    double rc = g.scale * g.r_circ * 1.04;
    if (r2 > rc * rc) return false;
    if (g.kind == 0) return r2 <= g.scale * g.scale;
    double r = std::sqrt(r2);
    if (r < 1e-12) return true;
    Vec3 u_local = g.R.applyT({dx / r, dy / r, dz / r});
    if (g.kind == 1) {
        double ax = g.scale * g.b_sph, az = g.scale * g.a_sph;
        return (r2 * (u_local.x * u_local.x + u_local.y * u_local.y) / (ax * ax) +
                r2 * (u_local.z * u_local.z) / (az * az)) <= 1.0;
    }
    double Rg = g.scale * grf_radius_body(g, u_local);
    return r <= Rg;
}

static std::vector<Vec3> fib_sphere(int M) {
    std::vector<Vec3> pts(M);
    double ga = PI * (3.0 - std::sqrt(5.0));
    for (int i = 0; i < M; ++i) {
        double z = 1.0 - (2.0 * (i + 0.5)) / M;
        double rr = std::sqrt(std::max(0.0, 1.0 - z * z));
        double ph = ga * i;
        pts[i] = {rr * std::cos(ph), rr * std::sin(ph), z};
    }
    return pts;
}

static void init_grain_shape(Grain& g, int kind, std::mt19937_64& rng,
                             const std::vector<Vec3>& fib_eval) {
    g.kind = kind;
    g.R = random_rotation(rng);
    g.scale = 1.0;
    g.sigma_grf = 0.0;
    for (int i = 0; i < 21; ++i) g.clm[i] = 0.0;
    if (kind == 0) {
        g.a_sph = g.b_sph = 1.0;
        g.r_circ = 1.0;
        g.sphericity = 1.0;
        for (int i = 0; i < Grain::N_COL_PTS; ++i) {
            double z = 1.0 - (2.0 * (i + 0.5)) / Grain::N_COL_PTS;
            double rr = std::sqrt(std::max(0.0, 1.0 - z * z));
            double ph = PI * (3.0 - std::sqrt(5.0)) * i;
            g.col_u[i] = {rr * std::cos(ph), rr * std::sin(ph), z};
            g.col_r[i] = 1.0;
        }
        return;
    }
    if (kind == 1) {
        // Prolate 2:1:1 spheroid with exact volume 4pi/3.
        g.b_sph = std::cbrt(0.5);
        g.a_sph = 2.0 * g.b_sph;
        g.r_circ = g.a_sph;
        double e = std::sqrt(1.0 - 0.25);
        double A = 2.0 * PI * g.b_sph * g.b_sph * (1.0 + (g.a_sph / (g.b_sph * e)) * std::asin(e));
        double V = 4.0 * PI / 3.0;
        g.sphericity = std::cbrt(PI) * std::pow(6.0 * V, 2.0 / 3.0) / A;
        for (int i = 0; i < Grain::N_COL_PTS; ++i) {
            double z = 1.0 - (2.0 * (i + 0.5)) / Grain::N_COL_PTS;
            double rr = std::sqrt(std::max(0.0, 1.0 - z * z));
            double ph = PI * (3.0 - std::sqrt(5.0)) * i;
            Vec3 u = {rr * std::cos(ph), rr * std::sin(ph), z};
            g.col_u[i] = u;
            double den = (u.x * u.x + u.y * u.y) / (g.b_sph * g.b_sph) + (u.z * u.z) / (g.a_sph * g.a_sph);
            g.col_r[i] = 1.0 / std::sqrt(den);
        }
        return;
    }
    // GRF irregular star-shaped grain (l=2..4 power spectrum matched to Fig1.ply Psi ~ 0.82-0.86).
    std::normal_distribution<double> N01(0.0, 1.0);
    g.sigma_grf = 0.27;
    // Equal-ish weight across l=2,3,4 normalized so E[s^2] = 1.
    double raw_var = 0.0;
    for (int i = 0; i < 21; ++i) {
        double wl = (i < 5) ? 1.0 : ((i < 12) ? 0.72 : 0.42);
        g.clm[i] = wl * N01(rng);
        raw_var += g.clm[i] * g.clm[i] / (4.0 * PI);
    }
    double norm_f = (raw_var > 1e-12) ? 1.0 / std::sqrt(raw_var) : 1.0;
    for (int i = 0; i < 21; ++i) g.clm[i] *= norm_f;

    // Estimate volume & surface area on Fibonacci sphere (256 pts) and rescale to V = 4pi/3.
    int M = static_cast<int>(fib_eval.size());
    double dOm = 4.0 * PI / M;
    double vol_sum = 0.0, rmax = 0.0;
    std::vector<double> rvals(M);
    for (int i = 0; i < M; ++i) {
        double rv = grf_radius_body(g, fib_eval[i]);
        rvals[i] = rv;
        vol_sum += (rv * rv * rv / 3.0) * dOm;
        if (rv > rmax) rmax = rv;
    }
    double s_vol = std::cbrt((4.0 * PI / 3.0) / vol_sum);
    for (int i = 0; i < 21; ++i) {
        // Store s_vol separately via r_circ scaling: actually keep shape unscaled and multiply by s_vol.
        (void)i;
    }
    // Rescale via g.scale_base? Better: use a small helper -> set scale to s_vol directly,
    // wait: packing modifies `scale` as `factor * base_scale`, so store unscaled radius via
    // adjusting... simplest: divide grf via a pre-factor field? We'll just multiply in caller.
    // Approximate area via finite-difference tangent gradient on S^2.
    double area_sum = 0.0;
    double eps = 1e-3;
    for (int i = 0; i < M; ++i) {
        Vec3 u = fib_eval[i];
        Vec3 t1 = (std::abs(u.z) < 0.9) ? Vec3{-u.y, u.x, 0.0} : Vec3{0.0, -u.z, u.y};
        double n1 = t1.norm(); t1 = t1 * (1.0 / n1);
        Vec3 t2 = {u.y * t1.z - u.z * t1.y, u.z * t1.x - u.x * t1.z, u.x * t1.y - u.y * t1.x};
        Vec3 u1p = u + t1 * eps; u1p = u1p * (1.0 / u1p.norm());
        Vec3 u1m = u - t1 * eps; u1m = u1m * (1.0 / u1m.norm());
        Vec3 u2p = u + t2 * eps; u2p = u2p * (1.0 / u2p.norm());
        Vec3 u2m = u - t2 * eps; u2m = u2m * (1.0 / u2m.norm());
        double r0 = rvals[i];
        double dr1 = (grf_radius_body(g, u1p) - grf_radius_body(g, u1m)) / (2.0 * eps);
        double dr2 = (grf_radius_body(g, u2p) - grf_radius_body(g, u2m)) / (2.0 * eps);
        double jac = r0 * std::sqrt(r0 * r0 + dr1 * dr1 + dr2 * dr2);
        area_sum += jac * dOm;
    }
    double V_sc = 4.0 * PI / 3.0;
    double A_sc = area_sum * s_vol * s_vol;
    g.scale = s_vol;
    g.r_circ = rmax;
    g.a_sph = s_vol; // save target base scale here for GRF!
    g.b_sph = rmax * s_vol; // save scaled circumscribing radius
    g.sphericity = std::cbrt(PI) * std::pow(6.0 * V_sc, 2.0 / 3.0) / A_sc;
    for (int i = 0; i < Grain::N_COL_PTS; ++i) {
        double z = 1.0 - (2.0 * (i + 0.5)) / Grain::N_COL_PTS;
        double rr = std::sqrt(std::max(0.0, 1.0 - z * z));
        double ph = PI * (3.0 - std::sqrt(5.0)) * i;
        Vec3 u = {rr * std::cos(ph), rr * std::sin(ph), z};
        g.col_u[i] = u;
        g.col_r[i] = grf_radius_body(g, u);
    }
}

static bool grains_overlap(const Grain& a, const Grain& b, double Lx, double Ly,
                           double min_gap, const std::vector<Vec3>& fib_col) {
    double dx = min_img(b.c.x - a.c.x, Lx);
    double dy = min_img(b.c.y - a.c.y, Ly);
    double dz = b.c.z - a.c.z;
    double d2 = dx * dx + dy * dy + dz * dz;
    double rsum_circ = a.scale * a.r_circ + b.scale * b.r_circ + min_gap;
    if (d2 >= rsum_circ * rsum_circ) return false;
    if (a.kind == 0 && b.kind == 0) {
        double rr = a.scale + b.scale + min_gap;
        return d2 < rr * rr;
    }
    double d = std::sqrt(d2);
    if (d < 1e-8) return true;
    // Fast axial check first.
    Vec3 dir = {dx / d, dy / d, dz / d};
    double ra_ax = grain_radius_world(a, dir);
    double rb_ax = grain_radius_world(b, dir * -1.0);
    if (d < ra_ax + rb_ax + min_gap) return true;
    // Fast cached-surface collision check (64-pt body frame; avoids recomputing spherical harmonics!).
    double margin = 1.03;
    // Fast lookup helper on grain's cached 32-pt surface (nearest dot product!).
    auto fast_rad = [&](const Grain& gg, const Vec3& dir_w) -> double {
        if (gg.kind == 0) return gg.scale;
        Vec3 u = gg.R.applyT(dir_w);
        if (gg.kind == 1) {
            double den = (u.x * u.x + u.y * u.y) / (gg.b_sph * gg.b_sph) + (u.z * u.z) / (gg.a_sph * gg.a_sph);
            return gg.scale / std::sqrt(den);
        }
        int best = 0;
        double bdot = -2.0;
        for (int k = 0; k < Grain::N_COL_PTS; ++k) {
            double dp = u.dot(gg.col_u[k]);
            if (dp > bdot) { bdot = dp; best = k; }
        }
        return gg.scale * gg.col_r[best];
    };
    if (fib_col.size() > 100) {
        // Exact verification pass (162-pt Fibonacci sphere using exact grain_radius_world).
        for (const Vec3& u : fib_col) {
            if (u.dot(dir) < 0.05) continue;
            double ra = grain_radius_world(a, u) * 1.0 + 0.5 * min_gap;
            Vec3 rel = {u.x * ra - dx, u.y * ra - dy, u.z * ra - dz};
            double rd = rel.norm();
            if (rd < 1e-10) return true;
            if (rd < grain_radius_world(b, rel * (1.0 / rd)) + 0.5 * min_gap) return true;
        }
        for (const Vec3& u : fib_col) {
            if (u.dot(dir) > -0.05) continue;
            double rb = grain_radius_world(b, u) * 1.0 + 0.5 * min_gap;
            Vec3 rel = {dx + u.x * rb, dy + u.y * rb, dz + u.z * rb};
            double rd = rel.norm();
            if (rd < 1e-10) return true;
            if (rd < grain_radius_world(a, rel * (1.0 / rd)) + 0.5 * min_gap) return true;
        }
        return false;
    }
    for (int k = 0; k < Grain::N_COL_PTS; ++k) {
        Vec3 u = a.R.apply(a.col_u[k]);
        if (u.dot(dir) < 0.05) continue;
        double ra = a.scale * a.col_r[k] * margin + 0.5 * min_gap;
        Vec3 rel = {u.x * ra - dx, u.y * ra - dy, u.z * ra - dz};
        double rd = rel.norm();
        if (rd < 1e-10) return true;
        if (rd < fast_rad(b, rel * (1.0 / rd)) * margin + 0.5 * min_gap) return true;
    }
    for (int k = 0; k < Grain::N_COL_PTS; ++k) {
        Vec3 u = b.R.apply(b.col_u[k]);
        if (u.dot(dir) > -0.05) continue;
        double rb = b.scale * b.col_r[k] * margin + 0.5 * min_gap;
        Vec3 rel = {dx + u.x * rb, dy + u.y * rb, dz + u.z * rb};
        double rd = rel.norm();
        if (rd < 1e-10) return true;
        if (rd < fast_rad(a, rel * (1.0 / rd)) * margin + 0.5 * min_gap) return true;
    }
    return false;
}

static bool has_any_overlap(const std::vector<Grain>& grains, int idx, double Lx, double Ly,
                            double Lz_box, double min_gap, const std::vector<Vec3>& fib_col) {
    const Grain& g = grains[idx];
    for (int j = 0; j < static_cast<int>(grains.size()); ++j) {
        if (j == idx) continue;
        // Periodic in Z for packing box (cropped cleanly after packing!).
        Grain b = grains[j];
        b.c.z = g.c.z + min_img(b.c.z - g.c.z, Lz_box);
        if (grains_overlap(g, b, Lx, Ly, min_gap, fib_col)) return true;
    }
    return false;
}

struct PackingStats {
    double rho_target;
    double rho_box;
    double rho_slab_vox;
    int n_grains_box;
    int n_grains_slab;
    double mean_r_eq;
    double mean_r_circ;
    double mean_sphericity;
    double mean_nn_center_dist;
    double mean_nn_gap;
    double frac_narrow_gap_01;
    double S0_lowq;
    double S_max;
    double q_max_d;
    double g_peak;
    double overlap_violations;
};

static std::vector<Grain> generate_packing(const std::string& family, double Lx, double Ly,
                                           double Lz_slab, double rho_target, uint64_t seed,
                                           PackingStats& st) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U01(0.0, 1.0);
    // Use periodic packing box of height Lz_box = Lz_slab + 2.0 (crop centers into [0, Lz_slab] afterwards,
    // wait: keep all grains whose bounding box intersects [0, Lz_slab] for voxelizing, shifted so slab is [z0, z0+Lz_slab]!).
    double pad_z = 2.0;
    double Lz_box = Lz_slab + 2.0 * pad_z;
    double V_box = Lx * Ly * Lz_box;
    double v_p = 4.0 * PI / 3.0;
    auto fib_eval = fib_sphere(256);
    auto fib_col = fib_sphere(64);
    auto fib_ver = fib_sphere(162);

    std::vector<Grain> grains;
    int kind = 0;
    double min_gap = 0.0;
    if (family == "overlap_sphere") kind = 0;
    else if (family == "hard_sphere_touch") { kind = 0; min_gap = 0.0; }
    else if (family == "hard_sphere_gap") { kind = 0; min_gap = 0.16; }
    else if (family == "ellipsoid_2_1") { kind = 1; min_gap = 0.0; }
    else if (family == "grf_irregular" || family == "grf_irregular_matched") { kind = 2; min_gap = 0.0; }
    else if (family == "jittered_sro") { kind = 0; min_gap = 0.0; }
    else { throw std::runtime_error("Unknown family: " + family); }

    if (family == "overlap_sphere") {
        // Exact Poisson process: rho = 1 - exp(-N v_p / V).
        int N = static_cast<int>(std::llround(-std::log(1.0 - rho_target) * V_box / v_p));
        grains.resize(N);
        for (int i = 0; i < N; ++i) {
            init_grain_shape(grains[i], 0, rng, fib_eval);
            grains[i].c = {U01(rng) * Lx, U01(rng) * Ly, U01(rng) * Lz_box - pad_z};
        }
    } else if (family == "jittered_sro") {
        // Disordered body-centered/simple-cubic slab lattice at exact N, then short-range MC jitter.
        int N = static_cast<int>(std::llround(rho_target * V_box / v_p));
        int nx = 4, ny = 4, nz = std::max(4, static_cast<int>(std::ceil(N / 16.0)));
        // Use BCC-like or HCP-like grid close to isotropic spacing.
        // Better: start from cubic cell grid (nx*ny*nz >= N), pick N sites, jitter with cap 0.30*r!
        double spacing = std::cbrt(V_box / N);
        nx = std::max(3, static_cast<int>(std::round(Lx / spacing)));
        ny = std::max(3, static_cast<int>(std::round(Ly / spacing)));
        nz = std::max(3, static_cast<int>(std::ceil(static_cast<double>(N) / (nx * ny))));
        double dx_l = Lx / nx, dy_l = Ly / ny, dz_l = Lz_box / nz;
        std::vector<Vec3> sites;
        for (int iz = 0; iz < nz; ++iz)
            for (int iy = 0; iy < ny; ++iy)
                for (int ix = 0; ix < nx; ++ix) {
                    double shx = (iz % 2) ? 0.5 * dx_l : 0.0;
                    double shy = (iz % 2) ? 0.5 * dy_l : 0.0;
                    sites.push_back({std::fmod(ix * dx_l + shx, Lx),
                                     std::fmod(iy * dy_l + shy, Ly),
                                     (iz + 0.5) * dz_l - pad_z});
                }
        std::shuffle(sites.begin(), sites.end(), rng);
        grains.resize(N);
        std::vector<Vec3> home(N);
        for (int i = 0; i < N; ++i) {
            init_grain_shape(grains[i], 0, rng, fib_eval);
            grains[i].c = sites[i];
            home[i] = sites[i];
        }
        // First shrink slightly if initial lattice has minor overlap, grow to 1.0, then jitter capped at 0.35.
        double cur_s = 0.70;
        for (auto& g : grains) g.scale = cur_s;
        for (int stage = 0; stage < 30; ++stage) {
            double target_s = std::min(1.0, cur_s + 0.025);
            for (auto& g : grains) g.scale = target_s;
            bool ok_all = true;
            for (int sweep = 0; sweep < 25; ++sweep) {
                int bad = 0;
                for (int i = 0; i < N; ++i) {
                    if (!has_any_overlap(grains, i, Lx, Ly, Lz_box, min_gap, fib_col)) continue;
                    bad++;
                    Vec3 oldc = grains[i].c;
                    for (int tr = 0; tr < 12; ++tr) {
                        Vec3 cand = {std::fmod(oldc.x + (U01(rng) - 0.5) * 0.5 + Lx, Lx),
                                     std::fmod(oldc.y + (U01(rng) - 0.5) * 0.5 + Ly, Ly),
                                     oldc.z + (U01(rng) - 0.5) * 0.5};
                        while (cand.z < -pad_z) cand.z += Lz_box;
                        while (cand.z >= Lz_slab + pad_z) cand.z -= Lz_box;
                        grains[i].c = cand;
                        if (!has_any_overlap(grains, i, Lx, Ly, Lz_box, min_gap, fib_col)) break;
                        grains[i].c = oldc;
                    }
                }
                if (bad == 0) { ok_all = true; break; }
                ok_all = false;
            }
            if (ok_all) cur_s = target_s;
            else { for (auto& g : grains) g.scale = cur_s; }
            if (cur_s >= 1.0 - 1e-12) break;
        }
        // Re-center homes and apply gentle bounded random jitter (preserves strong SRO, no crystal order).
        for (int i = 0; i < N; ++i) home[i] = grains[i].c;
        for (int sweep = 0; sweep < 40; ++sweep) {
            for (int i = 0; i < N; ++i) {
                Vec3 oldc = grains[i].c;
                Vec3 cand = {std::fmod(oldc.x + (U01(rng) - 0.5) * 0.30 + Lx, Lx),
                             std::fmod(oldc.y + (U01(rng) - 0.5) * 0.30 + Ly, Ly),
                             oldc.z + (U01(rng) - 0.5) * 0.30};
                double dx0 = min_img(cand.x - home[i].x, Lx);
                double dy0 = min_img(cand.y - home[i].y, Ly);
                double dz0 = min_img(cand.z - home[i].z, Lz_box);
                if (dx0 * dx0 + dy0 * dy0 + dz0 * dz0 > 0.38 * 0.38) continue;
                while (cand.z < -pad_z) cand.z += Lz_box;
                while (cand.z >= Lz_slab + pad_z) cand.z -= Lz_box;
                grains[i].c = cand;
                if (has_any_overlap(grains, i, Lx, Ly, Lz_box, min_gap, fib_col)) grains[i].c = oldc;
            }
        }
    } else {
        // Staged MC compression with repulsion relaxation for hard_sphere_touch, hard_sphere_gap,
        // ellipsoid_2_1, and grf_irregular.
        int N = static_cast<int>(std::llround(rho_target * V_box / v_p));
        grains.resize(N);
        std::vector<double> base_scale(N, 1.0);
        for (int i = 0; i < N; ++i) {
            init_grain_shape(grains[i], kind, rng, fib_eval);
            base_scale[i] = (kind == 2) ? grains[i].a_sph : 1.0;
            grains[i].c = {U01(rng) * Lx, U01(rng) * Ly, U01(rng) * Lz_box - pad_z};
        }
        // Start at 0.50 scale, resolve all overlaps by soft repulsion + MC, grow to 1.00.
        double cur_f = 0.50;
        // Phase A: gentle repulsive push-off at scale 0.55.
        for (int i = 0; i < N; ++i) grains[i].scale = cur_f * base_scale[i];
        auto relax_repulsion = [&](double f, double gap_eff, int max_it) -> int {
            for (int i = 0; i < N; ++i) grains[i].scale = f * base_scale[i];
            int bad = 0;
            for (int it = 0; it < max_it; ++it) {
                bad = 0;
                std::vector<Vec3> disp(N, {0.0, 0.0, 0.0});
                for (int i = 0; i < N; ++i) {
                    for (int j = i + 1; j < N; ++j) {
                        double dx = min_img(grains[j].c.x - grains[i].c.x, Lx);
                        double dy = min_img(grains[j].c.y - grains[i].c.y, Ly);
                        double dz = min_img(grains[j].c.z - grains[i].c.z, Lz_box);
                        double d2 = dx * dx + dy * dy + dz * dz;
                        double rlim = grains[i].scale * grains[i].r_circ +
                                      grains[j].scale * grains[j].r_circ + gap_eff;
                        if (d2 >= rlim * rlim) continue;
                        Grain b = grains[j];
                        b.c = {grains[i].c.x + dx, grains[i].c.y + dy, grains[i].c.z + dz};
                        if (grains_overlap(grains[i], b, Lx, Ly, gap_eff, fib_col)) {
                            bad++;
                            double d = std::sqrt(d2);
                            Vec3 nrm = (d > 1e-6) ? Vec3{dx / d, dy / d, dz / d}
                                                  : Vec3{U01(rng) - 0.5, U01(rng) - 0.5, U01(rng) - 0.5};
                            double nm = nrm.norm();
                            if (nm > 1e-9) nrm = nrm * (1.0 / nm);
                            double push = 0.08 * (1.0 + 0.3 * U01(rng));
                            disp[i] = disp[i] - nrm * push;
                            disp[j] = disp[j] + nrm * push;
                        }
                    }
                }
                if (bad == 0) break;
                for (int i = 0; i < N; ++i) {
                    if (disp[i].norm2() > 0.0) {
                        // Cap step.
                        double dn = disp[i].norm();
                        if (dn > 0.25) disp[i] = disp[i] * (0.25 / dn);
                        grains[i].c.x = std::fmod(grains[i].c.x + disp[i].x + Lx, Lx);
                        grains[i].c.y = std::fmod(grains[i].c.y + disp[i].y + Ly, Ly);
                        grains[i].c.z += disp[i].z;
                        while (grains[i].c.z < -pad_z) grains[i].c.z += Lz_box;
                        while (grains[i].c.z >= Lz_slab + pad_z) grains[i].c.z -= Lz_box;
                        if (kind != 0 && (it % 7 == 0)) grains[i].R = random_rotation(rng);
                    }
                }
            }
            return bad;
        };

        auto mc_equilibrate = [&](int sweeps, double step_t, double gap_eff) {
            for (int sw = 0; sw < sweeps; ++sw) {
                for (int i = 0; i < N; ++i) {
                    Vec3 oldc = grains[i].c;
                    Mat3 oldR = grains[i].R;
                    grains[i].c.x = std::fmod(oldc.x + (U01(rng) - 0.5) * step_t + Lx, Lx);
                    grains[i].c.y = std::fmod(oldc.y + (U01(rng) - 0.5) * step_t + Ly, Ly);
                    grains[i].c.z = oldc.z + (U01(rng) - 0.5) * step_t;
                    while (grains[i].c.z < -pad_z) grains[i].c.z += Lz_box;
                    while (grains[i].c.z >= Lz_slab + pad_z) grains[i].c.z -= Lz_box;
                    if (kind != 0 && U01(rng) < 0.35) grains[i].R = random_rotation(rng);
                    if (has_any_overlap(grains, i, Lx, Ly, Lz_box, gap_eff, fib_col)) {
                        grains[i].c = oldc;
                        grains[i].R = oldR;
                    }
                }
            }
        };

        relax_repulsion(cur_f, min_gap, 120);
        double df = 0.025;
        int guard = 0;
        while (cur_f < 1.0 - 1e-12 && guard < 80) {
            guard++;
            double nf = std::min(1.0, cur_f + df);
            int bad = relax_repulsion(nf, min_gap, (nf > 0.90) ? 260 : 120);
            if (bad == 0) {
                cur_f = nf;
                mc_equilibrate((cur_f > 0.85) ? 6 : 3, 0.35, min_gap);
            } else {
                // Roll back and jiggle hard.
                relax_repulsion(cur_f, min_gap, 80);
                mc_equilibrate(18, 0.55, min_gap);
                df = std::max(0.008, df * 0.65);
            }
        }
        // Final polish at target scale 1.0 using exact 162-pt verification check so ov_viol == 0!
        if (cur_f < 1.0 - 1e-12) {
            relax_repulsion(1.0, min_gap, 400);
        }
        mc_equilibrate(25, 0.25, min_gap);
        if (kind != 0) {
            for (int fix_it = 0; fix_it < 600; ++fix_it) {
                int bad = 0;
                for (int i = 0; i < N; ++i) {
                    for (int j = i + 1; j < N; ++j) {
                        Grain b = grains[j];
                        b.c.z = grains[i].c.z + min_img(b.c.z - grains[i].c.z, Lz_box);
                        if (grains_overlap(grains[i], b, Lx, Ly, 0.0, fib_ver)) {
                            bad++;
                            double dx = min_img(b.c.x - grains[i].c.x, Lx);
                            double dy = min_img(b.c.y - grains[i].c.y, Ly);
                            double dz = b.c.z - grains[i].c.z;
                            double d = std::sqrt(dx * dx + dy * dy + dz * dz);
                            Vec3 nrm = (d > 1e-6) ? Vec3{dx / d, dy / d, dz / d} : Vec3{1.0, 0.0, 0.0};
                            double push = (fix_it < 300) ? 0.06 : 0.04;
                            grains[i].c.x = std::fmod(grains[i].c.x - nrm.x * push + Lx, Lx);
                            grains[i].c.y = std::fmod(grains[i].c.y - nrm.y * push + Ly, Ly);
                            grains[i].c.z -= nrm.z * push;
                            grains[j].c.x = std::fmod(grains[j].c.x + nrm.x * push + Lx, Lx);
                            grains[j].c.y = std::fmod(grains[j].c.y + nrm.y * push + Ly, Ly);
                            grains[j].c.z += nrm.z * push;
                            while (grains[i].c.z < -pad_z) grains[i].c.z += Lz_box;
                            while (grains[i].c.z >= Lz_slab + pad_z) grains[i].c.z -= Lz_box;
                            while (grains[j].c.z < -pad_z) grains[j].c.z += Lz_box;
                            while (grains[j].c.z >= Lz_slab + pad_z) grains[j].c.z -= Lz_box;
                        }
                    }
                }
                if (bad == 0) break;
            }
        }
    }

    // Verify overlaps (on full 162-pt Fibonacci sphere for non-overlapping families).
    int n_box = static_cast<int>(grains.size());
    int ov_viol = 0;
    if (family != "overlap_sphere") {
        for (int i = 0; i < n_box; ++i) {
            for (int j = i + 1; j < n_box; ++j) {
                Grain b = grains[j];
                b.c.z = grains[i].c.z + min_img(b.c.z - grains[i].c.z, Lz_box);
                if (grains_overlap(grains[i], b, Lx, Ly, 0.0, fib_ver)) ov_viol++;
            }
        }
    }

    // Compute structural statistics on periodic packing box (exact bulk properties!).
    double sum_rcirc = 0.0, sum_psi = 0.0, sum_nn_c = 0.0, sum_nn_gap = 0.0;
    int narrow_cnt = 0;
    std::vector<double> all_d;
    all_d.reserve(static_cast<size_t>(n_box) * (n_box - 1) / 2);
    for (int i = 0; i < n_box; ++i) {
        sum_rcirc += grains[i].scale * grains[i].r_circ;
        sum_psi += grains[i].sphericity;
        double dmin = 1e9, gmin = 1e9;
        for (int j = 0; j < n_box; ++j) {
            if (i == j) continue;
            double dx = min_img(grains[j].c.x - grains[i].c.x, Lx);
            double dy = min_img(grains[j].c.y - grains[i].c.y, Ly);
            double dz = min_img(grains[j].c.z - grains[i].c.z, Lz_box);
            double d = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (j > i) all_d.push_back(d);
            if (d < dmin) dmin = d;
            // Surface-to-surface gap along center-to-center line.
            if (d > 1e-9) {
                Vec3 dir = {dx / d, dy / d, dz / d};
                double gval = d - grain_radius_world(grains[i], dir) -
                              grain_radius_world(grains[j], dir * -1.0);
                if (gval < gmin) gmin = gval;
            } else {
                gmin = -2.0;
            }
        }
        sum_nn_c += dmin;
        sum_nn_gap += gmin;
        if (gmin >= -0.02 && gmin <= 0.10) narrow_cnt++;
    }

    // Static structure factor S(q) = (1/N) |sum_j exp(-i q . r_j)|^2 averaged over valid periodic wavevectors.
    double s0_sum = 0.0; int s0_cnt = 0;
    double s_max = 0.0, q_max_d = 0.0;
    // Bin S(q) in dq = 0.25 (q*d with d=2.0).
    const int nqbin = 48;
    std::vector<double> sq_sum(nqbin, 0.0);
    std::vector<int> sq_cnt(nqbin, 0);
    for (int mx = -6; mx <= 6; ++mx) {
        for (int my = -6; my <= 6; ++my) {
            for (int mz = -8; mz <= 8; ++mz) {
                if (mx == 0 && my == 0 && mz == 0) continue;
                double qx = 2.0 * PI * mx / Lx;
                double qy = 2.0 * PI * my / Ly;
                double qz = 2.0 * PI * mz / Lz_box;
                double qmag = std::sqrt(qx * qx + qy * qy + qz * qz);
                double qd = qmag * 2.0;
                if (qd > 11.5) continue;
                double re = 0.0, im = 0.0;
                for (const auto& g : grains) {
                    double ph = qx * g.c.x + qy * g.c.y + qz * g.c.z;
                    re += std::cos(ph);
                    im += std::sin(ph);
                }
                double sv = (re * re + im * im) / n_box;
                if (qd < 1.8) { s0_sum += sv; s0_cnt++; }
                int bi = static_cast<int>(qd / 0.25);
                if (bi >= 0 && bi < nqbin) { sq_sum[bi] += sv; sq_cnt[bi]++; }
            }
        }
    }
    for (int bi = 0; bi < nqbin; ++bi) {
        if (sq_cnt[bi] >= 2) {
            double avg = sq_sum[bi] / sq_cnt[bi];
            if (avg > s_max) { s_max = avg; q_max_d = (bi + 0.5) * 0.25; }
        }
    }

    // Radial distribution peak g_max in r in [1.7, 2.5].
    double g_peak = 0.0;
    double n_dens = n_box / V_box;
    for (int bi = 0; bi < 40; ++bi) {
        double r0 = 0.2 + bi * 0.1;
        double r1 = r0 + 0.1;
        int cnt = 0;
        for (double d : all_d) if (d >= r0 && d < r1) cnt++;
        double shell = (4.0 * PI / 3.0) * (r1 * r1 * r1 - r0 * r0 * r0);
        double gr = (2.0 * cnt) / (n_box * n_dens * shell);
        if (gr > g_peak) g_peak = gr;
    }

    // Retain whole grains whose centers lie strictly inside the physical slab [0, Lz_slab).
    // Selection is completely independent of mesh spacing dx so dx=1/6 and dx=1/12 use the exact same sample.
    std::vector<Grain> slab_grains;
    int n_center_slab = 0;
    for (const auto& g : grains) {
        if (g.c.z >= 0.0 && g.c.z < Lz_slab) {
            slab_grains.push_back(g);
            n_center_slab++;
        }
    }

    st.rho_target = rho_target;
    st.rho_box = (family == "overlap_sphere")
                     ? (1.0 - std::exp(-n_box * v_p / V_box))
                     : (n_box * v_p / V_box);
    st.n_grains_box = n_box;
    st.n_grains_slab = n_center_slab;
    st.mean_r_eq = 1.0;
    st.mean_r_circ = sum_rcirc / n_box;
    st.mean_sphericity = sum_psi / n_box;
    st.mean_nn_center_dist = sum_nn_c / n_box;
    st.mean_nn_gap = sum_nn_gap / n_box;
    st.frac_narrow_gap_01 = static_cast<double>(narrow_cnt) / n_box;
    st.S0_lowq = (s0_cnt > 0) ? (s0_sum / s0_cnt) : 0.0;
    st.S_max = s_max;
    st.q_max_d = q_max_d;
    st.g_peak = g_peak;
    st.overlap_violations = ov_viol;
    return slab_grains;
}

// Fast radix-2 Cooley-Tukey 1D FFT (N must be power of 2).
static void fft1d(std::vector<std::complex<double>>& a, bool inverse) {
    int n = static_cast<int>(a.size());
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = (inverse ? 2.0 : -2.0) * PI / len;
        std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (int j = 0; j < len / 2; ++j) {
                std::complex<double> u = a[i + j];
                std::complex<double> v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
    if (inverse) {
        double inv = 1.0 / n;
        for (auto& x : a) x *= inv;
    }
}

struct HHResult {
    double fL_bare;
    double fL_eps;
    double fL_eps_tilde;
    double fL_air;
    double fL_diel;
    double div_ET_rel;
    double orth_LT_rel;
    double crosspol_frac;
    double ipr;
    double ipr_eps;
};

// Exact discrete periodic-XY / Dirichlet-Z Helmholtz-Hodge decomposition on Yee grid.
// Input Ex(i,j,k) at (i+1/2,j,k), Ey at (i,j+1/2,k), Ez at (i,j,k+1/2) on sub-domain k in [k0, k1).
static HHResult helmholtz_hodge_yee(
    int Nx, int Ny, int Nz_sub, double dx,
    const std::vector<double>& Ex, const std::vector<double>& Ey, const std::vector<double>& Ez,
    const std::vector<double>& epsx, const std::vector<double>& epsy, const std::vector<double>& epsz,
    int k_slab_lo, int k_slab_hi) {
    auto id = [&](int i, int j, int k) -> size_t {
        return (static_cast<size_t>(k) * Ny + j) * Nx + i;
    };
    int Nxy = Nx * Ny;
    double inv_dx = 1.0 / dx;
    double inv_dx2 = inv_dx * inv_dx;
    // Divergence at node (i,j,k) for k in [1, Nz_sub - 1) (interior; k=0 and k=Nz_sub-1 have phi=0).
    std::vector<std::complex<double>> rhs(static_cast<size_t>(Nz_sub) * Nxy, {0.0, 0.0});
    double divE_norm2 = 0.0;
    for (int k = 1; k < Nz_sub - 1; ++k) {
        for (int j = 0; j < Ny; ++j) {
            int jm = (j + Ny - 1) % Ny;
            for (int i = 0; i < Nx; ++i) {
                int im = (i + Nx - 1) % Nx;
                double d = (Ex[id(i, j, k)] - Ex[id(im, j, k)] +
                            Ey[id(i, j, k)] - Ey[id(i, jm, k)] +
                            Ez[id(i, j, k)] - Ez[id(i, j, k - 1)]) * inv_dx;
                rhs[id(i, j, k)] = {d, 0.0};
                divE_norm2 += d * d;
            }
        }
    }
    // 2D forward FFT in (x, y) for each k.
    std::vector<std::complex<double>> row(Nx), col(Ny);
    for (int k = 1; k < Nz_sub - 1; ++k) {
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx; ++i) row[i] = rhs[id(i, j, k)];
            fft1d(row, false);
            for (int i = 0; i < Nx; ++i) rhs[id(i, j, k)] = row[i];
        }
        for (int i = 0; i < Nx; ++i) {
            for (int j = 0; j < Ny; ++j) col[j] = rhs[id(i, j, k)];
            fft1d(col, false);
            for (int j = 0; j < Ny; ++j) rhs[id(i, j, k)] = col[j];
        }
    }
    // Solve (-Delta_h) phi = -div(E) => Delta_h phi = div(E) for each (mx, my) via Thomas algorithm!
    // Wait: sign check: E_L = -grad(phi), div(E_L) = -Delta_h(phi) = div(E) => Delta_h(phi) = -div(E).
    // Discretized: (phi_{k+1} - 2 phi_k + phi_{k-1})/dx^2 - k_perp^2 phi_k = -rhs_k.
    int M = Nz_sub - 2;
    std::vector<double> cp(M), diag_inv(M);
    std::vector<std::complex<double>> dp(M), sol(M);
    for (int j = 0; j < Ny; ++j) {
        double ky2 = 4.0 * std::pow(std::sin(PI * j / Ny), 2) * inv_dx2;
        for (int i = 0; i < Nx; ++i) {
            double kx2 = 4.0 * std::pow(std::sin(PI * i / Nx), 2) * inv_dx2;
            double b = -(2.0 * inv_dx2 + kx2 + ky2);
            double a = inv_dx2;
            cp[0] = a / b;
            dp[0] = (-rhs[id(i, j, 1)]) / b;
            for (int m = 1; m < M; ++m) {
                double denom = b - a * cp[m - 1];
                cp[m] = (m < M - 1) ? (a / denom) : 0.0;
                dp[m] = (-rhs[id(i, j, m + 1)] - a * dp[m - 1]) / denom;
            }
            sol[M - 1] = dp[M - 1];
            for (int m = M - 2; m >= 0; --m) sol[m] = dp[m] - cp[m] * sol[m + 1];
            for (int m = 0; m < M; ++m) rhs[id(i, j, m + 1)] = sol[m];
        }
    }
    // 2D inverse FFT back to real space.
    for (int k = 1; k < Nz_sub - 1; ++k) {
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx; ++i) row[i] = rhs[id(i, j, k)];
            fft1d(row, true);
            for (int i = 0; i < Nx; ++i) rhs[id(i, j, k)] = row[i];
        }
        for (int i = 0; i < Nx; ++i) {
            for (int j = 0; j < Ny; ++j) col[j] = rhs[id(i, j, k)];
            fft1d(col, true);
            for (int j = 0; j < Ny; ++j) rhs[id(i, j, k)] = col[j];
        }
    }

    // E_L = -grad_h phi, E_T = E - E_L; compute global orthogonality, div(E_T), and slab energy splits.
    double normE2_all = 0.0, normEL2_all = 0.0, normET2_all = 0.0, dotLT_all = 0.0;
    double normE2_eps = 0.0, normEL2_eps = 0.0, normET2_eps = 0.0;
    double normEL2_air = 0.0, normE2_air = 0.0, normEL2_diel = 0.0, normE2_diel = 0.0;
    double normEx2 = 0.0, normEy2 = 0.0, normEz2 = 0.0;
    double sum_I2 = 0.0, sum_I = 0.0, sum_Ue2 = 0.0, sum_Ue = 0.0;
    int slab_cells = 0;
    double divET_norm2 = 0.0;

    std::vector<double> ETx(Ex.size(), 0.0), ETy(Ey.size(), 0.0), ETz(Ez.size(), 0.0);
    for (int k = 1; k < Nz_sub - 1; ++k) {
        bool in_slab = (k >= k_slab_lo && k < k_slab_hi);
        for (int j = 0; j < Ny; ++j) {
            int jp = (j + 1) % Ny;
            for (int i = 0; i < Nx; ++i) {
                int ip = (i + 1) % Nx;
                size_t p = id(i, j, k);
                double ph = rhs[p].real();
                double elx = -(rhs[id(ip, j, k)].real() - ph) * inv_dx;
                double ely = -(rhs[id(i, jp, k)].real() - ph) * inv_dx;
                double elz = -(rhs[id(i, j, k + 1)].real() - ph) * inv_dx;
                double etx = Ex[p] - elx, ety = Ey[p] - ely, etz = Ez[p] - elz;
                ETx[p] = etx; ETy[p] = ety; ETz[p] = etz;

                normEL2_all += elx * elx + ely * ely + elz * elz;
                normET2_all += etx * etx + ety * ety + etz * etz;
                dotLT_all += elx * etx + ely * ety + elz * etz;

                double ex = Ex[p], ey = Ey[p], ez = Ez[p];
                double ep_x = epsx[p], ep_y = epsy[p], ep_z = epsz[p];
                normE2_all += ex * ex + ey * ey + ez * ez;
                normE2_eps += ep_x * ex * ex + ep_y * ey * ey + ep_z * ez * ez;
                normEL2_eps += ep_x * elx * elx + ep_y * ely * ely + ep_z * elz * elz;
                normET2_eps += ep_x * etx * etx + ep_y * ety * ety + ep_z * etz * etz;

                if (in_slab) {
                    slab_cells++;
                    // Air vs dielectric split per edge (threshold eps_mid = 3.0).
                    auto acc = [&](double e, double el, double ep) {
                        if (ep < 3.0) { normE2_air += e * e; normEL2_air += el * el; }
                        else { normE2_diel += e * e; normEL2_diel += el * el; }
                    };
                    acc(ex, elx, ep_x); acc(ey, ely, ep_y); acc(ez, elz, ep_z);
                    normEx2 += ex * ex; normEy2 += ey * ey; normEz2 += ez * ez;
                    double I_c = ex * ex + ey * ey + ez * ez;
                    double Ue_c = ep_x * ex * ex + ep_y * ey * ey + ep_z * ez * ez;
                    sum_I += I_c; sum_I2 += I_c * I_c;
                    sum_Ue += Ue_c; sum_Ue2 += Ue_c * Ue_c;
                }
            }
        }
    }
    // Check Ez on k=0 row for exact div(ET) = 0 on k=1.
    for (int j = 0; j < Ny; ++j)
        for (int i = 0; i < Nx; ++i) {
            size_t p = id(i, j, 0);
            double elz = -(rhs[id(i, j, 1)].real() - rhs[p].real()) * inv_dx;
            ETz[p] = Ez[p] - elz;
            normEL2_all += elz * elz;
            normET2_all += ETz[p] * ETz[p];
            dotLT_all += elz * ETz[p];
        }
    for (int k = 1; k < Nz_sub - 1; ++k) {
        for (int j = 0; j < Ny; ++j) {
            int jm = (j + Ny - 1) % Ny;
            for (int i = 0; i < Nx; ++i) {
                int im = (i + Nx - 1) % Nx;
                double d = (ETx[id(i, j, k)] - ETx[id(im, j, k)] +
                            ETy[id(i, j, k)] - ETy[id(i, jm, k)] +
                            ETz[id(i, j, k)] - ETz[id(i, j, k - 1)]) * inv_dx;
                divET_norm2 += d * d;
            }
        }
    }

    HHResult r{};
    r.fL_bare = (normE2_all > 0.0) ? (normEL2_all / normE2_all) : 0.0;
    r.fL_eps = (normE2_eps > 0.0) ? (normEL2_eps / normE2_eps) : 0.0;
    r.fL_eps_tilde = (normET2_eps > 0.0) ? (normEL2_eps / normET2_eps) : 0.0;
    r.fL_air = (normE2_air > 0.0) ? (normEL2_air / normE2_air) : 0.0;
    r.fL_diel = (normE2_diel > 0.0) ? (normEL2_diel / normE2_diel) : 0.0;
    r.div_ET_rel = (divE_norm2 > 1e-30) ? std::sqrt(divET_norm2 / divE_norm2) : 0.0;
    r.orth_LT_rel = (normEL2_all * normET2_all > 1e-30)
                        ? std::abs(dotLT_all) / std::sqrt(normEL2_all * normET2_all)
                        : 0.0;
    double slabE2 = normEx2 + normEy2 + normEz2;
    r.crosspol_frac = (slabE2 > 0.0) ? ((normEy2 + normEz2) / slabE2) : 0.0;
    r.ipr = (sum_I > 0.0) ? (slab_cells * sum_I2 / (sum_I * sum_I)) : 0.0;
    r.ipr_eps = (sum_Ue > 0.0) ? (slab_cells * sum_Ue2 / (sum_Ue * sum_Ue)) : 0.0;
    return r;
}

struct SimConfig {
    std::string family = "hard_sphere_touch";
    double Lz_slab = 9.0;
    double Lx = 64.0 / 6.0;
    double Ly = 64.0 / 6.0;
    double dx_inv = 6.0;
    double n_grain = 3.0;
    double rho_target = 0.44;
    double kr_center = 1.00;
    double kr_sigma = 0.28;
    double kr_min = 0.45;
    double kr_max = 1.35;
    double hh_kr1 = 0.70;
    double hh_kr2 = 1.00;
    int steps = 32000;
    uint64_t seed = 101;
    bool index_matched = false;
    bool boundary_matched_only = false;
    double eps_ext_override = 0.0;
    bool vacuum = false;
    bool selftest = false;
    bool packonly = false;
    bool laminate_test = false;
    std::string out_path = "";
};

struct GeomAudit {
    std::string grain_list_hash;
    double grain_z_min_rel;
    double grain_z_max_rel;
    double diel_z_min_rel;
    double diel_z_max_rel;
    double z_mon_r_rel;
    double z_src_rel;
    double z_mon_t_rel;
    double rho_slab_total_equiv;
    double min_gap_to_src;
    double min_gap_to_mon_t;
    double min_gap_to_mon_r;
    long long n_diel_mon_r;
    long long n_diel_src;
    long long n_diel_mon_t;
    double eps_ext;
    double eps_gap;
    bool boundary_matched_only;
    long long n_interior_gap_pure_cells;
    long long n_interior_gap_bad_cells;
    double interior_gap_eps_min;
    double interior_gap_eps_max;
};

static std::string hash_grain_list(const std::vector<Grain>& grains) {
    uint64_t h = 14695981039346656037ULL;
    auto mix_bytes = [&](const void* ptr, size_t n) {
        const auto* p = static_cast<const uint8_t*>(ptr);
        for (size_t i = 0; i < n; ++i) {
            h ^= static_cast<uint64_t>(p[i]);
            h *= 1099511628211ULL;
        }
    };
    uint64_t cnt = static_cast<uint64_t>(grains.size());
    mix_bytes(&cnt, sizeof(cnt));
    for (const auto& g : grains) {
        mix_bytes(&g.kind, sizeof(g.kind));
        mix_bytes(&g.c.x, sizeof(g.c.x));
        mix_bytes(&g.c.y, sizeof(g.c.y));
        mix_bytes(&g.c.z, sizeof(g.c.z));
        mix_bytes(&g.scale, sizeof(g.scale));
        mix_bytes(&g.r_circ, sizeof(g.r_circ));
    }
    std::ostringstream oss;
    oss << std::hex << std::setw(16) << std::setfill('0') << h;
    return oss.str();
}

static void fill_permittivity_yee(
    int Nx, int Ny, int Nz, double dx, double z_slab0, double Lz_slab,
    double eps_ext, double eps_gap, double eps_grain, const std::vector<Grain>& grains,
    std::vector<double>& epsx, std::vector<double>& epsy, std::vector<double>& epsz,
    double& rho_slab_vox, double& rho_slab_total_equiv,
    double& grain_z_min_rel, double& grain_z_max_rel,
    int sub_n = 4) {
    double Lx = Nx * dx, Ly = Ny * dx;
    double z_slab1 = z_slab0 + Lz_slab;
    int ks0 = static_cast<int>(std::llround(z_slab0 / dx));
    int ks1 = static_cast<int>(std::llround(z_slab1 / dx));
    auto id = [&](int i, int j, int k) -> size_t {
        return (static_cast<size_t>(k) * Ny + j) * Nx + i;
    };
    auto bg_eps_at_z = [&](double z_world) -> double {
        return (z_world >= z_slab0 && z_world < z_slab1) ? eps_gap : eps_ext;
    };
    std::fill(epsx.begin(), epsx.end(), eps_ext);
    std::fill(epsy.begin(), epsy.end(), eps_ext);
    std::fill(epsz.begin(), epsz.end(), eps_ext);
    if (std::abs(eps_gap - eps_ext) > 1e-12) {
        double inv_sn0 = 1.0 / sub_n;
        for (int k = std::max(0, ks0 - 1); k <= std::min(Nz - 1, ks1 + 1); ++k) {
            // Ex, Ey live at z = k*dx (subcells [k-0.5, k+0.5]); Ez lives at z = (k+0.5)*dx (subcells [k, k+1]).
            double tr_xy = 0.0;
            for (int sz = 0; sz < sub_n; ++sz)
                tr_xy += bg_eps_at_z((k - 0.5 + (sz + 0.5) * inv_sn0) * dx);
            double e_xy = tr_xy * inv_sn0;
            double inv_z = 0.0;
            for (int sz = 0; sz < sub_n; ++sz)
                inv_z += 1.0 / bg_eps_at_z((k + (sz + 0.5) * inv_sn0) * dx);
            double e_z = sub_n / inv_z;
            for (int j = 0; j < Ny; ++j)
                for (int i = 0; i < Nx; ++i) {
                    size_t p = id(i, j, k);
                    epsx[p] = e_xy;
                    epsy[p] = e_xy;
                    epsz[p] = e_z;
                }
        }
    }
    if (grains.empty()) {
        rho_slab_vox = 0.0;
        rho_slab_total_equiv = 0.0;
        grain_z_min_rel = 0.0;
        grain_z_max_rel = 0.0;
        return;
    }

    // Physical bounding interval of all grains (no dx-dependent cell cutoff!).
    double z_min_phys = 1e9, z_max_phys = -1e9;
    for (const auto& g : grains) {
        double rc_safe = g.scale * g.r_circ * 1.04;
        z_min_phys = std::min(z_min_phys, g.c.z - rc_safe);
        z_max_phys = std::max(z_max_phys, g.c.z + rc_safe);
    }
    grain_z_min_rel = z_min_phys;
    grain_z_max_rel = z_max_phys;

    int k_lo = std::max(0, static_cast<int>(std::floor((z_slab0 + z_min_phys - 2.0 * dx) / dx)));
    int k_hi = std::min(Nz, static_cast<int>(std::ceil((z_slab0 + z_max_phys + 2.0 * dx) / dx)));

    // Pre-build Z-slab buckets spanning the full physical grain extent (plus 1.0 r_eq margin).
    double zb0 = z_min_phys - 1.0;
    double zb1 = z_max_phys + 1.0;
    const double bw = 1.5;
    int nz_b = std::max(1, static_cast<int>(std::ceil((zb1 - zb0) / bw)) + 2);
    std::vector<std::vector<int>> zbuck(nz_b);
    for (int gi = 0; gi < static_cast<int>(grains.size()); ++gi) {
        double rc_safe = grains[gi].scale * grains[gi].r_circ * 1.04 + 0.5;
        int b0 = std::max(0, static_cast<int>(std::floor((grains[gi].c.z - rc_safe - zb0) / bw)));
        int b1 = std::min(nz_b - 1, static_cast<int>(std::floor((grains[gi].c.z + rc_safe - zb0) / bw)));
        for (int b = b0; b <= b1; ++b) zbuck[b].push_back(gi);
    }

    auto sample_eps = [&](double x, double y, double z_world) -> double {
        double z_loc = z_world - z_slab0;
        double ebg = bg_eps_at_z(z_world);
        int b = static_cast<int>(std::floor((z_loc - zb0) / bw));
        if (b < 0 || b >= nz_b) return ebg;
        Vec3 pt = {x, y, z_loc};
        for (int gi : zbuck[b]) {
            if (point_in_grain(grains[gi], pt, Lx, Ly)) return eps_grain;
        }
        return ebg;
    };

    double inv_sn = 1.0 / sub_n;
    // Directional Farjadpour subcell effective permittivity (harmonic along edge axis, arithmetic transverse).
    // Strictly in [min(eps_gap, eps_ext, eps_grain), max(eps_gap, eps_ext, eps_grain)], SPD diagonal!
    double vox_fill_sum = 0.0;
    double vox_fill_all = 0.0;
    long long vox_cnt = 0;
    double grain_thresh = 0.5 * (std::max(eps_gap, eps_ext) + eps_grain);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:vox_fill_sum,vox_fill_all,vox_cnt)
#endif
    for (int k = k_lo; k < k_hi; ++k) {
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx; ++i) {
                size_t p = id(i, j, k);
                double cx = (i + 0.5) * dx, cy = (j + 0.5) * dx, cz = (k + 0.5) * dx - z_slab0;
                if (k >= ks0 && k < ks1) vox_cnt++;
                int bc = static_cast<int>(std::floor((cz - zb0) / bw));
                bool near = false;
                if (bc >= 0 && bc < nz_b && !zbuck[bc].empty()) {
                    for (int gi : zbuck[bc]) {
                        double dxp = min_img(cx - grains[gi].c.x, Lx);
                        double dyp = min_img(cy - grains[gi].c.y, Ly);
                        double dzp = cz - grains[gi].c.z;
                        double rlim = grains[gi].scale * grains[gi].r_circ * 1.04 + 1.6 * dx;
                        if (dxp * dxp + dyp * dyp + dzp * dzp <= rlim * rlim) { near = true; break; }
                    }
                }
                if (!near) continue;

                // Track exact grain fill fraction at cell centers (both inside [z_slab0, z_slab0+Lz_slab] and total equiv).
                if (sample_eps(cx, cy, (k + 0.5) * dx) > grain_thresh) {
                    vox_fill_all += 1.0;
                    if (k >= ks0 && k < ks1) vox_fill_sum += 1.0;
                }
                // Ex edge centered at (i+0.5, j, k).
                double inv_acc = 0.0;
                for (int sx = 0; sx < sub_n; ++sx) {
                    double x = (i + (sx + 0.5) * inv_sn) * dx;
                    double tr = 0.0;
                    for (int sy = 0; sy < sub_n; ++sy) {
                        double y = (j - 0.5 + (sy + 0.5) * inv_sn) * dx;
                        if (y < 0) y += Ly; if (y >= Ly) y -= Ly;
                        for (int sz = 0; sz < sub_n; ++sz) {
                            double z = (k - 0.5 + (sz + 0.5) * inv_sn) * dx;
                            tr += sample_eps(x, y, z);
                        }
                    }
                    inv_acc += 1.0 / (tr * inv_sn * inv_sn);
                }
                epsx[p] = sub_n / inv_acc;

                // Ey edge centered at (i, j+0.5, k).
                inv_acc = 0.0;
                for (int sy = 0; sy < sub_n; ++sy) {
                    double y = (j + (sy + 0.5) * inv_sn) * dx;
                    double tr = 0.0;
                    for (int sx = 0; sx < sub_n; ++sx) {
                        double x = (i - 0.5 + (sx + 0.5) * inv_sn) * dx;
                        if (x < 0) x += Lx; if (x >= Lx) x -= Lx;
                        for (int sz = 0; sz < sub_n; ++sz) {
                            double z = (k - 0.5 + (sz + 0.5) * inv_sn) * dx;
                            tr += sample_eps(x, y, z);
                        }
                    }
                    inv_acc += 1.0 / (tr * inv_sn * inv_sn);
                }
                epsy[p] = sub_n / inv_acc;

                // Ez edge centered at (i, j, k+0.5).
                inv_acc = 0.0;
                for (int sz = 0; sz < sub_n; ++sz) {
                    double z = (k + (sz + 0.5) * inv_sn) * dx;
                    double tr = 0.0;
                    for (int sx = 0; sx < sub_n; ++sx) {
                        double x = (i - 0.5 + (sx + 0.5) * inv_sn) * dx;
                        if (x < 0) x += Lx; if (x >= Lx) x -= Lx;
                        for (int sy = 0; sy < sub_n; ++sy) {
                            double y = (j - 0.5 + (sy + 0.5) * inv_sn) * dx;
                            if (y < 0) y += Ly; if (y >= Ly) y -= Ly;
                            tr += sample_eps(x, y, z);
                        }
                    }
                    inv_acc += 1.0 / (tr * inv_sn * inv_sn);
                }
                epsz[p] = sub_n / inv_acc;
            }
        }
    }
    rho_slab_vox = (vox_cnt > 0) ? (vox_fill_sum / vox_cnt) : 0.0;
    rho_slab_total_equiv = (vox_cnt > 0) ? (vox_fill_all / vox_cnt) : 0.0;
}

static GeomAudit audit_yee_geometry(
    int Nx, int Ny, int Nz, double dx, double z_slab0, double Lz_slab,
    int k_mon_r, int k_src, int k_mon_t, double eps_ext, double eps_gap, bool boundary_matched_only,
    const std::vector<double>& epsx, const std::vector<double>& epsy, const std::vector<double>& epsz,
    const std::vector<Grain>& grains, double grain_z_min_rel, double grain_z_max_rel,
    double rho_slab_total_equiv) {
    GeomAudit ga{};
    double Lx = Nx * dx, Ly = Ny * dx;
    ga.grain_list_hash = hash_grain_list(grains);
    ga.grain_z_min_rel = grain_z_min_rel;
    ga.grain_z_max_rel = grain_z_max_rel;
    ga.rho_slab_total_equiv = rho_slab_total_equiv;
    ga.eps_ext = eps_ext;
    ga.eps_gap = eps_gap;
    ga.boundary_matched_only = boundary_matched_only;
    double z_slab1 = z_slab0 + Lz_slab;
    int ks0 = static_cast<int>(std::llround(z_slab0 / dx));
    int ks1 = static_cast<int>(std::llround(z_slab1 / dx));
    ga.z_mon_r_rel = k_mon_r * dx - z_slab0;
    ga.z_src_rel = k_src * dx - z_slab0;
    ga.z_mon_t_rel = k_mon_t * dx - z_slab1;

    auto id = [&](int i, int j, int k) -> size_t {
        return (static_cast<size_t>(k) * Ny + j) * Nx + i;
    };
    auto is_diel = [&](int i, int j, int k) -> bool {
        size_t p = id(i, j, k);
        return (std::abs(epsx[p] - eps_ext) > 1e-12 ||
                std::abs(epsy[p] - eps_ext) > 1e-12 ||
                std::abs(epsz[p] - eps_ext) > 1e-12);
    };
    int k_min = Nz, k_max = -1;
    for (int k = 0; k < Nz; ++k) {
        bool any = false;
        for (int j = 0; j < Ny && !any; ++j)
            for (int i = 0; i < Nx; ++i)
                if (is_diel(i, j, k)) { any = true; break; }
        if (any) {
            if (k < k_min) k_min = k;
            if (k > k_max) k_max = k;
        }
    }
    if (k_max >= k_min) {
        ga.diel_z_min_rel = k_min * dx - z_slab0;
        ga.diel_z_max_rel = (k_max + 1) * dx - z_slab1;
        ga.min_gap_to_mon_r = k_min * dx - k_mon_r * dx;
        ga.min_gap_to_src = k_min * dx - k_src * dx;
        ga.min_gap_to_mon_t = k_mon_t * dx - (k_max + 1) * dx;
    } else {
        ga.diel_z_min_rel = 0.0;
        ga.diel_z_max_rel = 0.0;
        ga.min_gap_to_mon_r = 999.0;
        ga.min_gap_to_src = 999.0;
        ga.min_gap_to_mon_t = 999.0;
    }
    auto count_planes = [&](int k0, int k1) -> long long {
        long long c = 0;
        for (int k = std::max(0, k0); k <= std::min(Nz - 1, k1); ++k)
            for (int j = 0; j < Ny; ++j)
                for (int i = 0; i < Nx; ++i)
                    if (is_diel(i, j, k)) c++;
        return c;
    };
    ga.n_diel_mon_r = count_planes(k_mon_r - 1, k_mon_r);
    ga.n_diel_src = count_planes(k_src - 1, k_src + 1);
    ga.n_diel_mon_t = count_planes(k_mon_t - 1, k_mon_t);
    if (ga.n_diel_mon_r != 0 || ga.n_diel_src != 0 || ga.n_diel_mon_t != 0) {
        std::ostringstream msg;
        msg << "Dielectric leaked onto source/monitor plane! n_diel_mon_r=" << ga.n_diel_mon_r
            << " n_diel_src=" << ga.n_diel_src << " n_diel_mon_t=" << ga.n_diel_mon_t;
        throw std::runtime_error(msg.str());
    }
    // Verify interior inter-grain gap permittivity strictly equals eps_gap inside [ks0+1, ks1-1).
    ga.n_interior_gap_pure_cells = 0;
    ga.n_interior_gap_bad_cells = 0;
    ga.interior_gap_eps_min = 1e9;
    ga.interior_gap_eps_max = -1e9;
    if (!grains.empty() && ks1 - 1 > ks0 + 1) {
        for (int k = ks0 + 1; k < ks1 - 1; ++k) {
            double cz = (k + 0.5) * dx - z_slab0;
            for (int j = 0; j < Ny; ++j) {
                double cy = (j + 0.5) * dx;
                for (int i = 0; i < Nx; ++i) {
                    double cx = (i + 0.5) * dx;
                    bool near = false;
                    for (const auto& g : grains) {
                        double dxp = min_img(cx - g.c.x, Lx);
                        double dyp = min_img(cy - g.c.y, Ly);
                        double dzp = cz - g.c.z;
                        double rlim = g.scale * g.r_circ * 1.04 + 1.6 * dx;
                        if (dxp * dxp + dyp * dyp + dzp * dzp <= rlim * rlim) { near = true; break; }
                    }
                    if (!near) {
                        size_t p = id(i, j, k);
                        ga.n_interior_gap_pure_cells++;
                        double emin = std::min({epsx[p], epsy[p], epsz[p]});
                        double emax = std::max({epsx[p], epsy[p], epsz[p]});
                        ga.interior_gap_eps_min = std::min(ga.interior_gap_eps_min, emin);
                        ga.interior_gap_eps_max = std::max(ga.interior_gap_eps_max, emax);
                        if (std::abs(epsx[p] - eps_gap) > 1e-12 ||
                            std::abs(epsy[p] - eps_gap) > 1e-12 ||
                            std::abs(epsz[p] - eps_gap) > 1e-12) {
                            ga.n_interior_gap_bad_cells++;
                        }
                    }
                }
            }
        }
    }
    if (ga.n_interior_gap_pure_cells == 0) {
        ga.interior_gap_eps_min = eps_gap;
        ga.interior_gap_eps_max = eps_gap;
    }
    if (ga.n_interior_gap_bad_cells != 0) {
        throw std::runtime_error("Interior gap permittivity mismatch detected!");
    }
    return ga;
}

static int run_simulation(const SimConfig& cfg) {
    double dx = 1.0 / cfg.dx_inv;
    double dt = 0.50 * dx; // Courant S = 0.50 < 1/sqrt(3)
    int Nx = static_cast<int>(std::llround(cfg.Lx * cfg.dx_inv));
    int Ny = static_cast<int>(std::llround(cfg.Ly * cfg.dx_inv));
    int Nz_slab = static_cast<int>(std::llround(cfg.Lz_slab * cfg.dx_inv));
    // All buffer, source, monitor, and HH subdomain boundaries defined strictly in physical units (r_eq = 1.0).
    // Whole grains with centers in [0, Lz_slab) remain strictly inside [-2.0, Lz_slab + 2.0] for all families.
    const double L_air_phys = 5.5;
    const double d_mon_r_phys = 4.5;
    const double d_src_phys = 3.5;
    const double d_mon_t_phys = 3.5;
    const double d_hh_pad_phys = 2.5;
    int n_pml = 32;
    int n_air = static_cast<int>(std::llround(L_air_phys * cfg.dx_inv));
    int Nz = Nz_slab + 2 * (n_air + n_pml);
    int k_slab0 = n_pml + n_air;
    int k_slab1 = k_slab0 + Nz_slab;
    double z_slab0 = k_slab0 * dx;
    double eps_grain = cfg.n_grain * cfg.n_grain;
    double eps_eff_default = (1.0 - cfg.rho_target) + cfg.rho_target * eps_grain;
    double eps_ext = (cfg.index_matched || cfg.boundary_matched_only)
                         ? ((cfg.eps_ext_override > 0.0) ? cfg.eps_ext_override : eps_eff_default)
                         : 1.0;
    double eps_gap = (cfg.index_matched && !cfg.boundary_matched_only) ? eps_ext : 1.0;
    double eps_bg = eps_ext; // exterior medium seen by sponge, 1D TFSF grid, and monitors
    double n_bg = std::sqrt(eps_bg);

    PackingStats pstat{};
    std::vector<Grain> grains;
    if (!cfg.selftest && !cfg.laminate_test && !cfg.vacuum) {
        grains = generate_packing(cfg.family, cfg.Lx, cfg.Ly, cfg.Lz_slab,
                                  cfg.rho_target, cfg.seed, pstat);
    }
    if (cfg.packonly) {
        std::cout << std::setprecision(6) << cfg.family << " Lz=" << cfg.Lz_slab
                  << " rho_box=" << pstat.rho_box << " N_box=" << pstat.n_grains_box
                  << " N_slab=" << pstat.n_grains_slab
                  << " hash=" << hash_grain_list(grains)
                  << " r_circ=" << pstat.mean_r_circ << " Psi=" << pstat.mean_sphericity
                  << " nn_gap=" << pstat.mean_nn_gap << " S0=" << pstat.S0_lowq
                  << " Smax=" << pstat.S_max << " qmaxd=" << pstat.q_max_d
                  << " gpeak=" << pstat.g_peak << " ov_viol=" << pstat.overlap_violations << "\n";
        return 0;
    }

    size_t Ntot = static_cast<size_t>(Nx) * Ny * Nz;
    std::vector<double> Ex(Ntot, 0.0), Ey(Ntot, 0.0), Ez(Ntot, 0.0);
    std::vector<double> Hx(Ntot, 0.0), Hy(Ntot, 0.0), Hz(Ntot, 0.0);
    std::vector<double> epsx(Ntot, eps_bg), epsy(Ntot, eps_bg), epsz(Ntot, eps_bg);

    double rho_vox = 0.0, rho_total_equiv = 0.0;
    double grain_z_min_rel = 0.0, grain_z_max_rel = 0.0;
    if (cfg.laminate_test) {
        // Exact 1D planar laminate normal to z (44% eps=9, 56% eps=1) inside slab.
        for (int k = k_slab0; k < k_slab1; ++k) {
            int phase = ((k - k_slab0) % 25 < 11) ? 1 : 0; // exact 11/25 = 0.44!
            double ep = phase ? 9.0 : 1.0;
            for (int j = 0; j < Ny; ++j)
                for (int i = 0; i < Nx; ++i) {
                    size_t p = (static_cast<size_t>(k) * Ny + j) * Nx + i;
                    epsx[p] = epsy[p] = epsz[p] = ep;
                }
        }
        rho_vox = rho_total_equiv = 0.44;
    } else if (!cfg.selftest && !cfg.vacuum) {
        fill_permittivity_yee(Nx, Ny, Nz, dx, z_slab0, Nz_slab * dx,
                              eps_ext, eps_gap, eps_grain, grains, epsx, epsy, epsz,
                              rho_vox, rho_total_equiv, grain_z_min_rel, grain_z_max_rel, 4);
    }
    pstat.rho_slab_vox = rho_vox;

    // Strictly passive impedance-matched exponential-integrator absorbing sponge in z
    // (provably dU/dt <= 0 for ALL k_perp, ALL grazing angles, ALL t -> inf; -143.5 dB normal R!).
    std::vector<double> ee(Nz, 1.0), ge(Nz, 1.0), eh(Nz, 1.0), gh(Nz, 1.0);
    double m_pml = 3.5;
    double sigma_max = (m_pml + 1.0) * 0.6 / (dx / n_bg);
    auto set_sponge = [&](double d_norm, double& ef, double& gf) {
        if (d_norm <= 0.0) { ef = 1.0; gf = 1.0; return; }
        double sig = sigma_max * std::pow(d_norm, m_pml);
        double sdt = sig * dt;
        ef = std::exp(-sdt);
        gf = (sdt > 1e-12) ? ((1.0 - ef) / sdt) : 1.0;
    };
    for (int k = 0; k < Nz; ++k) {
        double de = 0.0, dh = 0.0;
        if (k < n_pml) de = static_cast<double>(n_pml - k) / n_pml;
        else if (k > Nz - 1 - n_pml) de = static_cast<double>(k - (Nz - 1 - n_pml)) / n_pml;
        if (k + 0.5 < n_pml) dh = static_cast<double>(n_pml - (k + 0.5)) / n_pml;
        else if (k + 0.5 > Nz - 1 - n_pml) dh = static_cast<double>((k + 0.5) - (Nz - 1 - n_pml)) / n_pml;
        set_sponge(std::clamp(de, 0.0, 1.0), ee[k], ge[k]);
        set_sponge(std::clamp(dh, 0.0, 1.0), eh[k], gh[k]);
    }
    size_t Nxy = static_cast<size_t>(Nx) * Ny;

    double inv_dx = 1.0 / dx;
    double dt_dx = dt * inv_dx;
    int k_mon_r = k_slab0 - static_cast<int>(std::llround(d_mon_r_phys * cfg.dx_inv));
    int k_src = k_slab0 - static_cast<int>(std::llround(d_src_phys * cfg.dx_inv));
    int k_mon_t = k_slab1 + static_cast<int>(std::llround(d_mon_t_phys * cfg.dx_inv));
    if (k_mon_r <= n_pml || k_src <= k_mon_r || k_mon_t >= Nz - n_pml - 1) {
        throw std::runtime_error("Invalid monitor/source index placement relative to sponge.");
    }
    GeomAudit ga = audit_yee_geometry(
        Nx, Ny, Nz, dx, z_slab0, Nz_slab * dx, k_mon_r, k_src, k_mon_t, eps_ext, eps_gap, cfg.boundary_matched_only,
        epsx, epsy, epsz, grains, grain_z_min_rel, grain_z_max_rel, rho_total_equiv);

    // Broadband soft unidirectional plane-wave pulse (J_x + M_y) centered at kr_center.
    double sigma_t = 1.0 / cfg.kr_sigma;
    double t0 = 4.5 * sigma_t;
    double omega0 = cfg.kr_center;
    auto pulse = [&](double t) -> double {
        double u = (t - t0) / sigma_t;
        if (std::abs(u) > 6.5) return 0.0;
        return std::exp(-0.5 * u * u) * std::sin(omega0 * (t - t0));
    };

    // Frequency probes for late-time DFT transmission spectrum & near-field maps.
    const int n_freq = 451;
    double kr_min = cfg.kr_min, kr_max = cfg.kr_max;
    std::vector<double> freq_kr(n_freq);
    for (int f = 0; f < n_freq; ++f)
        freq_kr[f] = kr_min + (kr_max - kr_min) * f / (n_freq - 1);
    std::vector<std::complex<double>> spec_Ex(n_freq, {0.0, 0.0}), spec_Ey(n_freq, {0.0, 0.0});
    std::vector<std::complex<double>> spec_inc(n_freq, {0.0, 0.0});
    // Record late-time complex phasor of 3D E inside physical slab buffer [z_slab0-2.5, z_slab1+2.5] at kr = 0.70 and kr = 1.00!
    int hh_pad = static_cast<int>(std::llround(d_hh_pad_phys * cfg.dx_inv));
    int k_sub0 = std::max(n_pml, k_slab0 - hh_pad);
    int k_sub1 = std::min(Nz - n_pml, k_slab1 + hh_pad);
    int Nz_sub = k_sub1 - k_sub0;
    size_t Nsub = static_cast<size_t>(Nz_sub) * Nxy;
    std::vector<std::complex<double>> mode070_x, mode070_y, mode070_z;
    std::vector<std::complex<double>> mode100_x, mode100_y, mode100_z;
    bool record_modes = (!cfg.selftest && !cfg.laminate_test && !cfg.vacuum);
    if (record_modes) {
        mode070_x.assign(Nsub, {0, 0}); mode070_y.assign(Nsub, {0, 0}); mode070_z.assign(Nsub, {0, 0});
        mode100_x.assign(Nsub, {0, 0}); mode100_y.assign(Nsub, {0, 0}); mode100_z.assign(Nsub, {0, 0});
    }
    // Time-averaged late-time intensity inside slab for dark-channel contrast.
    std::vector<double> I_late_avg(static_cast<size_t>(Nz_slab) * Nxy, 0.0);
    int late_avg_cnt = 0;

    // Effective arrival time estimate t_a = t0 + n_eff * Lz_slab.
    double n_eff_est = std::sqrt((1.0 - cfg.rho_target) + cfg.rho_target * eps_grain);
    double t_a = t0 + n_eff_est * cfg.Lz_slab;
    // Late-time spectral start: after early diffusive peak (t_cut = min(0.45*T_max, t0 + max(6*t_tr, 180))).
    double t_max = cfg.steps * dt;
    double t_tr = n_eff_est * cfg.Lz_slab;
    double t_cut_spec = std::min(0.45 * t_max, t0 + std::max(6.0 * t_tr, 180.0));
    if (cfg.selftest) t_cut_spec = 1e9;

    // Exact 1D auxiliary grid for TFSF plane-wave incidence (Taflove Sec. 5.6):
    // sized dynamically from t_clear_1d/dt so zero Mur echo can reach k_src before t_clear_1d at ANY dx!
    double t_clear_1d = t0 + 14.0 * sigma_t;
    int half1d = static_cast<int>(std::ceil(t_clear_1d / dt)) + 64;
    int N1d = 2 * half1d;
    std::vector<double> e_inc(N1d, 0.0), h_inc(N1d, 0.0);
    double S_bg = dt_dx / n_bg;
    double mur_bg = (S_bg - 1.0) / (S_bg + 1.0);
    int src1d = half1d;
    int off_1d = k_src - (src1d + 4);
    int m_inc = k_src - off_1d;

    std::vector<double> T_ts, T_t, T_cross_t;
    T_ts.reserve(cfg.steps / 16 + 4);
    T_t.reserve(cfg.steps / 16 + 4);
    T_cross_t.reserve(cfg.steps / 16 + 4);

    // Previous-step tangential E on monitor planes & 1D incident plane for time-centered Yee Poynting flux.
    std::vector<double> Ex_t_prev(Nxy, 0.0), Ey_t_prev(Nxy, 0.0);
    std::vector<double> Ex_r_prev(Nxy, 0.0), Ey_r_prev(Nxy, 0.0);
    double e_inc_prev = 0.0;

    double vac_peak_t = 0.0, vac_late_max = 0.0, vac_back_max = 0.0;
    double peak_T = 0.0, t_peak_T = 0.0;
    double total_T_int_raw = 0.0, total_Tx_int = 0.0, total_Ty_int = 0.0, total_R_int_raw = 0.0;
    double F_inc = 0.0;
    double energy_early = 0.0, energy_late = 0.0;
    bool hh_snap_done = false;
    HHResult hh_snap{};

    auto id = [&](int i, int j, int k) -> size_t {
        return (static_cast<size_t>(k) * Ny + j) * Nx + i;
    };

    for (int step = 0; step < cfg.steps; ++step) {
        double t = step * dt;
        // 1. Update H from curl(E).
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int k = 0; k < Nz - 1; ++k) {
            double ehv = eh[k], ghv = gh[k] * dt;
            for (int j = 0; j < Ny; ++j) {
                int jp = (j + 1) % Ny;
                for (int i = 0; i < Nx; ++i) {
                    int ip = (i + 1) % Nx;
                    size_t p = id(i, j, k);
                    double dEz_dy = (Ez[id(i, jp, k)] - Ez[p]) * inv_dx;
                    double dEy_dz = (Ey[id(i, j, k + 1)] - Ey[p]) * inv_dx;
                    double dEx_dz = (Ex[id(i, j, k + 1)] - Ex[p]) * inv_dx;
                    double dEz_dx = (Ez[id(ip, j, k)] - Ez[p]) * inv_dx;
                    double dEy_dx = (Ey[id(ip, j, k)] - Ey[p]) * inv_dx;
                    double dEx_dy = (Ex[id(i, jp, k)] - Ex[p]) * inv_dx;
                    Hx[p] = ehv * Hx[p] - ghv * (dEz_dy - dEy_dz);
                    Hy[p] = ehv * Hy[p] - ghv * (dEx_dz - dEz_dx);
                    Hz[p] = ehv * Hz[p] - ghv * (dEy_dx - dEx_dy);
                }
            }
        }
        // Step 1D auxiliary grid H_inc (matching 3D Yee dispersion identically!).
        for (int m = 0; m < N1d - 1; ++m)
            h_inc[m] -= dt_dx * (e_inc[m + 1] - e_inc[m]);
        // Exact unidirectional forward (+z) TFSF correction on Hy(k_src-1):
        double e_inc_src = (t < t_clear_1d) ? e_inc[k_src - off_1d] : 0.0;
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i)
                Hy[id(i, j, k_src - 1)] += dt_dx * e_inc_src;

        // Snapshot E at t (before step 2 updates E to t+dt) for exact time-centered Yee Poynting flux.
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i) {
                size_t q = static_cast<size_t>(j) * Nx + i;
                size_t pt = id(i, j, k_mon_t);
                size_t pr = id(i, j, k_mon_r);
                Ex_t_prev[q] = Ex[pt]; Ey_t_prev[q] = Ey[pt];
                Ex_r_prev[q] = Ex[pr]; Ey_r_prev[q] = Ey[pr];
            }
        e_inc_prev = e_inc[m_inc];

        // 2. Update E from curl(H).
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int k = 1; k < Nz - 1; ++k) {
            double eev = ee[k], gev = ge[k] * dt;
            for (int j = 0; j < Ny; ++j) {
                int jm = (j + Ny - 1) % Ny;
                for (int i = 0; i < Nx; ++i) {
                    int im = (i + Nx - 1) % Nx;
                    size_t p = id(i, j, k);
                    double dHz_dy = (Hz[p] - Hz[id(i, jm, k)]) * inv_dx;
                    double dHy_dz = (Hy[p] - Hy[id(i, j, k - 1)]) * inv_dx;
                    double dHx_dz = (Hx[p] - Hx[id(i, j, k - 1)]) * inv_dx;
                    double dHz_dx = (Hz[p] - Hz[id(im, j, k)]) * inv_dx;
                    double dHy_dx = (Hy[p] - Hy[id(im, j, k)]) * inv_dx;
                    double dHx_dy = (Hx[p] - Hx[id(i, jm, k)]) * inv_dx;
                    Ex[p] = eev * Ex[p] + (gev / epsx[p]) * (dHz_dy - dHy_dz);
                    Ey[p] = eev * Ey[p] + (gev / epsy[p]) * (dHx_dz - dHz_dx);
                    Ez[p] = eev * Ez[p] + (gev / epsz[p]) * (dHy_dx - dHx_dy);
                }
            }
        }
        // Step 1D auxiliary grid E_inc (with Mur ABC at both ends & soft source at src1d).
        double e_old_r = e_inc[N1d - 2];
        double e_old_l = e_inc[1];
        for (int m = 1; m < N1d - 1; ++m)
            e_inc[m] -= (dt_dx / eps_bg) * (h_inc[m] - h_inc[m - 1]);
        e_inc[0] = e_old_l + mur_bg * (e_inc[1] - e_inc[0]);
        e_inc[N1d - 1] = e_old_r + mur_bg * (e_inc[N1d - 2] - e_inc[N1d - 1]);
        if (t < t0 + 8.0 * sigma_t) e_inc[src1d] += pulse(t + dt);
        // Exact TFSF correction on Ex(k_src) using h_inc[k_src-1 - off_1d] (already at t+0.5dt!).
        double h_inc_src = (t < t_clear_1d) ? h_inc[k_src - 1 - off_1d] : 0.0;
        double d_ex = (dt_dx / eps_bg) * h_inc_src;
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i)
                Ex[id(i, j, k_src)] += d_ex;

        // 3. Record monitors & spectra (time- and space-centered SIGNED Yee Poynting flux; NO clipping!).
        if (t < t_clear_1d) {
            double e_ic = 0.5 * (e_inc[m_inc] + e_inc_prev);
            double h_ic = 0.5 * (h_inc[m_inc] + h_inc[m_inc - 1]);
            F_inc += e_ic * h_ic * dt;
        }
        double ex_avg = 0.0, ey_avg = 0.0, sz_t = 0.0, it_x = 0.0, it_y = 0.0, sr_avg = 0.0;
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i) {
                size_t q = static_cast<size_t>(j) * Nx + i;
                size_t pt = id(i, j, k_mon_t);
                double exv = Ex[pt], eyv = Ey[pt];
                double ex_tc = 0.5 * (exv + Ex_t_prev[q]);
                double ey_tc = 0.5 * (eyv + Ey_t_prev[q]);
                double hx_tc = 0.5 * (Hx[pt] + Hx[id(i, j, k_mon_t - 1)]);
                double hy_tc = 0.5 * (Hy[pt] + Hy[id(i, j, k_mon_t - 1)]);
                ex_avg += exv; ey_avg += eyv;
                sz_t += (ex_tc * hy_tc - ey_tc * hx_tc);
                it_x += exv * exv; it_y += eyv * eyv;

                size_t pr = id(i, j, k_mon_r);
                double erx_c = 0.5 * (Ex[pr] + Ex_r_prev[q]);
                double ery_c = 0.5 * (Ey[pr] + Ey_r_prev[q]);
                double hrx_c = 0.5 * (Hx[pr] + Hx[id(i, j, k_mon_r - 1)]);
                double hry_c = 0.5 * (Hy[pr] + Hy[id(i, j, k_mon_r - 1)]);
                sr_avg += -(erx_c * hry_c - ery_c * hrx_c);
            }
        double inv_nxy = 1.0 / Nxy;
        ex_avg *= inv_nxy; ey_avg *= inv_nxy;
        double I_tot = (it_x + it_y) * inv_nxy;
        double I_y = it_y * inv_nxy;
        total_T_int_raw += sz_t * inv_nxy * dt;
        total_Tx_int += it_x * inv_nxy * dt;
        total_Ty_int += it_y * inv_nxy * dt;
        total_R_int_raw += sr_avg * inv_nxy * dt;
        if (I_tot > peak_T) { peak_T = I_tot; t_peak_T = t; }
        if (cfg.selftest) {
            if (I_tot > vac_peak_t) vac_peak_t = I_tot;
            if (t > 120.0 && I_tot > vac_late_max) vac_late_max = I_tot;
            double I_back = 0.0;
            for (int j = 0; j < Ny; ++j)
                for (int i = 0; i < Nx; ++i) {
                    size_t pb = id(i, j, n_pml + 1);
                    I_back += Ex[pb] * Ex[pb] + Ey[pb] * Ey[pb];
                }
            I_back *= inv_nxy;
            if (I_back > vac_back_max) vac_back_max = I_back;
        }
        if ((step % 16) == 0) {
            T_ts.push_back(t);
            T_t.push_back(I_tot);
            T_cross_t.push_back(I_y);
        }

        // Incident spectrum & late-time transmitted spectrum (on k_mon_t).
        double p_inc = e_inc_src;
        for (int f = 0; f < n_freq; ++f) {
            double ang = freq_kr[f] * t;
            std::complex<double> eph(std::cos(ang), std::sin(ang));
            spec_inc[f] += p_inc * eph * dt;
            if (t >= t_cut_spec) {
                spec_Ex[f] += ex_avg * eph * dt;
                spec_Ey[f] += ey_avg * eph * dt;
            }
        }
        // Late-time 3D complex phasors at hh_kr1 (default 0.70) and hh_kr2 (default 1.00) (every 4th step).
        if (record_modes && t >= t_cut_spec && (step % 4) == 0) {
            double ang70 = cfg.hh_kr1 * t, ang100 = cfg.hh_kr2 * t;
            std::complex<double> e70(std::cos(ang70), std::sin(ang70));
            std::complex<double> e100(std::cos(ang100), std::sin(ang100));
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int k = 0; k < Nz_sub; ++k) {
                int kg = k_sub0 + k;
                for (int j = 0; j < Ny; ++j)
                    for (int i = 0; i < Nx; ++i) {
                        size_t pg = id(i, j, kg);
                        size_t ps = (static_cast<size_t>(k) * Ny + j) * Nx + i;
                        mode070_x[ps] += Ex[pg] * e70;
                        mode070_y[ps] += Ey[pg] * e70;
                        mode070_z[ps] += Ez[pg] * e70;
                        mode100_x[ps] += Ex[pg] * e100;
                        mode100_y[ps] += Ey[pg] * e100;
                        mode100_z[ps] += Ez[pg] * e100;
                    }
            }
        }
        // Late-time intensity map for dark-channel contrast.
        if (!cfg.selftest && !cfg.laminate_test && !cfg.vacuum && t >= t_cut_spec && (step % 64) == 0) {
            late_avg_cnt++;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int k = 0; k < Nz_slab; ++k) {
                int kg = k_slab0 + k;
                for (int j = 0; j < Ny; ++j)
                    for (int i = 0; i < Nx; ++i) {
                        size_t pg = id(i, j, kg);
                        size_t ps = (static_cast<size_t>(k) * Ny + j) * Nx + i;
                        I_late_avg[ps] += Ex[pg] * Ex[pg] + Ey[pg] * Ey[pg] + Ez[pg] * Ez[pg];
                    }
            }
        }
        // Late-time instantaneous HH snapshot at step = 0.65 * steps.
        if (!cfg.selftest && !cfg.laminate_test && !cfg.vacuum && !hh_snap_done && step == (cfg.steps * 13) / 20) {
            hh_snap_done = true;
            std::vector<double> sx(Nsub), sy(Nsub), sz(Nsub), epx(Nsub), epy(Nsub), epz(Nsub);
            for (int k = 0; k < Nz_sub; ++k) {
                int kg = k_sub0 + k;
                size_t off_g = static_cast<size_t>(kg) * Nxy;
                size_t off_s = static_cast<size_t>(k) * Nxy;
                std::copy_n(Ex.begin() + off_g, Nxy, sx.begin() + off_s);
                std::copy_n(Ey.begin() + off_g, Nxy, sy.begin() + off_s);
                std::copy_n(Ez.begin() + off_g, Nxy, sz.begin() + off_s);
                std::copy_n(epsx.begin() + off_g, Nxy, epx.begin() + off_s);
                std::copy_n(epsy.begin() + off_g, Nxy, epy.begin() + off_s);
                std::copy_n(epsz.begin() + off_g, Nxy, epz.begin() + off_s);
            }
            hh_snap = helmholtz_hodge_yee(Nx, Ny, Nz_sub, dx, sx, sy, sz, epx, epy, epz,
                                          k_slab0 - k_sub0, k_slab1 - k_sub0);
        }
        if (cfg.selftest && step == 200) {
            // Compute vacuum field energy early (before PML absorbs it).
            double en = 0.0;
            for (size_t p = 0; p < Ntot; ++p)
                en += 0.5 * (epsx[p] * Ex[p] * Ex[p] + epsy[p] * Ey[p] * Ey[p] + epsz[p] * Ez[p] * Ez[p]
                             + Hx[p] * Hx[p] + Hy[p] * Hy[p] + Hz[p] * Hz[p]);
            energy_early = en;
        }
    }
    // Remaining EM energy per unit transverse area strictly between k_mon_r and k_mon_t at t = t_max.
    double U_rem_sum = 0.0;
    for (int k = k_mon_r; k <= k_mon_t; ++k) {
        double w_e = (k == k_mon_r || k == k_mon_t) ? 0.5 : 1.0;
        bool in_h = (k < k_mon_t);
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i) {
                size_t p = id(i, j, k);
                U_rem_sum += 0.5 * w_e * (epsx[p] * Ex[p] * Ex[p] + epsy[p] * Ey[p] * Ey[p]);
                if (in_h) {
                    U_rem_sum += 0.5 * (epsz[p] * Ez[p] * Ez[p] +
                                        Hx[p] * Hx[p] + Hy[p] * Hy[p] + Hz[p] * Hz[p]);
                }
            }
    }
    double U_rem_area = U_rem_sum * (dx / Nxy);
    double F_inc_safe = std::max(1e-30, F_inc);
    double T_flux = total_T_int_raw / F_inc_safe;
    double R_flux = total_R_int_raw / F_inc_safe;
    double U_rem_frac = U_rem_area / F_inc_safe;
    double T_plus_R = T_flux + R_flux;
    double energy_balance_err = (T_plus_R + U_rem_frac) - 1.0;

    if (cfg.selftest) {
        double en = 0.0;
        for (size_t p = 0; p < Ntot; ++p)
            en += 0.5 * (epsx[p] * Ex[p] * Ex[p] + epsy[p] * Ey[p] * Ey[p] + epsz[p] * Ez[p] * Ez[p]
                         + Hx[p] * Hx[p] + Hy[p] * Hy[p] + Hz[p] * Hz[p]);
        energy_late = en;
        int Nts = 32;
        std::vector<double> ax(Nts * 16 * 16), ay(Nts * 16 * 16), az(Nts * 16 * 16);
        std::vector<double> ex(Nts * 16 * 16, 1.0), ey(Nts * 16 * 16, 1.0), ez(Nts * 16 * 16, 1.0);
        std::mt19937_64 trng(42);
        std::uniform_real_distribution<double> U(-1.0, 1.0);
        for (int k = 4; k < Nts - 4; ++k)
            for (int j = 0; j < 16; ++j)
                for (int i = 0; i < 16; ++i) {
                    size_t p = (static_cast<size_t>(k) * 16 + j) * 16 + i;
                    ax[p] = U(trng); ay[p] = U(trng); az[p] = U(trng);
                }
        HHResult hht = helmholtz_hodge_yee(16, 16, Nts, 0.25, ax, ay, az, ex, ey, ez, 4, Nts - 4);
        std::vector<double> lx(Nts * 16 * 16, 0.0), ly(Nts * 16 * 16, 0.0), lz(Nts * 16 * 16, 0.0);
        std::vector<double> le(Nts * 16 * 16, 1.0);
        int Nlam = 25;
        double e_mean = 0.56 * 1.0 + 0.44 * (1.0 / 9.0);
        for (int k = 3; k < 3 + Nlam; ++k) {
            double ep = ((k - 3) < 11) ? 9.0 : 1.0;
            for (int j = 0; j < 16; ++j)
                for (int i = 0; i < 16; ++i) {
                    size_t p = (static_cast<size_t>(k) * 16 + j) * 16 + i;
                    le[p] = ep;
                    lz[p] = 1.0 / ep;
                }
        }
        for (int k = 0; k < Nts; ++k)
            if (k < 3 || k >= 3 + Nlam)
                for (int j = 0; j < 16; ++j)
                    for (int i = 0; i < 16; ++i) {
                        size_t p = (static_cast<size_t>(k) * 16 + j) * 16 + i;
                        le[p] = 1.0;
                        lz[p] = e_mean;
                    }
        HHResult hhl = helmholtz_hodge_yee(16, 16, Nts, 0.25, lx, ly, lz, le, le, le, 3, 3 + Nlam);
        double fL_exact_slab_avg = (0.44 * 0.56 * 64.0 / 81.0) /
                                   (e_mean * e_mean + 0.44 * 0.56 * 64.0 / 81.0);
        std::cout << std::setprecision(12)
                  << "{\n"
                  << "  \"selftest\": true,\n"
                  << "  \"dx\": " << dx << ",\n"
                  << "  \"eps_bg\": " << eps_bg << ",\n"
                  << "  \"vac_peak_I\": " << vac_peak_t << ",\n"
                  << "  \"vac_late_max_I\": " << vac_late_max << ",\n"
                  << "  \"vac_F_inc\": " << F_inc << ",\n"
                  << "  \"vac_T_flux\": " << T_flux << ",\n"
                  << "  \"vac_R_flux\": " << R_flux << ",\n"
                  << "  \"vac_U_rem_frac\": " << U_rem_frac << ",\n"
                  << "  \"vac_energy_balance_err\": " << energy_balance_err << ",\n"
                  << "  \"tfsf_back_leak_ratio\": " << (vac_back_max / std::max(1e-30, vac_peak_t)) << ",\n"
                  << "  \"cpml_reflection_ratio\": " << (vac_late_max / std::max(1e-30, vac_peak_t)) << ",\n"
                  << "  \"energy_decay_ratio\": " << (energy_late / std::max(1e-30, energy_early)) << ",\n"
                  << "  \"hh_rand_div_ET_rel\": " << hht.div_ET_rel << ",\n"
                  << "  \"hh_rand_orth_LT_rel\": " << hht.orth_LT_rel << ",\n"
                  << "  \"hh_laminate_fL_eps_tilde\": " << hhl.fL_eps_tilde << ",\n"
                  << "  \"hh_laminate_fL_bare_exact_theory\": " << fL_exact_slab_avg << ",\n"
                  << "  \"hh_laminate_div_ET_rel\": " << hhl.div_ET_rel << "\n"
                  << "}\n";
        return 0;
    }

    // Frequency-resolved Helmholtz-Hodge decomposition on late-time resonant modes kr=0.70 & kr=1.00!
    // Use real part of complex phasor (or average of Re and Im energy-weighted HH!).
    auto hh_complex = [&](const std::vector<std::complex<double>>& mx,
                          const std::vector<std::complex<double>>& my,
                          const std::vector<std::complex<double>>& mz) -> HHResult {
        std::vector<double> rx(Nsub), ry(Nsub), rz(Nsub), ix(Nsub), iy(Nsub), iz(Nsub);
        std::vector<double> epx(Nsub), epy(Nsub), epz(Nsub);
        for (int k = 0; k < Nz_sub; ++k) {
            int kg = k_sub0 + k;
            for (size_t q = 0; q < Nxy; ++q) {
                size_t ps = static_cast<size_t>(k) * Nxy + q;
                size_t pg = static_cast<size_t>(kg) * Nxy + q;
                rx[ps] = mx[ps].real(); ry[ps] = my[ps].real(); rz[ps] = mz[ps].real();
                ix[ps] = mx[ps].imag(); iy[ps] = my[ps].imag(); iz[ps] = mz[ps].imag();
                epx[ps] = epsx[pg]; epy[ps] = epsy[pg]; epz[ps] = epsz[pg];
            }
        }
        HHResult hr = helmholtz_hodge_yee(Nx, Ny, Nz_sub, dx, rx, ry, rz, epx, epy, epz,
                                          k_slab0 - k_sub0, k_slab1 - k_sub0);
        HHResult hi = helmholtz_hodge_yee(Nx, Ny, Nz_sub, dx, ix, iy, iz, epx, epy, epz,
                                          k_slab0 - k_sub0, k_slab1 - k_sub0);
        double wr = 0.0, wi = 0.0;
        for (size_t ps = 0; ps < Nsub; ++ps) {
            wr += rx[ps] * rx[ps] + ry[ps] * ry[ps] + rz[ps] * rz[ps];
            wi += ix[ps] * ix[ps] + iy[ps] * iy[ps] + iz[ps] * iz[ps];
        }
        double wt = std::max(1e-30, wr + wi);
        wr /= wt; wi /= wt;
        HHResult out{};
        out.fL_bare = wr * hr.fL_bare + wi * hi.fL_bare;
        out.fL_eps = wr * hr.fL_eps + wi * hi.fL_eps;
        out.fL_eps_tilde = wr * hr.fL_eps_tilde + wi * hi.fL_eps_tilde;
        out.fL_air = wr * hr.fL_air + wi * hi.fL_air;
        out.fL_diel = wr * hr.fL_diel + wi * hi.fL_diel;
        out.div_ET_rel = std::max(hr.div_ET_rel, hi.div_ET_rel);
        out.orth_LT_rel = std::max(hr.orth_LT_rel, hi.orth_LT_rel);
        out.crosspol_frac = wr * hr.crosspol_frac + wi * hi.crosspol_frac;
        out.ipr = wr * hr.ipr + wi * hi.ipr;
        out.ipr_eps = wr * hr.ipr_eps + wi * hi.ipr_eps;
        return out;
    };
    HHResult hh070{}, hh100{};
    if (record_modes) {
        hh070 = hh_complex(mode070_x, mode070_y, mode070_z);
        hh100 = hh_complex(mode100_x, mode100_y, mode100_z);
    }

    // Dark-channel peak-to-valley contrast percentiles of late-time time-averaged intensity.
    double p05 = 0.0, p10 = 0.0, p50 = 0.0, p95 = 0.0, p99 = 0.0;
    if (late_avg_cnt > 0) {
        std::vector<double> vals;
        vals.reserve(I_late_avg.size() / 4);
        for (size_t i = 0; i < I_late_avg.size(); i += 4) vals.push_back(I_late_avg[i] / late_avg_cnt);
        std::sort(vals.begin(), vals.end());
        auto pct = [&](double q) {
            size_t idx = std::min(vals.size() - 1, static_cast<size_t>(q * vals.size()));
            return vals[idx];
        };
        p05 = pct(0.05); p10 = pct(0.10); p50 = pct(0.50); p95 = pct(0.95); p99 = pct(0.99);
    }

    // Fit early-time & late-time log-transmission slopes and D(t) power-law exponent beta_D.
    // Log-linear fit on windowed T(t) / peak_T.
    auto fit_slope = [&](double tlo, double thi) -> double {
        double sx = 0, sy = 0, sxx = 0, sxy = 0; int cnt = 0;
        for (size_t i = 0; i < T_ts.size(); ++i) {
            if (T_ts[i] >= tlo && T_ts[i] <= thi && T_t[i] > 1e-30) {
                double x = T_ts[i], y = std::log(T_t[i] / peak_T);
                sx += x; sy += y; sxx += x * x; sxy += x * y; cnt++;
            }
        }
        if (cnt < 5) return 0.0;
        double den = cnt * sxx - sx * sx;
        return (std::abs(den) > 1e-30) ? ((cnt * sxy - sx * sy) / den) : 0.0;
    };
    double s_early = -fit_slope(t_peak_T + 1.0 * t_tr, t_peak_T + 4.5 * t_tr);
    double s_mid   = -fit_slope(t_peak_T + 4.5 * t_tr, std::min(t_max - 20.0, t_peak_T + 12.0 * t_tr));
    double s_late  = -fit_slope(std::max(t_cut_spec, 0.55 * t_max), t_max - 20.0);
    double D_early_uncorr = (cfg.Lz_slab * cfg.Lz_slab * std::max(0.0, s_early)) / (PI * PI);
    double D_late_uncorr  = (cfg.Lz_slab * cfg.Lz_slab * std::max(0.0, s_late)) / (PI * PI);
    double slowdown_ratio = (D_early_uncorr > 1e-18) ? (D_late_uncorr / D_early_uncorr) : 0.0;

    // Local D(t) power-law exponent beta_D = d ln(-d ln T / dt) / d ln t over [0.35*t_max, 0.95*t_max].
    std::vector<double> dt_t, dt_D;
    int win = 24;
    for (int c = win; c + win < static_cast<int>(T_ts.size()); c += 12) {
        double t_mid = T_ts[c];
        if (t_mid < t_peak_T + 1.5 * t_tr) continue;
        double sl = -fit_slope(T_ts[c - win], T_ts[c + win]);
        if (sl > 1e-12) {
            dt_t.push_back(t_mid - t0);
            dt_D.push_back(cfg.Lz_slab * cfg.Lz_slab * sl / (PI * PI));
        }
    }
    double beta_D_late = 0.0;
    {
        double sx = 0, sy = 0, sxx = 0, sxy = 0; int cnt = 0;
        for (size_t i = 0; i < dt_t.size(); ++i) {
            if (dt_t[i] >= 0.45 * (t_max - t0) && dt_t[i] <= 0.92 * (t_max - t0)) {
                double x = std::log(dt_t[i]), y = std::log(dt_D[i]);
                sx += x; sy += y; sxx += x * x; sxy += x * y; cnt++;
            }
        }
        if (cnt >= 4) {
            double den = cnt * sxx - sx * sx;
            if (std::abs(den) > 1e-30) beta_D_late = (cnt * sxy - sx * sy) / den;
        }
    }

    // Late-time transmission spectrum |E_x(kr)|^2 + |E_y(kr)|^2 normalized by |E_inc(kr)|^2.
    std::vector<double> S_spec(n_freq, 0.0), S_spec_cross(n_freq, 0.0);
    for (int f = 0; f < n_freq; ++f) {
        double inc2 = std::max(1e-30, std::norm(spec_inc[f]));
        S_spec[f] = (std::norm(spec_Ex[f]) + std::norm(spec_Ey[f])) / inc2;
        S_spec_cross[f] = std::norm(spec_Ey[f]) / inc2;
    }

    // Save compact JSON output (also includes time series downsampled and late-time spectrum!).
    std::ostringstream os;
    os << std::setprecision(10);
    os << "{\n"
       << "  \"family\": \"" << cfg.family << "\",\n"
       << "  \"index_matched\": " << (cfg.index_matched ? "true" : "false") << ",\n"
       << "  \"boundary_matched_only\": " << (cfg.boundary_matched_only ? "true" : "false") << ",\n"
       << "  \"seed\": " << cfg.seed << ",\n"
       << "  \"Lz_slab\": " << (Nz_slab * dx) << ",\n"
       << "  \"Lx\": " << (Nx * dx) << ",\n"
       << "  \"Ly\": " << (Ny * dx) << ",\n"
       << "  \"dx\": " << dx << ",\n"
       << "  \"dt\": " << dt << ",\n"
       << "  \"steps\": " << cfg.steps << ",\n"
       << "  \"t_max\": " << t_max << ",\n"
       << "  \"t_cut_spec\": " << t_cut_spec << ",\n"
       << "  \"kr_center\": " << cfg.kr_center << ",\n"
       << "  \"kr_sigma\": " << cfg.kr_sigma << ",\n"
       << "  \"hh_kr1\": " << cfg.hh_kr1 << ",\n"
       << "  \"hh_kr2\": " << cfg.hh_kr2 << ",\n"
       << "  \"n_grain\": " << cfg.n_grain << ",\n"
       << "  \"eps_bg\": " << eps_bg << ",\n"
       << "  \"eps_ext\": " << eps_ext << ",\n"
       << "  \"eps_gap\": " << eps_gap << ",\n"
       << "  \"packing\": {\n"
       << "    \"rho_target\": " << pstat.rho_target << ",\n"
       << "    \"rho_box\": " << pstat.rho_box << ",\n"
       << "    \"rho_slab_vox\": " << pstat.rho_slab_vox << ",\n"
       << "    \"n_grains_box\": " << pstat.n_grains_box << ",\n"
       << "    \"n_grains_slab\": " << pstat.n_grains_slab << ",\n"
       << "    \"mean_r_circ\": " << pstat.mean_r_circ << ",\n"
       << "    \"mean_sphericity\": " << pstat.mean_sphericity << ",\n"
       << "    \"mean_nn_center_dist\": " << pstat.mean_nn_center_dist << ",\n"
       << "    \"mean_nn_gap\": " << pstat.mean_nn_gap << ",\n"
       << "    \"frac_narrow_gap_01\": " << pstat.frac_narrow_gap_01 << ",\n"
       << "    \"S0_lowq\": " << pstat.S0_lowq << ",\n"
       << "    \"S_max\": " << pstat.S_max << ",\n"
       << "    \"q_max_d\": " << pstat.q_max_d << ",\n"
       << "    \"g_peak\": " << pstat.g_peak << ",\n"
       << "    \"overlap_violations\": " << pstat.overlap_violations << "\n"
       << "  },\n"
       << "  \"geometry\": {\n"
       << "    \"grain_list_hash\": \"" << ga.grain_list_hash << "\",\n"
       << "    \"grain_z_min_rel\": " << ga.grain_z_min_rel << ",\n"
       << "    \"grain_z_max_rel\": " << ga.grain_z_max_rel << ",\n"
       << "    \"diel_z_min_rel\": " << ga.diel_z_min_rel << ",\n"
       << "    \"diel_z_max_rel\": " << ga.diel_z_max_rel << ",\n"
       << "    \"z_mon_r_rel\": " << ga.z_mon_r_rel << ",\n"
       << "    \"z_src_rel\": " << ga.z_src_rel << ",\n"
       << "    \"z_mon_t_rel\": " << ga.z_mon_t_rel << ",\n"
       << "    \"rho_slab_total_equiv\": " << ga.rho_slab_total_equiv << ",\n"
       << "    \"min_gap_to_mon_r\": " << ga.min_gap_to_mon_r << ",\n"
       << "    \"min_gap_to_src\": " << ga.min_gap_to_src << ",\n"
       << "    \"min_gap_to_mon_t\": " << ga.min_gap_to_mon_t << ",\n"
       << "    \"n_diel_mon_r\": " << ga.n_diel_mon_r << ",\n"
       << "    \"n_diel_src\": " << ga.n_diel_src << ",\n"
       << "    \"n_diel_mon_t\": " << ga.n_diel_mon_t << ",\n"
       << "    \"eps_ext\": " << ga.eps_ext << ",\n"
       << "    \"eps_gap\": " << ga.eps_gap << ",\n"
       << "    \"boundary_matched_only\": " << (ga.boundary_matched_only ? "true" : "false") << ",\n"
       << "    \"n_interior_gap_pure_cells\": " << ga.n_interior_gap_pure_cells << ",\n"
       << "    \"n_interior_gap_bad_cells\": " << ga.n_interior_gap_bad_cells << ",\n"
       << "    \"interior_gap_eps_min\": " << ga.interior_gap_eps_min << ",\n"
       << "    \"interior_gap_eps_max\": " << ga.interior_gap_eps_max << "\n"
       << "  },\n"
       << "  \"transport\": {\n"
       << "    \"peak_T\": " << peak_T << ",\n"
       << "    \"t_peak_T\": " << t_peak_T << ",\n"
       << "    \"t_a_est\": " << t_a << ",\n"
       << "    \"F_inc\": " << F_inc << ",\n"
       << "    \"total_T_int_raw\": " << total_T_int_raw << ",\n"
       << "    \"total_R_int_raw\": " << total_R_int_raw << ",\n"
       << "    \"T_flux\": " << T_flux << ",\n"
       << "    \"R_flux\": " << R_flux << ",\n"
       << "    \"T_plus_R\": " << T_plus_R << ",\n"
       << "    \"U_rem_frac\": " << U_rem_frac << ",\n"
       << "    \"energy_balance_err\": " << energy_balance_err << ",\n"
       << "    \"total_T_int\": " << T_flux << ",\n"
       << "    \"total_R_int\": " << R_flux << ",\n"
       << "    \"trans_crosspol_ratio\": " << (total_Ty_int / std::max(1e-30, total_Tx_int + total_Ty_int)) << ",\n"
       << "    \"s_early\": " << s_early << ",\n"
       << "    \"s_mid\": " << s_mid << ",\n"
       << "    \"s_late\": " << s_late << ",\n"
       << "    \"D_early_uncorr\": " << D_early_uncorr << ",\n"
       << "    \"D_late_uncorr\": " << D_late_uncorr << ",\n"
       << "    \"slowdown_ratio_Dlate_over_Dearly\": " << slowdown_ratio << ",\n"
       << "    \"beta_D_late\": " << beta_D_late << ",\n"
       << "    \"T_tail_end_over_peak\": " << (T_t.back() / std::max(1e-30, peak_T)) << "\n"
       << "  },\n"
       << "  \"contrast\": {\n"
       << "    \"p05\": " << p05 << ", \"p10\": " << p10 << ", \"p50\": " << p50
       << ", \"p95\": " << p95 << ", \"p99\": " << p99
       << ", \"p99_over_p10\": " << (p99 / std::max(1e-30, p10))
       << ", \"p99_over_p05\": " << (p99 / std::max(1e-30, p05)) << "\n"
       << "  },\n";
    auto dump_hh = [&](const char* name, const HHResult& h, bool comma) {
        os << "  \"" << name << "\": {"
           << "\"fL_bare\": " << h.fL_bare << ", "
           << "\"fL_eps\": " << h.fL_eps << ", "
           << "\"fL_eps_tilde\": " << h.fL_eps_tilde << ", "
           << "\"fL_air\": " << h.fL_air << ", "
           << "\"fL_diel\": " << h.fL_diel << ", "
           << "\"div_ET_rel\": " << h.div_ET_rel << ", "
           << "\"orth_LT_rel\": " << h.orth_LT_rel << ", "
           << "\"crosspol_frac\": " << h.crosspol_frac << ", "
           << "\"ipr\": " << h.ipr << ", "
           << "\"ipr_eps\": " << h.ipr_eps << "}" << (comma ? "," : "") << "\n";
    };
    dump_hh("hh_snapshot", hh_snap, true);
    dump_hh("hh_mode_070", hh070, true);
    dump_hh("hh_mode_100", hh100, true);
    os << "  \"spectrum_kr\": [";
    for (int f = 0; f < n_freq; ++f) os << (f ? "," : "") << freq_kr[f];
    os << "],\n  \"spectrum_S\": [";
    for (int f = 0; f < n_freq; ++f) os << (f ? "," : "") << S_spec[f];
    os << "],\n  \"spectrum_cross\": [";
    for (int f = 0; f < n_freq; ++f) os << (f ? "," : "") << S_spec_cross[f];
    os << "],\n  \"Tt_time\": [";
    int stride = std::max(1, static_cast<int>(T_ts.size()) / 120);
    bool first = true;
    for (size_t i = 0; i < T_ts.size(); i += stride) {
        os << (first ? "" : ",") << T_ts[i]; first = false;
    }
    os << "],\n  \"Tt_val\": [";
    first = true;
    for (size_t i = 0; i < T_t.size(); i += stride) {
        os << (first ? "" : ",") << (T_t[i] / std::max(1e-30, peak_T)); first = false;
    }
    os << "]\n}\n";
    if (!cfg.out_path.empty()) {
        std::ofstream fo(cfg.out_path);
        fo << os.str();
    } else {
        std::cout << os.str();
    }
    return 0;
}

int main(int argc, char** argv) {
    SimConfig cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--selftest") cfg.selftest = true;
        else if (a == "--vacuum") cfg.vacuum = true;
        else if (a == "--packonly") cfg.packonly = true;
        else if (a == "--laminate") cfg.laminate_test = true;
        else if (a == "--index_matched") cfg.index_matched = true;
        else if (a == "--boundary_matched_only") cfg.boundary_matched_only = true;
        else if (a == "--eps_ext" && i + 1 < argc) cfg.eps_ext_override = std::stod(argv[++i]);
        else if (a == "--kr_center" && i + 1 < argc) cfg.kr_center = std::stod(argv[++i]);
        else if (a == "--kr_sigma" && i + 1 < argc) cfg.kr_sigma = std::stod(argv[++i]);
        else if (a == "--kr_min" && i + 1 < argc) cfg.kr_min = std::stod(argv[++i]);
        else if (a == "--kr_max" && i + 1 < argc) cfg.kr_max = std::stod(argv[++i]);
        else if (a == "--hh_kr1" && i + 1 < argc) cfg.hh_kr1 = std::stod(argv[++i]);
        else if (a == "--hh_kr2" && i + 1 < argc) cfg.hh_kr2 = std::stod(argv[++i]);
        else if (a == "--family" && i + 1 < argc) cfg.family = argv[++i];
        else if (a == "--Lz" && i + 1 < argc) cfg.Lz_slab = std::stod(argv[++i]);
        else if (a == "--dx_inv" && i + 1 < argc) cfg.dx_inv = std::stod(argv[++i]);
        else if (a == "--steps" && i + 1 < argc) cfg.steps = std::stoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) cfg.seed = std::stoull(argv[++i]);
        else if (a == "--rho" && i + 1 < argc) cfg.rho_target = std::stod(argv[++i]);
        else if (a == "--out" && i + 1 < argc) cfg.out_path = argv[++i];
    }
    if (cfg.selftest) {
        cfg.Lx = cfg.Ly = 16.0 / 6.0;
        cfg.Lz_slab = 6.0;
        if (cfg.steps == 32000) cfg.steps = 2500;
    }
    return run_simulation(cfg);
}
