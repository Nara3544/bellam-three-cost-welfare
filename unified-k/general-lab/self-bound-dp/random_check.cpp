#include "dp.hpp"
#include <array>
#include <chrono>
#include <iostream>
#include <random>

static constexpr int RN = 6;
static double RT() { return 448146.0 / 100000.0; }
static I RTI() { return I(448146) / I(100000); }

struct Full {
    double s, w, t, q, m, R, A, tmax;
    std::array<double, RN> a, Y;
    std::array<double, RN + 1> P, S;
};

static bool compute_full(Full& f) {
    f.P[0] = 1; f.S[0] = 0;
    for (int i = 0; i < RN; ++i) {
        if (!(f.a[i] > 0 && f.a[i] < 1 && f.Y[i] > 0)) return false;
        if (i > 0 && f.Y[i] > f.Y[i - 1]) return false;
        f.P[i + 1] = f.P[i] * (1 - f.a[i]);
        f.S[i + 1] = f.S[i] + f.a[i] * f.Y[i];
    }
    f.q = f.P[RN]; f.R = f.S[RN]; f.s = 1 - f.Y[0];
    if (!(f.s > 0 && f.w > 0 && f.w < f.s && f.q > 0 && f.q < 1)) return false;
    f.m = 1 / f.q - 1 - f.R + f.w;
    f.A = 1 - f.w / f.s;
    f.tmax = RT() * (f.s - f.w) / f.m;
    if (!(f.m > 0 && f.tmax >= 1 && f.t >= 1 && f.t <= f.tmax)) return false;
    if (!(f.q * (1 - f.w / f.s) > 69.0 / 200.0)) return false;
    if (!(f.m < RT() * (f.s - f.w))) return false;
    if (!(1 / f.q >= (RT() + 1) / RT())) return false;
    if (!(1 / f.q <= (RT() + 1) * f.R)) return false;
    return true;
}

static Full random_inner(const Full& centre, std::mt19937_64& rng) {
    std::uniform_real_distribution<double> U(0, 1);
    Full f = centre;
    for (int i = 0; i < RN - 1; ++i) f.a[i] = 0.0001 + 0.30 * U(rng);
    double product = 1;
    for (int i = 0; i < RN - 1; ++i) product *= 1 - f.a[i];
    f.a[RN - 1] = 1 - centre.q / product;
    double drop = 0;
    f.Y[0] = 1 - centre.s;
    for (int i = 1; i < RN; ++i) {
        drop += 0.08 * U(rng);
        f.Y[i] = f.Y[0] * std::exp(-drop);
    }
    f.t = centre.t; f.w = centre.w; f.s = centre.s; f.q = centre.q;
    compute_full(f);
    return f;
}

static Full random_feasible(std::mt19937_64& rng) {
    std::uniform_real_distribution<double> U(0, 1);
    for (int attempt = 0; attempt < 100000; ++attempt) {
        Full f{};
        f.s = 0.008 + 0.44 * U(rng);
        f.w = f.s * (0.0001 + 0.50 * U(rng));
        f.q = 0.36 + 0.39 * U(rng);
        for (int i = 0; i < RN - 1; ++i) f.a[i] = 0.0001 + 0.30 * U(rng);
        double product = 1;
        for (int i = 0; i < RN - 1; ++i) product *= 1 - f.a[i];
        f.a[RN - 1] = 1 - f.q / product;
        double drop = 0;
        f.Y[0] = 1 - f.s;
        for (int i = 1; i < RN; ++i) {
            drop += 0.08 * U(rng);
            f.Y[i] = f.Y[0] * std::exp(-drop);
        }
        f.m = 1 / f.q - 1 - f.R + f.w; // overwritten by compute_full
        f.R = 0;
        for (int i = 0; i < RN; ++i) f.R += f.a[i] * f.Y[i];
        f.m = 1 / f.q - 1 - f.R + f.w;
        f.tmax = RT() * (f.s - f.w) / f.m;
        if (!(f.m > 0 && f.tmax >= 1)) continue;
        f.t = 1 + (f.tmax - 1) * U(rng);
        if (attempt % 17 == 0) f.t = 1;
        if (attempt % 29 == 0) f.t = f.tmax;
        if (compute_full(f)) return f;
    }
    std::abort();
}

static I direct_F(const Full& f) {
    I a[RN], Y[RN];
    for (int i = 0; i < RN; ++i) { a[i] = I(f.a[i]); Y[i] = I(f.Y[i]); }
    I w(f.w), t(f.t), P[RN + 1], S[RN + 1];
    P[0] = I(1); S[0] = I(0);
    for (int i = 0; i < RN; ++i) {
        P[i + 1] = P[i] * (I(1) - a[i]);
        S[i + 1] = S[i] + a[i] * Y[i];
    }
    I q = P[RN], C = I(1) / q, R = S[RN], s = I(1) - Y[0];
    I m = C - I(1) - R + w, A = I(1) - w / s;
    I kappa = I(2) * (I(1) - I(1) / isqrt(t));
    I F(0);
    for (int i = 0; i < RN; ++i) {
        I U = I(1) - P[i] * Y[i], D = I(1) - Y[i] + S[i] - w;
        I den = U - w;
        if (!(den.l > 0)) std::abort();
        I z = RTI() * A * U / m;
        I phi = imax(I(0), z - t) * kappa / t;
        I beta = (RTI() * D - m + RTI() * w * phi) / den;
        F = F + q * a[i] * Y[i] * beta;
    }
    return F;
}

static Outer make_box(const Full& c, std::mt19937_64& rng) {
    std::uniform_real_distribution<double> U(0, 1);
    double es = 0.001 + 0.015 * U(rng), ew = 0.001 + 0.015 * U(rng);
    double et = 0.001 + 0.015 * U(rng), eq = 0.001 + 0.015 * U(rng);
    double em = 0.08 + 0.15 * U(rng);
    Outer o;
    o.s = I(lo(c.s * (1 - es)), hi(c.s * (1 + es)));
    o.w = I(lo(c.w * (1 - ew)), hi(c.w * (1 + ew)));
    o.t = I(lo(c.t * (1 - et)), hi(c.t * (1 + et)));
    o.q = I(lo(c.q * (1 - eq)), hi(c.q * (1 + eq)));
    o.m = I(lo(c.m * (1 - em)), hi(c.m * (1 + em)));
    o.t.l = std::max(1.0, o.t.l);
    o.terminal = false;
    for (int k = 0; k < 20 && o.w.h >= o.s.l; ++k) {
        o.s = I(lo(c.s * (1 - es / (k + 2))), hi(c.s * (1 + es / (k + 2))));
        o.w = I(lo(c.w * (1 - ew / (k + 2))), hi(c.w * (1 + ew / (k + 2))));
    }
    return o;
}

static Full maximiser() {
    Full f{};
    f.s = 0.08639069675382538; f.w = 0.002665042530769867;
    f.t = 1.626195939224667; f.q = 0.5943165401508038;
    const double av[RN] = {0.05392607355479224, 0.07032650302858064,
        0.08243326157264341, 0.09094647419952921,
        0.09730385369930686, 0.10258445716398634};
    for (int i = 0; i < RN; ++i) { f.a[i] = av[i]; f.Y[i] = 0.9136093032461746; }
    if (!compute_full(f)) std::abort();
    return f;
}

int main(int argc, char** argv) {
    int target = argc > 1 ? std::atoi(argv[1]) : 1000;
    int per_box = argc > 2 ? std::atoi(argv[2]) : 50;
    uint64_t seed = argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 20261222;
    bool near = argc > 4 && std::string(argv[4]) == "near";
    std::mt19937_64 rng(seed);
    Config cfg; cfg.np = 6; cfg.nx = 6;
    int paths = 0, boxes = 0, failures = 0;
    long long nodes = 0;
    double min_slack = INFINITY, max_direct = -INFINITY, max_bound = -INFINITY;
    auto begin = std::chrono::steady_clock::now();
    for (int attempt = 0; attempt < 200 && paths < target; ++attempt) {
        Full centre = near ? maximiser() : random_feasible(rng);
        Outer o = make_box(centre, rng);
        DP dp(o, cfg);
        if (!dp.safe) continue;
        double bound = dp.majorant_bound_state_pl();
        if (!std::isfinite(bound)) continue;
        ++boxes;
        nodes += dp.rigorous_nodes + dp.reach_nodes;
        max_bound = std::max(max_bound, bound);
        int accepted = 0;
        for (int attempt2 = 0; attempt2 < 30000 && accepted < per_box && paths < target; ++attempt2) {
            Full f = attempt2 % 1000 == 0 ? centre : random_inner(centre, rng);
            if (!compute_full(f)) continue;
            if (f.m < o.m.l || f.m > o.m.h) continue;
            I direct = direct_F(f);
            double slack = bound - direct.h;
            min_slack = std::min(min_slack, slack);
            max_direct = std::max(max_direct, direct.h);
            if (slack < 0) {
                ++failures;
                std::cerr << "DOMINANCE FAILURE slack=" << slack << " bound=" << bound
                          << " direct=" << direct.h << "\n";
            }
            ++accepted; ++paths;
        }
    }
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    std::cout << std::setprecision(17)
              << "{\"seed\":" << seed << ",\"paths\":" << paths << ",\"boxes\":" << boxes
              << ",\"failures\":" << failures << ",\"min_slack\":" << min_slack
              << ",\"max_direct_F\":" << max_direct << ",\"max_bound\":" << max_bound
              << ",\"dp_nodes\":" << nodes << ",\"elapsed_seconds\":" << elapsed
              << ",\"proof_status\":\"experimental_majorant_diagnostic\""
              << ",\"status\":\"" << (paths >= target && failures == 0 ? "PASS" : "FAIL") << "\"}\n";
    return paths >= target && failures == 0 ? 0 : 1;
}
