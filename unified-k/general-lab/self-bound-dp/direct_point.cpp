#include "interval.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <iomanip>
#include <vector>

static constexpr int DN = 6;
static I DT() { return I(448146) / I(100000); }
static I DQ() { return I(69) / I(200); }
static I pos(I a) { return {std::max(0.0, a.l), std::max(0.0, a.h)}; }

struct Evaluation {
    I F, q, m, s, R, A, C, tmax;
    std::vector<I> den;
};

static Evaluation evaluate(const I& b, const I& w, const I& t,
                           const std::vector<I>& a, const std::vector<I>& Y) {
    I P[DN + 1], S[DN + 1];
    P[0] = I(1); S[0] = I(0);
    for (int i = 0; i < DN; ++i) {
        P[i + 1] = P[i] * (I(1) - a[i]);
        S[i + 1] = S[i] + a[i] * Y[i];
    }
    Evaluation e;
    e.q = P[DN]; e.C = I(1) / e.q; e.R = S[DN]; e.s = I(1) - Y[0];
    e.m = e.C - I(1) - e.R + w; e.A = I(1) - w / e.s;
    I kappa = I(2) * (I(1) - I(1) / isqrt(t));
    e.F = I(0); e.tmax = DT() * e.A * b / e.m;
    for (int i = 0; i < DN; ++i) {
        I U = I(1) - P[i] * Y[i];
        I D = I(1) - Y[i] + S[i] - w;
        I denominator = U - w;
        e.den.push_back(denominator);
        if (!(denominator.l > 0)) {
            std::fprintf(stderr, "nonpositive direct denominator\n");
            std::abort();
        }
        I z = DT() * e.A * U / e.m;
        I phi = pos(z - t) * kappa / t;
        I beta = (DT() * D - e.m + DT() * w * phi) / denominator;
        e.F = e.F + e.q * a[i] * Y[i] * beta;
    }
    return e;
}

static bool guaranteed_admissible(const I& b, const I& w, const I& t,
                                  const std::vector<I>& a, const std::vector<I>& Y,
                                  const Evaluation& e) {
    if (!(b.l > w.h && w.l > 0 && e.s.l > b.h)) return false;
    if (!(e.q.l > 0 && e.q.h < 1 && e.m.l > 0 && t.l >= 1)) return false;
    for (int i = 0; i < DN; ++i) {
        if (!(a[i].l > 0 && a[i].h < 1 && Y[i].l > 0 && e.den[i].l > 0)) return false;
        if (i > 0 && !(Y[i].h <= Y[i - 1].l)) return false;
    }
    if (!(Y[0].h <= (I(1) - b).l)) return false;
    I Q = I(1) - w / b;
    if (!((e.q * Q).l > DQ().l)) return false;
    if (!(e.m.h < (DT() * (b - w)).l)) return false;
    I clower = (DT() + I(1)) / DT();
    if (!(e.C.l >= clower.h)) return false;
    if (!(e.C.h <= ((DT() + I(1)) * e.R).l)) return false;
    if (!(t.h <= e.tmax.l)) return false;
    return true;
}

static I interval_relative(double centre, double eps) {
    return I(lo(centre * (1 - eps)), hi(centre * (1 + eps)));
}

static int run_one(double eps) {
    const double b0 = 0.0860, w0 = 0.002665042530769867, t0 = 1.60;
    const double av[DN] = {0.05392607355479224, 0.07032650302858064,
        0.08243326157264341, 0.09094647419952921,
        0.09730385369930686, 0.10258445716398634};
    const double y0 = 0.9136093032461746, drop = 0.001;
    I b = interval_relative(b0, eps), w = interval_relative(w0, eps);
    I t = interval_relative(t0, eps);
    std::vector<I> a(DN), Y(DN);
    for (int i = 0; i < DN; ++i) {
        a[i] = interval_relative(av[i], eps);
        Y[i] = interval_relative(y0 - i * drop, eps);
    }
    Evaluation e = evaluate(b, w, t, a, Y);
    bool ok = guaranteed_admissible(b, w, t, a, Y, e);
    std::cout << std::setprecision(17)
              << "{\"eps\":" << eps << ",\"guaranteed_admissible\":" << (ok ? "true" : "false")
              << ",\"F_lo\":" << e.F.l << ",\"F_hi\":" << e.F.h
              << ",\"certified\":" << (ok && e.F.h < 1 ? "true" : "false") << "}\n";
    return ok && e.F.h < 1 ? 0 : 1;
}

int main(int argc, char** argv) {
    if (argc == 1) return run_one(0.00001);
    int result = 0;
    for (int i = 1; i < argc; ++i) {
        int code = run_one(std::strtod(argv[i], nullptr));
        if (code != 0) result = code;
    }
    return result;
}
