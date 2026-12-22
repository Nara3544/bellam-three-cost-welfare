#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <limits>

// One-ulp outward rounding after every floating operation, as in
// ../single-all/verify_weighted.cpp.  No fast-math or FP contraction is used.
inline double lo(double x) { return std::nextafter(x, -INFINITY); }
inline double hi(double x) { return std::nextafter(x, INFINITY); }

struct I {
    double l, h;
    I() : l(0), h(0) {}
    I(double v) : l(v), h(v) {}
    I(double a, double b) : l(a), h(b) {
        if (!(a <= b)) {
            std::fprintf(stderr, "invalid interval [%g,%g]\n", a, b);
            std::abort();
        }
    }
};

inline I operator+(I a, I b) { return {lo(a.l + b.l), hi(a.h + b.h)}; }
inline I operator-(I a, I b) { return {lo(a.l - b.h), hi(a.h - b.l)}; }
inline I operator-(I a) { return {lo(-a.h), hi(-a.l)}; }
inline I operator*(I a, I b) {
    double p00 = a.l * b.l, p01 = a.l * b.h;
    double p10 = a.h * b.l, p11 = a.h * b.h;
    return {lo(std::min({p00, p01, p10, p11})),
            hi(std::max({p00, p01, p10, p11}))};
}
inline I operator/(I a, I b) {
    if (!(b.l > 0)) {
        std::fprintf(stderr, "division by nonpositive interval [%g,%g]\n", b.l, b.h);
        std::abort();
    }
    return a * I(lo(1 / b.h), hi(1 / b.l));
}
inline I imin(I a, I b) { return {std::min(a.l, b.l), std::min(a.h, b.h)}; }
inline I imax(I a, I b) { return {std::max(a.l, b.l), std::max(a.h, b.h)}; }
inline I iabs(I a) {
    if (a.l >= 0) return a;
    if (a.h <= 0) return -a;
    return {0.0, hi(std::max(-a.l, a.h))};
}
inline I ilog(I a) {
    if (!(a.l > 0)) std::abort();
    return {lo(std::log(a.l)), hi(std::log(a.h))};
}
inline I iexp(I a) { return {lo(std::exp(a.l)), hi(std::exp(a.h))}; }
inline I isqrt(I a) {
    if (a.l < 0) std::abort();
    return {lo(std::sqrt(a.l)), hi(std::sqrt(a.h))};
}
inline I ipow_ratio(I a, int numerator, int denominator) {
    if (!(a.l > 0) || denominator <= 0) std::abort();
    return iexp(ilog(a) * I(numerator) / I(denominator));
}
inline double mid(I a) { return a.l + (a.h - a.l) / 2; }

// Forward-mode AD for at most three inner variables.  Outer intervals are
// constants.  Thus, for each fixed outer point, the mean-value theorem applies
// in the inner variables; taking the interval upper bound also covers every
// outer point in the box.
struct AD {
    I v;
    std::array<I, 3> d;
    AD() : v(0) { d.fill(I(0)); }
    explicit AD(I x) : v(x) { d.fill(I(0)); }
    static AD variable(I x, int index) {
        AD r(x);
        r.d[index] = I(1);
        return r;
    }
};
inline AD operator+(AD a, AD b) {
    AD r(a.v + b.v);
    for (int k = 0; k < 3; ++k) r.d[k] = a.d[k] + b.d[k];
    return r;
}
inline AD operator-(AD a, AD b) {
    AD r(a.v - b.v);
    for (int k = 0; k < 3; ++k) r.d[k] = a.d[k] - b.d[k];
    return r;
}
inline AD operator-(AD a) {
    AD r(-a.v);
    for (int k = 0; k < 3; ++k) r.d[k] = -a.d[k];
    return r;
}
inline AD operator*(AD a, AD b) {
    AD r(a.v * b.v);
    for (int k = 0; k < 3; ++k) r.d[k] = a.d[k] * b.v + a.v * b.d[k];
    return r;
}
inline AD operator/(AD a, AD b) {
    AD r(a.v / b.v);
    for (int k = 0; k < 3; ++k)
        r.d[k] = (a.d[k] * b.v - a.v * b.d[k]) / (b.v * b.v);
    return r;
}
inline AD operator+(AD a, I b) { return a + AD(b); }
inline AD operator+(I a, AD b) { return AD(a) + b; }
inline AD operator-(AD a, I b) { return a - AD(b); }
inline AD operator-(I a, AD b) { return AD(a) - b; }
inline AD operator*(AD a, I b) { return a * AD(b); }
inline AD operator*(I a, AD b) { return AD(a) * b; }
inline AD operator/(AD a, I b) { return a / AD(b); }
inline AD operator/(I a, AD b) { return AD(a) / b; }
inline AD ad_log(AD a) {
    AD r(ilog(a.v));
    for (int k = 0; k < 3; ++k) r.d[k] = a.d[k] / a.v;
    return r;
}
inline AD ad_log1m(AD a) {
    AD den = AD(I(1)) - a;
    AD r(ilog(den.v));
    for (int k = 0; k < 3; ++k) r.d[k] = -a.d[k] / den.v;
    return r;
}

// Second-order forward AD in two inner variables.  h={H00,H01,H11}.
struct AD2 {
    I v;
    std::array<I, 2> d;
    std::array<I, 3> h;
    AD2() : v(0) { d.fill(I(0)); h.fill(I(0)); }
    explicit AD2(I x) : v(x) { d.fill(I(0)); h.fill(I(0)); }
    static AD2 variable(I x, int index) {
        AD2 r(x); r.d[index] = I(1); return r;
    }
};
inline AD2 operator+(AD2 a, AD2 b) {
    AD2 r(a.v + b.v);
    for (int k = 0; k < 2; ++k) r.d[k] = a.d[k] + b.d[k];
    for (int k = 0; k < 3; ++k) r.h[k] = a.h[k] + b.h[k];
    return r;
}
inline AD2 operator-(AD2 a, AD2 b) {
    AD2 r(a.v - b.v);
    for (int k = 0; k < 2; ++k) r.d[k] = a.d[k] - b.d[k];
    for (int k = 0; k < 3; ++k) r.h[k] = a.h[k] - b.h[k];
    return r;
}
inline AD2 operator-(AD2 a) {
    AD2 r(-a.v);
    for (int k = 0; k < 2; ++k) r.d[k] = -a.d[k];
    for (int k = 0; k < 3; ++k) r.h[k] = -a.h[k];
    return r;
}
inline AD2 operator*(AD2 a, AD2 b) {
    AD2 r(a.v * b.v);
    for (int k = 0; k < 2; ++k) r.d[k] = a.d[k] * b.v + a.v * b.d[k];
    r.h[0] = a.h[0] * b.v + I(2) * a.d[0] * b.d[0] + a.v * b.h[0];
    r.h[1] = a.h[1] * b.v + a.d[0] * b.d[1] + a.d[1] * b.d[0] + a.v * b.h[1];
    r.h[2] = a.h[2] * b.v + I(2) * a.d[1] * b.d[1] + a.v * b.h[2];
    return r;
}
inline AD2 ad2_inv(AD2 a) {
    AD2 r(I(1) / a.v);
    I v2 = a.v * a.v, v3 = v2 * a.v;
    for (int k = 0; k < 2; ++k) r.d[k] = -a.d[k] / v2;
    r.h[0] = I(2) * a.d[0] * a.d[0] / v3 - a.h[0] / v2;
    r.h[1] = I(2) * a.d[0] * a.d[1] / v3 - a.h[1] / v2;
    r.h[2] = I(2) * a.d[1] * a.d[1] / v3 - a.h[2] / v2;
    return r;
}
inline AD2 operator/(AD2 a, AD2 b) { return a * ad2_inv(b); }
inline AD2 operator+(AD2 a, I b) { return a + AD2(b); }
inline AD2 operator+(I a, AD2 b) { return AD2(a) + b; }
inline AD2 operator-(AD2 a, I b) { return a - AD2(b); }
inline AD2 operator-(I a, AD2 b) { return AD2(a) - b; }
inline AD2 operator*(AD2 a, I b) { return a * AD2(b); }
inline AD2 operator*(I a, AD2 b) { return AD2(a) * b; }
inline AD2 operator/(AD2 a, I b) { return a / AD2(b); }
inline AD2 operator/(I a, AD2 b) { return AD2(a) / b; }
inline AD2 ad2_log(AD2 a) {
    AD2 r(ilog(a.v));
    I v2 = a.v * a.v;
    for (int k = 0; k < 2; ++k) r.d[k] = a.d[k] / a.v;
    r.h[0] = a.h[0] / a.v - a.d[0] * a.d[0] / v2;
    r.h[1] = a.h[1] / a.v - a.d[0] * a.d[1] / v2;
    r.h[2] = a.h[2] / a.v - a.d[1] * a.d[1] / v2;
    return r;
}
