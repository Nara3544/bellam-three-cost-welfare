#pragma once
#include "interval.hpp"
#include <vector>
#include <string>
#include <sstream>
#include <iomanip>

static constexpr int N = 6;
static constexpr double T_D = 448146.0 / 100000.0;
inline I T_I() { return I(448146) / I(100000); }
inline I Q_MIN_I() { return I(69) / I(200); }
inline I Q_CAP_I() { I t = T_I(); return t / (t + I(1)); }

struct Outer {
    I s, w, t, q, m;
    bool terminal = false; // impose the terminal lower bound on total W after an m split
};

struct Config {
    int np = 16;         // P cells
    int nx = 16;         // X cells, hence nx+1 upward rounding nodes
    int cap_refine = 1; // subdivision of each prescribed profit-cap interval
    int y_sub = 1;      // control subdivisions inside a target cap interval
    int a_sub = 1;      // hazard-control subdivisions inside each cell-pair hull
    int p_sub = 1;      // rigorous source-P subdivisions inside each state cell
    int target_sub = 1; // rigorous target-P subdivisions inside each state cell
    int pair_depth = 0; // recursive paired subdivision of overlapping P cells
    int x_power = 1;    // >1 clusters X nodes near the reachable top endpoint zero
    bool potentials = true;
    bool state_potentials = false; // optional per-(X,cap) continuation curves
    double potential_scale = 1.0; // arbitrary multiplier for k>=1 curves
    double a_floor = 0.0; // diagnostic only; nonzero excludes open-boundary paths
};

struct Params {
    I s, w, t, q, m, Y1, A, kappa, e, d;
    double reward_m = 0;
};

struct Affine {
    I slope, intercept;
};

struct Transition {
    int p2, x2, c2;
    double al, ah, yl, yh;
    double Pmid = 0, amid = 0, Ymid = 0;
    double pl = 0, ph = 0; // source-P subcell used by this transition bound
    double tl = 0, th = 0; // target-P subcell used by this transition bound
    int source_ix = -1, source_ic = -1;
};

inline double global_fmin() {
    // f(q)=1/q-1-N(1-q^(1/N)) is decreasing on (0,1), so its
    // minimum on the root q interval is at q=T/(T+1).
    static const double value = [] {
        I q = Q_CAP_I();
        I r = I(N) * (I(1) - ipow_ratio(q, 1, N));
        I f = I(1) / q - I(1) - r;
        return lo(f.l);
    }();
    return value;
}

inline Outer root_outer() {
    I ti = T_I();
    I qmin = Q_MIN_I(), qcap = Q_CAP_I();
    double fm = global_fmin();
    I smin = I(fm) / ti;
    I thi = ti / I(fm);
    Outer o;
    o.s = I(smin.l, 1.0);
    o.w = I(0.0, 1.0);
    o.t = I(1.0, thi.h);
    o.q = I(qmin.l, qcap.h);
    o.m = I(fm, ti.h); // finite cap comes from m<T(s-w)<T; DP initially ignores terminal S
    o.terminal = false;
    return o;
}

class DP {
public:
    Outer o;
    Config cfg;
    Params par;
    bool safe = false;
    std::vector<double> p, x, cap;
    int NX = 0, NC = 0;
    double xmin = 0;
    std::vector<std::vector<double>> L; // L[k] has np+1 nodes; L[N]=0
    std::vector<std::vector<std::vector<double>>> Ls; // optional state-indexed curves
    std::vector<std::vector<double>> fv; // floating original value functions
    std::vector<std::vector<Transition>> choice; // floating backward choices
    std::vector<std::vector<unsigned char>> reach, coreach;
    long long reach_nodes = 0;
    std::vector<int> reference_states; // root path states after each stage
    std::vector<double> reference_continuation; // floating remaining values L_k
    std::vector<double> debug_left, debug_right, debug_hess;
    long long float_nodes = 0, rigorous_nodes = 0, states = 0;
    long long forward_float_nodes = 0, forward_rigorous_nodes = 0, forward_states = 0;
    double floating_root = -INFINITY;
    mutable bool majorant_mode = false;
    mutable double fixed_source_p = NAN;

    DP(const Outer& outer, const Config& config) : o(outer), cfg(config) {
        // Admissibility includes t>=1.  Outward endpoint expansion may put a
        // nominal t=1 endpoint one ulp below 1; clamp only that invalid part.
        o.t.l = std::max(1.0, o.t.l);
        prepare();
        safe = necessary() && dp_safe();
        if (!safe) return;
        build_grids();
        build_floating();
        build_potentials();
    }

    int index(int ip, int ix, int ic) const { return (ip * NX + ix) * NC + ic; }
    int root_index() const { return index((int)p.size() - 2, NX - 1, NC - 1); }
    int state_count() const { return (int)p.size() > 1 ? (int)(p.size() - 1) * NX * NC : 0; }

    I amgm_lower(const Outer& b) const {
        I C = I(1) / b.q;
        I rmax = (I(1) - b.s) * I(N) * (I(1) - ipow_ratio(b.q, 1, N));
        return C - I(1) + b.w - rmax;
    }

    double reward_lower(const Outer& b) const {
        I am = amgm_lower(b);
        double v = std::max({b.m.l, am.l, global_fmin()});
        return lo(v);
    }

    bool necessary() const {
        if (!(o.s.l > 0 && o.s.l < 1 && o.s.h > 0)) return false;
        if (!(o.q.l > 0 && o.q.l < 1 && o.q.h > 0)) return false;
        if (!(o.w.h > 0 && o.w.l < o.s.h)) return false;
        if (!(o.t.h >= 1 && o.m.h > 0)) return false;
        I qmin = Q_MIN_I(), qcap = Q_CAP_I();
        I qQ = o.q * (I(1) - o.w / o.s);
        if (qQ.h <= qmin.l) return false;
        if (o.q.l > qcap.h) return false;
        I mupper = T_I() * (o.s - o.w);
        if (o.m.l >= mupper.h) return false;
        I C = I(1) / o.q;
        I rmax = (I(1) - o.s) * I(N) * (I(1) - ipow_ratio(o.q, 1, N));
        if (C.l > ((T_I() + I(1)) * rmax).h) return false;
        double mr = reward_lower(o);
        if (!(mr > 0)) return false;
        I tratio = T_I() * (o.s - o.w) / I(mr);
        if (o.t.l > tratio.h) return false;
        I am = amgm_lower(o);
        if (o.m.h < am.l) return false;
        return true;
    }

    bool dp_safe() const {
        if (!(o.s.l > 0 && o.q.l > 0 && o.t.l >= 1)) return false;
        I Y1 = I(1) - o.s;
        if (!(Y1.h > 0)) return false;
        I den = I(1) - o.w - Y1;
        I A = I(1) - o.w / o.s;
        return den.l > 0 && A.l > 0 && reward_lower(o) > 0;
    }

    void prepare() {
        par.s = o.s; par.w = o.w; par.t = o.t; par.q = o.q;
        par.reward_m = reward_lower(o);
        par.m = I(par.reward_m);
        par.Y1 = I(1) - o.s;
        par.A = I(1) - o.w / o.s;
        par.kappa = I(2) * (I(1) - I(1) / isqrt(o.t));
        I ti = T_I();
        par.e = ti * ti * o.w * par.kappa * par.A / (par.m * o.t);
        par.d = par.m + ti * o.w * par.kappa - par.e * o.w;
    }

    void build_grids() {
        const int np = cfg.np, nx = cfg.nx;
        if (np < 1 || nx < 1 || cfg.cap_refine < 1 || cfg.y_sub < 1 ||
            cfg.a_sub < 1 || cfg.p_sub < 1 || cfg.target_sub < 1 || cfg.x_power < 1 ||
            cfg.pair_depth < 0) std::abort();
        p.assign(np + 1, 0);
        p[0] = o.q.l;
        p[np] = 1.0;
        // The coordinate is used only to choose a partition.  Shared double
        // endpoints make an exact closed tiling even after rounding.
        long double wr = o.w.h, yr = par.Y1.h, qr = o.q.l;
        long double den1 = 1 - wr - yr;
        long double denq = 1 - wr - qr * yr;
        if (!(den1 > 0 && denq > 0 && yr > 0)) std::abort();
        long double g1 = std::log(den1), gq = std::log(denq);
        for (int j = 1; j < np; ++j) {
            long double g = gq + (g1 - gq) * (long double)j / np;
            long double pv = (1 - wr - std::exp(g)) / yr;
            double v = std::nextafter((double)pv, -INFINITY);
            v = std::max(p[j - 1], std::min(std::nextafter(1.0, -INFINITY), v));
            p[j] = v;
        }
        I xl = par.Y1 * ilog(o.q);
        xmin = lo(xl.l);
        if (!(xmin < 0)) std::abort();
        x.assign(nx + 1, 0);
        for (int j = 0; j <= nx; ++j) {
            double u = 1.0 - (double)j / nx;
            x[j] = xmin * std::pow(u, cfg.x_power);
        }
        x[0] = xmin; x[nx] = 0;
        NX = nx + 1;

        const double base[] = {0, .5, .7, .85, .92, .96, .98, .99, 1};
        std::vector<double> ratios;
        for (int k = 0; k < 8; ++k) {
            for (int r = 0; r < cfg.cap_refine; ++r) {
                double v = base[k] + (base[k + 1] - base[k]) * r / cfg.cap_refine;
                ratios.push_back(v);
            }
        }
        ratios.push_back(1);
        cap.clear();
        for (double r : ratios) {
            double v = r == 0 ? 0 : (r == 1 ? par.Y1.h : hi(par.Y1.h * r));
            if (!cap.empty() && v < cap.back()) v = cap.back();
            cap.push_back(v);
        }
        cap.back() = par.Y1.h;
        NC = cap.size();
        L.assign(N + 1, std::vector<double>(np + 1, 0));
    }

    int ceil_x(double v) const {
        if (std::isnan(v)) std::abort();
        // Actual ordered paths have X>=xmin and X<=0.  If the rigorous
        // upper hull is below xmin it contains no actual transition; if it is
        // above zero, the top node zero is still an upward round for actual paths.
        if (v < xmin) return -1;
        if (v > 0) return NX - 1;
        auto it = std::lower_bound(x.begin(), x.end(), v);
        int k = (int)(it - x.begin());
        return std::min(k, NX - 1);
    }

    int ceil_cap(double v) const {
        auto it = std::lower_bound(cap.begin(), cap.end(), v);
        int k = (it - cap.begin());
        return std::min(std::max(k, 0), NC - 1);
    }

    bool terminal_p(int ip) const {
        return p[ip + 1] >= o.q.l && p[ip] <= o.q.h;
    }

    double terminal_x_lower() const {
        I required = I(1) / o.q - I(1) + o.w - o.m;
        I threshold = required + par.Y1 * ilog(o.q);
        return lo(threshold.l);
    }

    bool terminal_ok(int ip, int ix) const {
        if (!terminal_p(ip)) return false;
        if (!o.terminal) return true;
        // Excluding only when the upward X node is below a lower bound on
        // the required terminal X cannot exclude a satisfying actual path.
        return x[ix] >= terminal_x_lower();
    }

    Affine potential(int k, int cell) const {
        if (!cfg.potentials || k == N || p[cell + 1] == p[cell]) return {I(0), I(0)};
        I slope = (I(L[k][cell + 1]) - I(L[k][cell])) /
                  (I(p[cell + 1]) - I(p[cell]));
        I intercept = I(L[k][cell]) - slope * I(p[cell]);
        return {slope, intercept};
    }

    double potential_double(int k, int cell, double P) const {
        if (!cfg.potentials || k == N || p[cell + 1] == p[cell]) return 0;
        return L[k][cell] + (L[k][cell + 1] - L[k][cell]) *
               (P - p[cell]) / (p[cell + 1] - p[cell]);
    }

    Affine potential_state(int k, int cell, int ix, int ic) const {
        if (cfg.state_potentials && cfg.potentials && k < N && ix >= 0 && ic >= 0 &&
            k < (int)Ls.size() && ix * NC + ic < (int)Ls[k].size() &&
            p[cell + 1] > p[cell]) {
            const auto& v = Ls[k][ix * NC + ic];
            I slope = (I(v[cell + 1]) - I(v[cell])) /
                      (I(p[cell + 1]) - I(p[cell]));
            return {slope, I(v[cell]) - slope * I(p[cell])};
        }
        return potential(k, cell);
    }

    double potential_double_state(int k, int cell, double P, int ix, int ic) const {
        if (cfg.state_potentials && cfg.potentials && k < N && ix >= 0 && ic >= 0 &&
            k < (int)Ls.size() && ix * NC + ic < (int)Ls[k].size() &&
            p[cell + 1] > p[cell]) {
            const auto& v = Ls[k][ix * NC + ic];
            return v[cell] + (v[cell + 1] - v[cell]) *
                   (P - p[cell]) / (p[cell + 1] - p[cell]);
        }
        return potential_double(k, cell, P);
    }

    AD delta_eval(int stage, I av, I yv, bool variables) const {
        AD a = variables ? AD::variable(av, 0) : AD(av);
        AD lg = ad_log1m(a);
        if (stage == 1) return AD(par.Y1) * (a + lg);
        AD Y = variables ? AD::variable(yv, 1) : AD(yv);
        return a * Y + AD(par.Y1) * lg;
    }

    I delta_bound(int stage, double al, double ah, double yl, double yh) const {
        double a0 = al + (ah - al) / 2, y0 = yl + (yh - yl) / 2;
        AD base = delta_eval(stage, I(a0), I(y0), false);
        AD full = delta_eval(stage, I(al, ah), I(yl, yh), true);
        I result = base.v;
        result = result + full.d[0] * (I(al, ah) - I(a0));
        if (stage != 1) result = result + full.d[1] * (I(yl, yh) - I(y0));
        return result;
    }

    template<class F>
    void for_transitions(int stage, int ip, int ix, int ic, bool rigorous, F&& fn) const {
        int np = cfg.np;
        int source_subs = std::isfinite(fixed_source_p) ? 1 : (rigorous ? cfg.p_sub : 1);
        int target_subs = rigorous ? cfg.target_sub : 1;
        for (int ps = 0; ps < source_subs; ++ps) {
            double sl = std::isfinite(fixed_source_p) ? fixed_source_p :
                        p[ip] + (p[ip + 1] - p[ip]) * ps / source_subs;
            double sh = std::isfinite(fixed_source_p) ? fixed_source_p :
                        p[ip] + (p[ip + 1] - p[ip]) * (ps + 1) / source_subs;
        for (int p2 = 0; p2 < np; ++p2) {
          for (int qs = 0; qs < target_subs; ++qs) {
            double tl = p[p2] + (p[p2 + 1] - p[p2]) * qs / target_subs;
            double th = p[p2] + (p[p2 + 1] - p[p2]) * (qs + 1) / target_subs;
            if (th <= tl || sh < sl) continue;
            if (tl > sh) continue; // no P'<=P in these cells
            I rmax = imin(I(1), I(th) / I(sl));
            I amin = I(1) - rmax;
            I amax = I(1) - I(tl) / I(sh);
            double al = std::max(cfg.a_floor, amin.l), ah = amax.h;
            if (!(ah >= al) || !(ah > 0)) continue;
            int cbegin, cend;
            if (stage == 1) {
                cbegin = ceil_cap(par.Y1.l);
                cend = NC - 1;
            } else {
                cbegin = 1;
                cend = ic;
            }
            for (int c2 = cbegin; c2 <= cend; ++c2) {
                if (c2 <= 0 || c2 >= NC) continue;
                double low = cap[c2 - 1], high = cap[c2];
                if (stage == 1) low = high = mid(par.Y1);
                int subs = stage == 1 ? 1 : cfg.y_sub;
                for (int as = 0; as < cfg.a_sub; ++as) {
                    double aal = al + (ah - al) * as / cfg.a_sub;
                    double aah = al + (ah - al) * (as + 1) / cfg.a_sub;
                    for (int ys = 0; ys < subs; ++ys) {
                        double yl = low + (high - low) * ys / subs;
                        double yh = low + (high - low) * (ys + 1) / subs;
                        int x2;
                        double Pm = sl + (sh - sl) / 2;
                        double am = aal + (aah - aal) / 2;
                        double ym = stage == 1 ? mid(par.Y1) : yl + (yh - yl) / 2;
                        if (rigorous) {
                            I db = delta_bound(stage, aal, aah, yl, yh);
                            I xu = I(x[ix]) + db;
                            x2 = ceil_x(xu.h);
                        } else {
                            // Use a consistent floating triple P,P'=P(1-a),a
                            // in the target cell.  The rigorous branch below
                            // deliberately retains the full rectangular hull.
                            double reach_l = Pm * (1 - aah), reach_h = Pm * (1 - aal);
                            double il = std::max(tl, reach_l);
                            double ih = std::min(th, reach_h);
                            if (il > ih) continue;
                            double P2 = il + (ih - il) / 2;
                            am = 1 - P2 / Pm;
                            am = std::max(aal, std::min(aah, am));
                            double y1 = mid(par.Y1);
                            double delta = stage == 1 ? y1 * (am + std::log1p(-am))
                                                      : am * ym + y1 * std::log1p(-am);
                            x2 = ceil_x(x[ix] + delta);
                        }
                        if (x2 < 0) continue;
                        Transition tr{p2, x2, c2, aal, aah, yl, yh};
                        tr.Pmid = Pm; tr.amid = am; tr.Ymid = ym;
                        tr.pl = sl; tr.ph = sh; tr.tl = tl; tr.th = th;
                        tr.source_ix = ix; tr.source_ic = ic;
                        fn(tr);
                    }
                }
            }
        }
        }
        }
    }

    AD stage_eval(int stage, AD P, AD a, AD Y, double X, int ip, const Transition& tr) const {
        AD one(I(1));
        AD Pnext = P * (one - a);
        AD S = AD(I(X)) - AD(par.Y1) * ad_log(P);
        AD B = AD(T_I()) * (S - Y * (one - P)) - AD(par.d);
        AD H = one - AD(par.w) - P * Y;
        if (!(H.v.l > 0)) {
            std::fprintf(stderr, "nonpositive stage denominator\n");
            std::abort();
        }
        AD r = AD(par.q) * a * Y * (AD(T_I() + par.e) + B / H);
        Affine ps = majorant_mode ? Affine{I(0), I(0)} :
                    potential_state(stage - 1, ip, tr.source_ix, tr.source_ic);
        Affine pt = potential_state(stage, tr.p2, tr.x2, tr.c2);
        return r + (AD(pt.slope) * Pnext + AD(pt.intercept)) -
               (AD(ps.slope) * P + AD(ps.intercept));
    }

    AD2 stage_eval2(int stage, AD2 P, AD2 a, AD2 Y, double X, int ip, const Transition& tr) const {
        AD2 one(I(1));
        AD2 Pnext = P * (one - a);
        AD2 S = AD2(I(X)) - AD2(par.Y1) * ad2_log(P);
        AD2 B = AD2(T_I()) * (S - Y * (one - P)) - AD2(par.d);
        AD2 H = one - AD2(par.w) - P * Y;
        if (!(H.v.l > 0)) std::abort();
        AD2 r = AD2(par.q) * a * Y * (AD2(T_I() + par.e) + B / H);
        Affine ps = majorant_mode ? Affine{I(0), I(0)} :
                    potential_state(stage - 1, ip, tr.source_ix, tr.source_ic);
        Affine pt = potential_state(stage, tr.p2, tr.x2, tr.c2);
        return r + (AD2(pt.slope) * Pnext + AD2(pt.intercept)) -
               (AD2(ps.slope) * P + AD2(ps.intercept));
    }

    I stage_bound_fixed_a(int stage, int ip, const Transition& tr, double X,
                          double aval) const {
        double pl = tr.pl > 0 ? tr.pl : p[ip];
        double ph = tr.ph > 0 ? tr.ph : p[ip + 1];
        double yl = tr.yl, yh = tr.yh;
        // First probe derivative signs on the whole rectangle.  A definite
        // sign proves a monotone coordinate and moves its maximum to an endpoint.
        AD Pprobe = AD::variable(I(pl, ph), 0), aprobe = AD(I(aval));
        AD Yprobe = stage == 1 ? AD(par.Y1) : AD::variable(I(yl, yh), 1);
        AD probe = stage_eval(stage, Pprobe, aprobe, Yprobe, X, ip, tr);
        double epl = pl, eph = ph, eyl = yl, eyh = yh;
        if (probe.d[0].l >= 0) epl = eph = ph;
        else if (probe.d[0].h <= 0) epl = eph = pl;
        if (stage != 1) {
            if (probe.d[1].l >= 0) eyl = eyh = yh;
            else if (probe.d[1].h <= 0) eyl = eyh = yl;
        }
        double p0 = epl + (eph - epl) / 2;
        double y0 = eyl + (eyh - eyl) / 2;
        // a is constant here.  For fixed P,Y the complete modified reward,
        // including both affine potentials, is affine in a.
        AD Pb = AD::variable(I(p0), 0), ab = AD(I(aval));
        AD Yb = stage == 1 ? AD(par.Y1) : AD::variable(I(y0), 1);
        AD base = stage_eval(stage, Pb, ab, Yb, X, ip, tr);
        AD Pf = AD::variable(I(epl, eph), 0), af = AD(I(aval));
        AD Yf = stage == 1 ? AD(par.Y1) : AD::variable(I(eyl, eyh), 1);
        AD full = stage_eval(stage, Pf, af, Yf, X, ip, tr);
        I result = base.v;
        I dp = I(epl, eph) - I(p0);
        result = result + full.d[0] * dp;
        if (stage != 1) result = result + full.d[1] * (I(eyl, eyh) - I(y0));

        // Second-order Taylor bound on the same (possibly endpoint-reduced)
        // rectangle.  The Hessian is enclosed over the whole rectangle and
        // the quadratic remainder is rounded outward.
        AD2 P2b = AD2::variable(I(p0), 0), a2b = AD2(I(aval));
        AD2 Y2b = stage == 1 ? AD2(par.Y1) : AD2::variable(I(y0), 1);
        AD2 base2 = stage_eval2(stage, P2b, a2b, Y2b, X, ip, tr);
        AD2 P2f = AD2::variable(I(epl, eph), 0), a2f = AD2(I(aval));
        AD2 Y2f = stage == 1 ? AD2(par.Y1) : AD2::variable(I(eyl, eyh), 1);
        AD2 full2 = stage_eval2(stage, P2f, a2f, Y2f, X, ip, tr);
        I second = base2.v + base2.d[0] * dp;
        I remainder = full2.h[0] * dp * dp;
        if (stage != 1) {
            I dy = I(eyl, eyh) - I(y0);
            second = second + base2.d[1] * dy;
            remainder = remainder + I(2) * full2.h[1] * dp * dy + full2.h[2] * dy * dy;
        }
        second = second + I(.5) * remainder;
        return imin(result, second);
    }

    AD stage_eval_direct(int stage, AD P, AD R, AD Y, double X, int ip,
                         const Transition& tr) const {
        AD one(I(1));
        AD a = one - R / P;
        AD S = AD(I(X)) - AD(par.Y1) * ad_log(P);
        AD B = AD(T_I()) * (S - Y * (one - P)) - AD(par.d);
        AD H = one - AD(par.w) - P * Y;
        if (!(H.v.l > 0)) std::abort();
        AD r = AD(par.q) * a * Y * (AD(T_I() + par.e) + B / H);
        Affine ps = majorant_mode ? Affine{I(0), I(0)} :
                    potential_state(stage - 1, ip, tr.source_ix, tr.source_ic);
        Affine pt = potential_state(stage, tr.p2, tr.x2, tr.c2);
        return r + (AD(pt.slope) * R + AD(pt.intercept)) -
               (AD(ps.slope) * P + AD(ps.intercept));
    }

    AD2 stage_eval_direct2(int stage, AD2 P, AD2 R, AD2 Y, double X, int ip,
                           const Transition& tr) const {
        AD2 one(I(1));
        AD2 a = one - R / P;
        AD2 S = AD2(I(X)) - AD2(par.Y1) * ad2_log(P);
        AD2 B = AD2(T_I()) * (S - Y * (one - P)) - AD2(par.d);
        AD2 H = one - AD2(par.w) - P * Y;
        if (!(H.v.l > 0)) std::abort();
        AD2 r = AD2(par.q) * a * Y * (AD2(T_I() + par.e) + B / H);
        Affine ps = majorant_mode ? Affine{I(0), I(0)} :
                    potential_state(stage - 1, ip, tr.source_ix, tr.source_ic);
        Affine pt = potential_state(stage, tr.p2, tr.x2, tr.c2);
        return r + (AD2(pt.slope) * R + AD2(pt.intercept)) -
               (AD2(ps.slope) * P + AD2(ps.intercept));
    }

    I stage_bound_direct_fixed_r(int stage, int ip, const Transition& tr,
                                 double X, double rval) const {
        double pl = tr.pl, ph = tr.ph, yl = tr.yl, yh = tr.yh;
        double p0 = pl + (ph - pl) / 2, y0 = yl + (yh - yl) / 2;
        AD Pb = AD::variable(I(p0), 0), Rb = AD(I(rval));
        AD Yb = stage == 1 ? AD(par.Y1) : AD::variable(I(y0), 1);
        AD base = stage_eval_direct(stage, Pb, Rb, Yb, X, ip, tr);
        AD Pf = AD::variable(I(pl, ph), 0), Rf = AD(I(rval));
        AD Yf = stage == 1 ? AD(par.Y1) : AD::variable(I(yl, yh), 1);
        AD full = stage_eval_direct(stage, Pf, Rf, Yf, X, ip, tr);
        I result = base.v + full.d[0] * (I(pl, ph) - I(p0));
        if (stage != 1) result = result + full.d[1] * (I(yl, yh) - I(y0));
        return result;
    }

    I stage_bound_direct(int stage, int ip, const Transition& tr, double X) const {
        // For fixed P,Y, a=1-R/P and the target potential are affine in R.
        I left = stage_bound_direct_fixed_r(stage, ip, tr, X, tr.tl);
        I right = stage_bound_direct_fixed_r(stage, ip, tr, X, tr.th);
        return imax(left, right);
    }

    I stage_bound_leaf(int stage, int ip, const Transition& tr, double X) const {
        if (tr.th > 0 && tr.th <= tr.pl) return stage_bound_direct(stage, ip, tr, X);
        I left = stage_bound_fixed_a(stage, ip, tr, X, tr.al);
        I right = stage_bound_fixed_a(stage, ip, tr, X, tr.ah);
        return imax(left, right);
    }

    bool paired_subtransition(const Transition& tr, double sl, double sh,
                              double tl, double th, Transition& sub) const {
        if (!(th > tl && sh > sl) || tl > sh) return false;
        I rmax = imin(I(1), I(th) / I(sl));
        I amin = I(1) - rmax;
        I amax = I(1) - I(tl) / I(sh);
        double al = std::max(0.0, amin.l), ah = amax.h;
        if (!(ah >= al) || !(ah > 0)) return false;
        sub = tr;
        sub.pl = sl; sub.ph = sh; sub.tl = tl; sub.th = th;
        sub.al = al; sub.ah = ah;
        sub.Pmid = sl + (sh - sl) / 2;
        sub.amid = al + (ah - al) / 2;
        return true;
    }

    I stage_bound_recursive(int stage, int ip, const Transition& tr, double X,
                            int depth) const {
        if (tr.th > 0 && tr.th <= tr.pl) return stage_bound_direct(stage, ip, tr, X);
        if (depth >= cfg.pair_depth) return stage_bound_leaf(stage, ip, tr, X);
        double sm = tr.pl + (tr.ph - tr.pl) / 2;
        double tm = tr.tl + (tr.th - tr.tl) / 2;
        I best(-INFINITY);
        for (int ps = 0; ps < 2; ++ps) {
            double sl = ps == 0 ? tr.pl : sm, sh = ps == 0 ? sm : tr.ph;
            for (int qs = 0; qs < 2; ++qs) {
                double tl = qs == 0 ? tr.tl : tm, th = qs == 0 ? tm : tr.th;
                Transition sub;
                if (!paired_subtransition(tr, sl, sh, tl, th, sub)) continue;
                best = imax(best, stage_bound_recursive(stage, ip, sub, X, depth + 1));
            }
        }
        return best;
    }

    I stage_bound(int stage, int ip, const Transition& tr, double X) const {
        if (cfg.pair_depth <= 0) return stage_bound_leaf(stage, ip, tr, X);
        return stage_bound_recursive(stage, ip, tr, X, 0);
    }

    double stage_hessian(int stage, int ip, const Transition& tr, double X) const {
        double worst = 0;
        auto update = [&](const AD2& f) { worst = std::max(worst, iabs(f.h[0]).h); };
        if (tr.th > 0 && tr.th <= tr.pl) {
            for (int k = 0; k < 2; ++k) {
                double rv = k == 0 ? tr.tl : tr.th;
                AD2 P = AD2::variable(I(tr.pl, tr.ph), 0), R = AD2(I(rv));
                AD2 Y = stage == 1 ? AD2(par.Y1) : AD2::variable(I(tr.yl, tr.yh), 1);
                update(stage_eval_direct2(stage, P, R, Y, X, ip, tr));
            }
        } else {
            for (int k = 0; k < 2; ++k) {
                double av = k == 0 ? tr.al : tr.ah;
                AD2 P = AD2::variable(I(tr.pl, tr.ph), 0), a = AD2(I(av));
                AD2 Y = stage == 1 ? AD2(par.Y1) : AD2::variable(I(tr.yl, tr.yh), 1);
                update(stage_eval2(stage, P, a, Y, X, ip, tr));
            }
        }
        return hi(worst);
    }

    struct DoubleParams {
        double s, w, t, q, m, Y1, A, kappa, e, d;
    };
    DoubleParams double_params() const {
        DoubleParams r;
        r.s = mid(o.s); r.w = mid(o.w); r.t = mid(o.t); r.q = mid(o.q);
        r.m = par.reward_m; r.Y1 = 1 - r.s; r.A = 1 - r.w / r.s;
        r.kappa = 2 * (1 - 1 / std::sqrt(r.t));
        r.e = T_D * T_D * r.w * r.kappa * r.A / (r.m * r.t);
        r.d = r.m + T_D * r.w * r.kappa - r.e * r.w;
        return r;
    }

    double stage_double(int stage, int ip, const Transition& tr, double X,
                        const DoubleParams& d, bool modified) const {
        double P = tr.Pmid > 0 ? tr.Pmid : p[ip] + (p[ip + 1] - p[ip]) / 2;
        double a = tr.amid > 0 ? tr.amid : tr.al + (tr.ah - tr.al) / 2;
        double Y = stage == 1 ? d.Y1 : (tr.Ymid > 0 ? tr.Ymid : tr.yl + (tr.yh - tr.yl) / 2);
        double Pnext = P * (1 - a);
        double S = X - d.Y1 * std::log(P);
        double B = T_D * (S - Y * (1 - P)) - d.d;
        double H = 1 - d.w - P * Y;
        double r = d.q * a * Y * (T_D + d.e + B / H);
        if (!modified) return r;
        return r + potential_double_state(stage, tr.p2, Pnext, tr.x2, tr.c2) -
               potential_double_state(stage - 1, ip, P, tr.source_ix, tr.source_ic);
    }

    void build_floating() {
        int np = cfg.np, total = state_count();
        fv.assign(N + 2, std::vector<double>(total, -INFINITY));
        choice.assign(N + 2, std::vector<Transition>(total));
        for (auto& layer : choice) for (auto& tr : layer) tr.p2 = -1;
        for (int ip = 0; ip < np; ++ip)
            for (int ix = 0; ix < NX; ++ix)
                for (int ic = 0; ic < NC; ++ic)
                    if (terminal_ok(ip, ix)) fv[N + 1][index(ip, ix, ic)] = 0;
        DoubleParams dp = double_params();
        for (int stage = N; stage >= 1; --stage) {
            for (int ip = 0; ip < np; ++ip) {
                if (p[ip + 1] <= p[ip]) continue;
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        if (stage == 1 && index(ip, ix, ic) != root_index()) continue;
                        ++states;
                        double best = -INFINITY;
                        for_transitions(stage, ip, ix, ic, false, [&](const Transition& tr) {
                            ++float_nodes;
                            double next = fv[stage + 1][index(tr.p2, tr.x2, tr.c2)];
                            if (!std::isfinite(next)) return;
                            double value = stage_double(stage, ip, tr, x[ix], dp, false) + next;
                            if (value > best) {
                                best = value;
                                choice[stage][index(ip, ix, ic)] = tr;
                            }
                        });
                        fv[stage][index(ip, ix, ic)] = best;
                    }
                }
            }
        }
        floating_root = fv[1][root_index()];
    }

    void build_potentials() {
        int np = cfg.np;
        if (!cfg.potentials) return;
        reference_states.assign(N + 1, -1);
        reference_continuation.assign(N + 1, 0);
        std::vector<double> rewards(N + 1, 0);
        bool have_path = std::isfinite(floating_root);
        int state = root_index();
        reference_states[0] = state;
        DoubleParams dp = double_params();
        for (int stage = 1; stage <= N && have_path; ++stage) {
            const Transition& tr = choice[stage][state];
            if (tr.p2 < 0) { have_path = false; break; }
            int ip = state / (NX * NC);
            int rem = state % (NX * NC);
            int ix = rem / NC;
            rewards[stage] = stage_double(stage, ip, tr, x[ix], dp, false);
            state = index(tr.p2, tr.x2, tr.c2);
            reference_states[stage] = state;
        }
        if (have_path) {
            for (int k = N - 1; k >= 0; --k)
                reference_continuation[k] = reference_continuation[k + 1] + rewards[k + 1];
        }
        double root = have_path ? reference_continuation[0] :
                      (std::isfinite(floating_root) ? floating_root : 0);
        // Only the root cell of L0 is used.  A constant extension is valid and
        // avoids inventing values at unreachable stage-one states.
        std::fill(L[0].begin(), L[0].end(), root);
        for (int k = 1; k < N; ++k) {
            double scale = 1;
            if (have_path && reference_states[k] >= 0) {
                double vref = fv[k + 1][reference_states[k]];
                if (std::isfinite(vref) && std::fabs(vref) > 1e-14)
                    scale = reference_continuation[k] / vref;
            }
            if (!std::isfinite(scale)) scale = 1;
            scale = std::max(-100.0, std::min(100.0, scale));
            for (int j = 0; j <= np; ++j) {
                int cell = std::min(j, np - 1);
                double v = fv[k + 1][index(cell, NX - 1, NC - 1)];
                if (j > 0 && j < np) {
                    double left = fv[k + 1][index(j - 1, NX - 1, NC - 1)];
                    if (std::isfinite(left) && std::isfinite(v)) v = (left + v) / 2;
                }
                L[k][j] = std::isfinite(v) ? v * scale : 0;
            }
        }
        std::fill(L[N].begin(), L[N].end(), 0);
        if (cfg.state_potentials) {
            Ls.assign(N + 1, std::vector<std::vector<double>>(
                NX * NC, std::vector<double>(np + 1, 0)));
            for (int k = 0; k < N; ++k) {
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        auto& out = Ls[k][ix * NC + ic];
                        for (int j = 0; j <= np; ++j) {
                            double v = root;
                            if (k > 0) {
                                int cell = std::min(j, np - 1);
                                v = fv[k + 1][index(cell, ix, ic)];
                                if (j > 0 && j < np) {
                                    double left = fv[k + 1][index(j - 1, ix, ic)];
                                    if (std::isfinite(left) && std::isfinite(v)) v = (left + v) / 2;
                                    else if (std::isfinite(left)) v = left;
                                }
                                if (!std::isfinite(v)) v = L[k][j];
                            }
                            out[j] = std::isfinite(v) ? v : 0;
                        }
                    }
                }
            }
        }
        if (cfg.potential_scale != 1.0) {
            for (int k = 1; k < N; ++k) {
                for (double& v : L[k]) v *= cfg.potential_scale;
                if (cfg.state_potentials)
                    for (auto& curve : Ls[k]) for (double& v : curve) v *= cfg.potential_scale;
            }
        }
    }

    double rigorous_bound() {
        if (!safe) return INFINITY;
        int np = cfg.np, total = state_count();
        std::vector<std::vector<double>> rv(N + 2, std::vector<double>(total, -INFINITY));
        for (int ip = 0; ip < np; ++ip)
            for (int ix = 0; ix < NX; ++ix)
                for (int ic = 0; ic < NC; ++ic)
                    if (terminal_ok(ip, ix)) rv[N + 1][index(ip, ix, ic)] = 0;
        for (int stage = N; stage >= 1; --stage) {
            for (int ip = 0; ip < np; ++ip) {
                if (p[ip + 1] <= p[ip]) continue;
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        if (stage == 1 && index(ip, ix, ic) != root_index()) continue;
                        double best = -INFINITY;
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            double next = rv[stage + 1][index(tr.p2, tr.x2, tr.c2)];
                            if (!std::isfinite(next)) return;
                            I rb = stage_bound(stage, ip, tr, x[ix]);
                            ++rigorous_nodes;
                            double candidate = hi(rb.h + next);
                            best = std::max(best, candidate);
                        });
                        rv[stage][index(ip, ix, ic)] = best;
                    }
                }
            }
        }
        double residual = rv[1][root_index()];
        if (!std::isfinite(residual)) {
            std::fprintf(stderr, "empty rigorous root DP\n");
            std::abort();
        }
        return hi(L[0][cfg.np] + residual);
    }

    double forward_floating() {
        if (!safe) return INFINITY;
        int total = state_count();
        std::vector<double> cur(total, -INFINITY), next(total, -INFINITY);
        cur[root_index()] = 0;
        DoubleParams dp = double_params();
        for (int stage = 1; stage <= N; ++stage) {
            std::fill(next.begin(), next.end(), -INFINITY);
            for (int ip = 0; ip < cfg.np; ++ip) {
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        int source = index(ip, ix, ic);
                        if (!std::isfinite(cur[source])) continue;
                        ++forward_states;
                        for_transitions(stage, ip, ix, ic, false, [&](const Transition& tr) {
                            ++forward_float_nodes;
                            int target = index(tr.p2, tr.x2, tr.c2);
                            double value = cur[source] +
                                stage_double(stage, ip, tr, x[ix], dp, true);
                            next[target] = std::max(next[target], value);
                        });
                    }
                }
            }
            cur.swap(next);
        }
        double best = -INFINITY;
        for (int ip = 0; ip < cfg.np; ++ip)
            for (int ix = 0; ix < NX; ++ix)
                for (int ic = 0; ic < NC; ++ic) {
                    int at = index(ip, ix, ic);
                    if (terminal_ok(ip, ix) && std::isfinite(cur[at]))
                        best = std::max(best, cur[at]);
                }
        return best + L[0][cfg.np];
    }

    double forward_rigorous_bound() {
        if (!safe) return INFINITY;
        int total = state_count();
        std::vector<double> cur(total, -INFINITY), next(total, -INFINITY);
        cur[root_index()] = 0;
        for (int stage = 1; stage <= N; ++stage) {
            std::fill(next.begin(), next.end(), -INFINITY);
            for (int ip = 0; ip < cfg.np; ++ip) {
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        int source = index(ip, ix, ic);
                        if (!std::isfinite(cur[source])) continue;
                        ++forward_states;
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            int target = index(tr.p2, tr.x2, tr.c2);
                            I rb = stage_bound(stage, ip, tr, x[ix]);
                            ++forward_rigorous_nodes;
                            double value = hi(cur[source] + rb.h);
                            next[target] = std::max(next[target], value);
                        });
                    }
                }
            }
            cur.swap(next);
        }
        double best = -INFINITY;
        for (int ip = 0; ip < cfg.np; ++ip)
            for (int ix = 0; ix < NX; ++ix)
                for (int ic = 0; ic < NC; ++ic) {
                    int at = index(ip, ix, ic);
                    if (terminal_ok(ip, ix) && std::isfinite(cur[at]))
                        best = std::max(best, cur[at]);
                }
        if (!std::isfinite(best)) {
            std::fprintf(stderr, "empty forward rigorous DP\n");
            std::abort();
        }
        return hi(best + L[0][cfg.np]);
    }

    void build_reachability() {
        if (!reach.empty()) return;
        int total = state_count();
        reach.assign(N + 2, std::vector<unsigned char>(total, 0));
        coreach.assign(N + 2, std::vector<unsigned char>(total, 0));
        reach[1][root_index()] = 1;
        for (int stage = 1; stage <= N; ++stage) {
            for (int ip = 0; ip < cfg.np; ++ip) {
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        int source = index(ip, ix, ic);
                        if (!reach[stage][source]) continue;
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            ++reach_nodes;
                            reach[stage + 1][index(tr.p2, tr.x2, tr.c2)] = 1;
                        });
                    }
                }
            }
        }
        for (int ip = 0; ip < cfg.np; ++ip)
            for (int ix = 0; ix < NX; ++ix)
                for (int ic = 0; ic < NC; ++ic)
                    if (terminal_ok(ip, ix)) coreach[N + 1][index(ip, ix, ic)] = 1;
        for (int stage = N; stage >= 1; --stage) {
            for (int ip = 0; ip < cfg.np; ++ip) {
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        int source = index(ip, ix, ic);
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            ++reach_nodes;
                            if (coreach[stage + 1][index(tr.p2, tr.x2, tr.c2)])
                                coreach[stage][source] = 1;
                        });
                    }
                }
            }
        }
    }

    double majorant_bound() {
        if (!safe) return INFINITY;
        build_reachability();
        bool old_state = cfg.state_potentials;
        cfg.state_potentials = false;
        std::fill(L[N].begin(), L[N].end(), 0);
        for (int stage = N; stage >= 1; --stage) {
            std::vector<double> req(cfg.np, -INFINITY);
            majorant_mode = true;
            for (int ip = 0; ip < cfg.np; ++ip) {
                if (p[ip + 1] <= p[ip]) continue;
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        int source = index(ip, ix, ic);
                        if (!reach[stage][source] || !coreach[stage][source]) continue;
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            if (!coreach[stage + 1][index(tr.p2, tr.x2, tr.c2)]) return;
                            I b = stage_bound(stage, ip, tr, x[ix]);
                            ++rigorous_nodes;
                            req[ip] = std::max(req[ip], b.h);
                        });
                    }
                }
            }
            majorant_mode = false;
            std::vector<double> nodes(cfg.np + 1, -INFINITY);
            for (int cell = 0; cell < cfg.np; ++cell) {
                if (!std::isfinite(req[cell])) continue;
                nodes[cell] = std::max(nodes[cell], req[cell]);
                nodes[cell + 1] = std::max(nodes[cell + 1], req[cell]);
            }
            for (double& v : nodes) v = std::isfinite(v) ? hi(v) : 0;
            L[stage - 1] = nodes;
        }
        cfg.state_potentials = old_state;
        return hi(L[0][cfg.np]);
    }

    double majorant_bound_pl() {
        if (!safe) return INFINITY;
        build_reachability();
        bool old_state = cfg.state_potentials;
        int old_depth = cfg.pair_depth;
        cfg.state_potentials = false;
        cfg.pair_depth = 0; // fixed-P endpoint evaluations must remain fixed
        std::fill(L[N].begin(), L[N].end(), 0);
        for (int stage = N; stage >= 1; --stage) {
            std::vector<double> left(cfg.np, -INFINITY), right(cfg.np, -INFINITY),
                                hess(cfg.np, 0);
            majorant_mode = true;
            for (int ip = 0; ip < cfg.np; ++ip) {
                if (p[ip + 1] <= p[ip]) continue;
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        int source = index(ip, ix, ic);
                        if (!reach[stage][source] || !coreach[stage][source]) continue;
                        fixed_source_p = p[ip];
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            if (!coreach[stage + 1][index(tr.p2, tr.x2, tr.c2)]) return;
                            left[ip] = std::max(left[ip], stage_bound(stage, ip, tr, x[ix]).h);
                        });
                        fixed_source_p = p[ip + 1];
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            if (!coreach[stage + 1][index(tr.p2, tr.x2, tr.c2)]) return;
                            right[ip] = std::max(right[ip], stage_bound(stage, ip, tr, x[ix]).h);
                        });
                        fixed_source_p = NAN;
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            if (!coreach[stage + 1][index(tr.p2, tr.x2, tr.c2)]) return;
                            hess[ip] = std::max(hess[ip], stage_hessian(stage, ip, tr, x[ix]));
                            ++rigorous_nodes;
                        });
                    }
                }
            }
            fixed_source_p = NAN;
            majorant_mode = false;
            if (stage == 1) { debug_left = left; debug_right = right; debug_hess = hess; }
            std::vector<double> lc(cfg.np, -INFINITY), rc(cfg.np, -INFINITY);
            for (int ip = 0; ip < cfg.np; ++ip) {
                if (!std::isfinite(left[ip]) && std::isfinite(right[ip])) left[ip] = right[ip];
                if (!std::isfinite(right[ip]) && std::isfinite(left[ip])) right[ip] = left[ip];
                if (!std::isfinite(left[ip]) || !std::isfinite(right[ip])) continue;
                I width = I(p[ip + 1]) - I(p[ip]);
                I pad = I(hess[ip]) * width * width / I(8);
                lc[ip] = hi(left[ip] + pad.h);
                rc[ip] = hi(right[ip] + pad.h);
            }
            std::vector<double> nodes(cfg.np + 1, -INFINITY);
            if (cfg.np > 0) {
                nodes[0] = lc[0];
                nodes[cfg.np] = rc[cfg.np - 1];
                for (int j = 1; j < cfg.np; ++j)
                    nodes[j] = std::max(rc[j - 1], lc[j]);
            }
            for (double& v : nodes) v = std::isfinite(v) ? hi(v) : 0;
            L[stage - 1] = nodes;
        }
        cfg.state_potentials = old_state;
        cfg.pair_depth = old_depth;
        fixed_source_p = NAN;
        majorant_mode = false;
        return hi(L[0][cfg.np]);
    }

    double majorant_bound_state_pl() {
        if (!safe) return INFINITY;
        build_reachability();
        bool old_state = cfg.state_potentials;
        int old_depth = cfg.pair_depth;
        cfg.state_potentials = true;
        cfg.pair_depth = 0;
        Ls.assign(N + 1, std::vector<std::vector<double>>(
            NX * NC, std::vector<double>(cfg.np + 1, 0)));
        for (int stage = N; stage >= 1; --stage) {
            majorant_mode = true;
            for (int ix = 0; ix < NX; ++ix) {
                for (int ic = 0; ic < NC; ++ic) {
                    std::vector<double> left(cfg.np, -INFINITY),
                                        right(cfg.np, -INFINITY), hess(cfg.np, 0);
                    for (int ip = 0; ip < cfg.np; ++ip) {
                        if (p[ip + 1] <= p[ip]) continue;
                        int source = index(ip, ix, ic);
                        if (!reach[stage][source] || !coreach[stage][source]) continue;
                        fixed_source_p = p[ip];
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            if (!coreach[stage + 1][index(tr.p2, tr.x2, tr.c2)]) return;
                            left[ip] = std::max(left[ip], stage_bound(stage, ip, tr, x[ix]).h);
                        });
                        fixed_source_p = p[ip + 1];
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            if (!coreach[stage + 1][index(tr.p2, tr.x2, tr.c2)]) return;
                            right[ip] = std::max(right[ip], stage_bound(stage, ip, tr, x[ix]).h);
                        });
                        fixed_source_p = NAN;
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            if (!coreach[stage + 1][index(tr.p2, tr.x2, tr.c2)]) return;
                            hess[ip] = std::max(hess[ip], stage_hessian(stage, ip, tr, x[ix]));
                            ++rigorous_nodes;
                        });
                    }
                    fixed_source_p = NAN;
                    std::vector<double> lc(cfg.np, -INFINITY), rc(cfg.np, -INFINITY);
                    for (int ip = 0; ip < cfg.np; ++ip) {
                        if (!std::isfinite(left[ip]) && std::isfinite(right[ip])) left[ip] = right[ip];
                        if (!std::isfinite(right[ip]) && std::isfinite(left[ip])) right[ip] = left[ip];
                        if (!std::isfinite(left[ip]) || !std::isfinite(right[ip])) continue;
                        I width = I(p[ip + 1]) - I(p[ip]);
                        I pad = I(hess[ip]) * width * width / I(8);
                        lc[ip] = hi(left[ip] + pad.h);
                        rc[ip] = hi(right[ip] + pad.h);
                    }
                    std::vector<double> nodes(cfg.np + 1, -INFINITY);
                    nodes[0] = lc[0];
                    nodes[cfg.np] = rc[cfg.np - 1];
                    for (int j = 1; j < cfg.np; ++j) nodes[j] = std::max(rc[j - 1], lc[j]);
                    for (double& v : nodes) v = std::isfinite(v) ? hi(v) : 0;
                    Ls[stage - 1][ix * NC + ic] = nodes;
                }
            }
            majorant_mode = false;
        }
        cfg.state_potentials = old_state;
        cfg.pair_depth = old_depth;
        fixed_source_p = NAN;
        majorant_mode = false;
        int root_state = root_index() % (NX * NC);
        double result = Ls[0][root_state][cfg.np];
        return std::isfinite(result) ? hi(result) : INFINITY;
    }

    double majorant_modified_upper() {
        if (!safe) return INFINITY;
        bool old_state = cfg.state_potentials;
        cfg.state_potentials = false;
        majorant_mode = false;
        double worst = -INFINITY;
        for (int stage = 1; stage <= N; ++stage) {
            for (int ip = 0; ip < cfg.np; ++ip) {
                for (int ix = 0; ix < NX; ++ix) {
                    for (int ic = 0; ic < NC; ++ic) {
                        for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                            worst = std::max(worst, stage_bound(stage, ip, tr, x[ix]).h);
                        });
                    }
                }
            }
        }
        cfg.state_potentials = old_state;
        return worst;
    }
};

inline std::string interval_string(I a) {
    std::ostringstream s;
    s << std::setprecision(17) << "[" << a.l << "," << a.h << "]";
    return s.str();
}
