#include "dp.hpp"
#include <chrono>
#include <cstring>
#include <iostream>
#include <string>

struct Counts {
    long long visited = 0, pruned = 0, certified = 0, unresolved = 0;
    long long dp_nodes = 0, reach_nodes = 0;
};

static Config cfg;
static Counts counts;
static int max_nodes = 1000, max_depth = 40;
static bool allow_unresolved = false, fatal = false, budget = false;

static double width(I a) { return a.h - a.l; }

static int choose_coordinate(const Outer& o, bool safety) {
    if (safety) {
        double ss = width(o.s) / 0.10, sw = width(o.w) / 0.01;
        return ss >= sw ? 0 : 1;
    }
    // This is only a branching heuristic.  Every coordinate split preserves
    // the closed cover, so the proof does not depend on the sensitivity estimate.
    const double scale[5] = {0.10, 0.01, 1.0, 0.10, 0.50};
    I d[5] = {o.s, o.w, o.t, o.q, o.m};
    int best = 0;
    double effect = -1;
    for (int j = 0; j < 5; ++j) {
        double e = width(d[j]) / scale[j];
        if (e > effect) { effect = e; best = j; }
    }
    return best;
}

static void print_box(const Outer& o, double bound) {
    std::cerr << std::setprecision(17) << "UNRESOLVED bound=" << bound
              << " s=" << interval_string(o.s) << " w=" << interval_string(o.w)
              << " t=" << interval_string(o.t) << " q=" << interval_string(o.q)
              << " m=" << interval_string(o.m) << " terminal=" << o.terminal << "\n";
}

static void process(Outer o, int depth);

static void split_box(Outer o, int depth, bool safety) {
    if (fatal || budget) return;
    int dim = choose_coordinate(o, safety);
    I d = dim == 0 ? o.s : dim == 1 ? o.w : dim == 2 ? o.t : dim == 3 ? o.q : o.m;
    double mid = d.l + (d.h - d.l) / 2;
    if (!(mid > d.l && mid < d.h) || depth >= max_depth) {
        ++counts.unresolved;
        print_box(o, INFINITY);
        if (!allow_unresolved) fatal = true;
        return;
    }
    Outer left = o, right = o;
    I a(d.l, mid), b(mid, d.h);
    if (dim == 0) { left.s = a; right.s = b; }
    else if (dim == 1) { left.w = a; right.w = b; }
    else if (dim == 2) { left.t = a; right.t = b; }
    else if (dim == 3) { left.q = a; right.q = b; }
    else {
        left.m = a; right.m = b;
        // Once m is split, the lower total-W terminal condition is valid on
        // both children and is enabled as required by the design.
        left.terminal = right.terminal = true;
    }
    process(left, depth + 1);
    process(right, depth + 1);
}

static void process(Outer o, int depth) {
    if (fatal || budget) return;
    if (++counts.visited > max_nodes) { budget = true; return; }
    o.t.l = std::max(1.0, o.t.l);
    DP dp(o, cfg);
    if (!dp.necessary()) { ++counts.pruned; return; }
    if (!dp.safe) {
        split_box(o, depth, true);
        return;
    }
    double bound = dp.majorant_bound_state_pl();
    counts.dp_nodes += dp.rigorous_nodes;
    counts.reach_nodes += dp.reach_nodes;
    if (bound < 1) { ++counts.certified; return; }
    if (depth >= max_depth) {
        ++counts.unresolved;
        print_box(o, bound);
        if (!allow_unresolved) fatal = true;
        return;
    }
    split_box(o, depth, false);
}

int main(int argc, char** argv) {
    int shard = 0, shards = 1;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--shard") && i + 1 < argc) shard = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--shards") && i + 1 < argc) shards = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--max-nodes") && i + 1 < argc) max_nodes = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--max-depth") && i + 1 < argc) max_depth = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--np") && i + 1 < argc) cfg.np = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--nx") && i + 1 < argc) cfg.nx = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--cap-refine") && i + 1 < argc) cfg.cap_refine = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--y-sub") && i + 1 < argc) cfg.y_sub = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--allow-unresolved")) allow_unresolved = true;
    }
    if (shards < 1 || shard < 0 || shard >= shards) return 2;
    Outer root = root_outer();
    double sl = root.s.l + (root.s.h - root.s.l) * shard / shards;
    double sh = root.s.l + (root.s.h - root.s.l) * (shard + 1) / shards;
    root.s = I(sl, sh);
    auto begin = std::chrono::steady_clock::now();
    process(root, 0);
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    std::cout << std::setprecision(17)
              << "{\"shard\":" << shard << ",\"shards\":" << shards
              << ",\"proof_status\":\"incomplete_experimental_cover\""
              << ",\"visited\":" << counts.visited << ",\"pruned\":" << counts.pruned
              << ",\"below_1_experimental\":" << counts.certified << ",\"unresolved\":" << counts.unresolved
              << ",\"dp_nodes\":" << counts.dp_nodes << ",\"reach_nodes\":" << counts.reach_nodes
              << ",\"budget_exhausted\":" << (budget ? "true" : "false")
              << ",\"fatal_unresolved\":" << (fatal ? "true" : "false")
              << ",\"elapsed_seconds\":" << elapsed << ",\"np\":" << cfg.np
              << ",\"nx\":" << cfg.nx << ",\"cap_refine\":" << cfg.cap_refine
              << ",\"y_sub\":" << cfg.y_sub << "}\n";
    if (fatal || counts.unresolved) return 3;
    if (budget) return 2;
    return 0;
}
