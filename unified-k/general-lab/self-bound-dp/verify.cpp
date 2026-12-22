#include "dp.hpp"
#include <cstring>
#include <iostream>

static double number(const char* s) {
    char* end = nullptr;
    double v = std::strtod(s, &end);
    if (!end || *end) {
        std::fprintf(stderr, "bad number: %s\n", s);
        std::exit(2);
    }
    return v;
}

static Config config(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--np") && i + 1 < argc) c.np = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--nx") && i + 1 < argc) c.nx = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--cap-refine") && i + 1 < argc) c.cap_refine = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--y-sub") && i + 1 < argc) c.y_sub = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--a-sub") && i + 1 < argc) c.a_sub = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--p-sub") && i + 1 < argc) c.p_sub = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--target-sub") && i + 1 < argc) c.target_sub = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--pair-depth") && i + 1 < argc) c.pair_depth = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--x-power") && i + 1 < argc) c.x_power = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--state-potentials")) c.state_potentials = true;
        else if (!std::strcmp(argv[i], "--potential-scale") && i + 1 < argc) c.potential_scale = number(argv[++i]);
        else if (!std::strcmp(argv[i], "--a-floor") && i + 1 < argc) c.a_floor = number(argv[++i]);
        else if (!std::strcmp(argv[i], "--no-potentials")) c.potentials = false;
    }
    return c;
}

static bool pair_arg(int argc, char** argv, const char* name, I& out) {
    for (int i = 1; i + 2 < argc; ++i) {
        if (!std::strcmp(argv[i], name)) {
            out = I(lo(number(argv[i + 1])), hi(number(argv[i + 2])));
            return true;
        }
    }
    return false;
}

static Outer read_outer(int argc, char** argv) {
    Outer o;
    if (!pair_arg(argc, argv, "--s", o.s) || !pair_arg(argc, argv, "--w", o.w) ||
        !pair_arg(argc, argv, "--t", o.t) || !pair_arg(argc, argv, "--q", o.q) ||
        !pair_arg(argc, argv, "--m", o.m)) {
        std::fprintf(stderr, "point mode requires --s lo hi --w lo hi --t lo hi --q lo hi --m lo hi\n");
        std::exit(2);
    }
    for (int i = 1; i < argc; ++i) if (!std::strcmp(argv[i], "--terminal")) o.terminal = true;
    return o;
}

static void print_result(const char* mode, DP& dp, double bound, int exit_code) {
    std::cout << std::setprecision(17);
    std::cout << "{\"mode\":\"" << mode << "\",\"safe\":" << (dp.safe ? "true" : "false")
              << ",\"proof_status\":\"numerical_or_experimental_not_a_certificate\""
              << ",\"floating_root\":" << dp.floating_root
              << ",\"bound\":" << bound
              << ",\"bound_below_1\":" << (bound < 1 ? "true" : "false")
              << ",\"float_nodes\":" << dp.float_nodes
              << ",\"rigorous_nodes\":" << dp.rigorous_nodes
              << ",\"states\":" << dp.states
              << ",\"np\":" << dp.cfg.np << ",\"nx\":" << dp.cfg.nx
              << ",\"cap_nodes\":" << dp.NC << ",\"xmin\":" << dp.xmin
              << ",\"reward_m\":" << dp.par.reward_m
              << ",\"exit_code\":" << exit_code << "}\n";
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: verify float s w t q m [grid options] | verify point --s lo hi ... | verify root\n");
        return 2;
    }
    std::string mode = argv[1];
    Config cfg = config(argc, argv);
    if (mode == "root") {
        Outer o = root_outer();
        std::cout << std::setprecision(17)
                  << "{\"mode\":\"root\",\"global_fmin\":" << global_fmin()
                  << ",\"s\":" << interval_string(o.s) << ",\"w\":" << interval_string(o.w)
                  << ",\"t\":" << interval_string(o.t) << ",\"q\":" << interval_string(o.q)
                  << ",\"m\":" << interval_string(o.m) << "}\n";
        return 0;
    }
    Outer o;
    if (mode == "float" || mode == "forward" || mode == "majorant" || mode == "majorant-pl") {
        if (argc < 7) return 2;
        o.s = I(number(argv[2])); o.w = I(number(argv[3])); o.t = I(number(argv[4]));
        o.q = I(number(argv[5])); o.m = I(number(argv[6]));
    } else if (mode == "point" || mode == "point-forward" || mode == "point-majorant" ||
               mode == "point-majorant-pl" || mode == "point-state-majorant-pl") {
        o = read_outer(argc, argv);
    } else {
        std::fprintf(stderr, "unknown mode\n");
        return 2;
    }
    DP dp(o, cfg);
    if (!dp.safe) {
        print_result(mode.c_str(), dp, INFINITY, 2);
        return 2;
    }
    if (mode == "float") {
        print_result(mode.c_str(), dp, dp.floating_root, 0);
        return std::isfinite(dp.floating_root) ? 0 : 1;
    }
    if (mode == "forward") {
        double value = dp.forward_floating();
        print_result(mode.c_str(), dp, value, 0);
        return std::isfinite(value) ? 0 : 1;
    }
    if (mode == "majorant") {
        double value = dp.majorant_bound();
        print_result(mode.c_str(), dp, value, value < 1 ? 0 : 1);
        return value < 1 ? 0 : 1;
    }
    if (mode == "majorant-pl") {
        double value = dp.majorant_bound_pl();
        print_result(mode.c_str(), dp, value, value < 1 ? 0 : 1);
        return value < 1 ? 0 : 1;
    }
    double bound = mode == "point-forward" ? dp.forward_rigorous_bound() :
                   (mode == "point-majorant" ? dp.majorant_bound() :
                    (mode == "point-majorant-pl" ? dp.majorant_bound_pl() :
                     (mode == "point-state-majorant-pl" ? dp.majorant_bound_state_pl() : dp.rigorous_bound())));
    int code = bound < 1 ? 0 : 1;
    print_result(mode.c_str(), dp, bound, code);
    return code;
}
