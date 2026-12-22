#include "dp.hpp"
#include <iostream>
#include <vector>

// Diagnostic backtrace of the backward residual DP at the floating maximiser.
// This is not a certificate; it identifies the term preventing stage (b).
int main() {
    Outer o;
    o.s = I(0.08639069675382538); o.w = I(0.002665042530769867);
    o.t = I(1.626195939224667); o.q = I(0.5943165401508038);
    o.m = I(0.23073060282004454);
    Config cfg; cfg.np = 8; cfg.nx = 8;
    DP dp(o, cfg);
    int total = dp.state_count();
    std::vector<std::vector<double>> value(N + 2, std::vector<double>(total, -INFINITY));
    std::vector<std::vector<Transition>> choice(N + 2, std::vector<Transition>(total));
    for (auto& layer : choice) for (auto& tr : layer) tr.p2 = -1;
    for (int ip = 0; ip < cfg.np; ++ip)
        for (int ix = 0; ix < dp.NX; ++ix)
            for (int ic = 0; ic < dp.NC; ++ic)
                if (dp.terminal_ok(ip, ix)) value[N + 1][dp.index(ip, ix, ic)] = 0;
    for (int stage = N; stage >= 1; --stage) {
        for (int ip = 0; ip < cfg.np; ++ip) {
            for (int ix = 0; ix < dp.NX; ++ix) {
                for (int ic = 0; ic < dp.NC; ++ic) {
                    if (stage == 1 && dp.index(ip, ix, ic) != dp.root_index()) continue;
                    double best = -INFINITY;
                    dp.for_transitions(stage, ip, ix, ic, true, [&](const Transition& tr) {
                        double next = value[stage + 1][dp.index(tr.p2, tr.x2, tr.c2)];
                        if (!std::isfinite(next)) return;
                        double candidate = hi(dp.stage_bound(stage, ip, tr, dp.x[ix]).h + next);
                        if (candidate > best) {
                            best = candidate;
                            choice[stage][dp.index(ip, ix, ic)] = tr;
                        }
                    });
                    value[stage][dp.index(ip, ix, ic)] = best;
                }
            }
        }
    }
    int state = dp.root_index();
    std::cout << std::setprecision(17) << "{\"root_residual\":" << value[1][state]
              << ",\"L0\":" << dp.L[0][cfg.np]
              << ",\"bound\":" << hi(value[1][state] + dp.L[0][cfg.np])
              << ",\"stages\":[";
    for (int stage = 1; stage <= N; ++stage) {
        int ip = state / (dp.NX * dp.NC), rem = state % (dp.NX * dp.NC);
        int ix = rem / dp.NC, ic = rem % dp.NC;
        const Transition& tr = choice[stage][state];
        if (tr.p2 < 0) break;
        int target = dp.index(tr.p2, tr.x2, tr.c2);
        double reward = dp.stage_bound(stage, ip, tr, dp.x[ix]).h;
        double next = value[stage + 1][target];
        if (stage > 1) std::cout << ",";
        std::cout << "{\"stage\":" << stage << ",\"source_p_cell\":" << ip
                  << ",\"source_x_node\":" << ix << ",\"source_cap_node\":" << ic
                  << ",\"target_p_cell\":" << tr.p2 << ",\"target_x_node\":" << tr.x2
                  << ",\"target_cap_node\":" << tr.c2
                  << ",\"modified_reward_upper\":" << reward
                  << ",\"next_residual_upper\":" << next
                  << ",\"sum_upper\":" << hi(reward + next)
                  << ",\"P_mid\":" << tr.Pmid << ",\"a_mid\":" << tr.amid
                  << ",\"Y_mid\":" << tr.Ymid
                  << ",\"source_P_lo\":" << tr.pl << ",\"source_P_hi\":" << tr.ph
                  << ",\"target_P_lo\":" << tr.tl << ",\"target_P_hi\":" << tr.th << "}";
        state = target;
    }
    std::cout << "]}\n";
    return 0;
}
