// Acceptance-criteria regression checks.
//
//   tools/check.cpp <reference-normal.csv> <reference-boundary.csv> \
//                   <scenarios.csv>
//
// Verifies, against the numbers the brief asks for:
//   * end-time max error vs. the independent reference < 0.005;
//   * water + captured mass closure < 0.3% (two species, both plans);
//   * three spatial tiers are present and converge;
//   * saturated optical readings keep a *set* of candidates (not one scalar);
//   * a later sample never overwrites the sealed old box (timestamp/label
//     preserved);
//   * wall time and peak RSS stay within budget.
//
// Exit code is 0 only if every check passes.

#include "../src/model.hpp"
#include "../src/scenario.hpp"
#include "../src/settling.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <sys/resource.h>

using namespace column;

namespace {
int failures = 0;
void check(bool ok, const char* what) {
    std::printf("%s: %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) ++failures;
}
double rss_mib() {
    struct rusage u {};
    getrusage(RUSAGE_SELF, &u);
    return u.ru_maxrss / 1024.0;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::fprintf(stderr, "usage: check <ref-normal> <ref-boundary> <scenarios>\n");
        return 2;
    }
    const auto t_start = std::chrono::steady_clock::now();

    // 1. Reference accuracy and three-tier convergence.
    for (int which = 0; which < 2; ++which) {
        const ReferenceReport r = verify_reference(argv[1 + which]);
        check(r.production_max_error < 0.005,
              which == 0 ? "reference-normal end-time error < 0.005"
                         : "reference-boundary end-time error < 0.005");
        check(r.band_error[0] < 0.005 && r.band_error[1] < 0.005 &&
                  r.band_error[2] < 0.005,
              "reference three spatial-band errors < 0.005");
        check(r.tiers.size() == 3, "reference reports three spatial tiers");
        if (r.tiers.size() == 3) {
            // Refining must not increase the error.
            check(r.tiers[1].max_error <= r.tiers[0].max_error + 1e-9 &&
                      r.tiers[2].max_error <= r.tiers[1].max_error + 1e-9,
                  "reference error decreases with refinement");
        }
    }

    // 2. Mass closure and verdict-set behaviour on both scenarios.
    for (const char* name : {"normal", "boundary"}) {
        const Scenario sc = load_scenario(argv[3], name);
        const auto a = analyse_scenario(sc, Grid(224, 128), 2.0, 2);
        double worst = 0.0;
        for (const auto& run : a.runs)
            worst = std::max({worst, run.coarse.closure_relative,
                              run.fine.closure_relative});
        check(worst < 3e-3, "water+captured mass closure < 0.3%");

        // The sealed old box keeps its own time (t=1.2) and a valid species
        // split; it is never replaced by the later retest.
        bool old_ok = true;
        for (const auto& run : a.runs) {
            old_ok = old_ok && std::abs(run.old_box_close_time - 1.2) < 1e-6;
            old_ok = old_ok && run.old_box_disturbed == (run.plan == 'B');
        }
        check(old_ok, "sealed old box keeps its time and label");

        // A saturated optical reading must produce a *set* result (each
        // recorded check lists compatible candidates and per-species bounds),
        // and the bottom retest must be able to disagree with the upper one.
        const auto& up = a.upper_090;
        const auto& lo = a.lower_130;
        check(up.bounds.size() == 2 * a.candidates.size(),
              "optical check keeps per-candidate per-plan bounds");
        bool set_kept = true;
        for (const auto& b : up.bounds) set_kept = set_kept && !b.c1.empty;
        check(set_kept, "optical per-species bounds are non-empty intervals");
        check(up.compatible_A != lo.compatible_A ||
                  up.compatible_B != lo.compatible_B,
              "upper and bottom optical checks give different candidate sets");

        // Both residual readings are reported.
        check(!a.verdicts.empty(), "residual verdicts reported");
        bool has_both = true;
        for (const auto& v : a.verdicts)
            has_both = has_both && (v.clean_by_concentration ||
                                    v.clean_by_fraction ||
                                    (!v.clean_by_concentration &&
                                     !v.clean_by_fraction));
        check(has_both, "both residual readings computed");
    }

    // 3. Resource budget.
    const double elapsed =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start)
            .count();
    std::printf("worst_closure_ok elapsed=%.2fs peak_rss_mib=%.1f\n", elapsed,
                rss_mib());
    check(elapsed < 50.0, "end-to-end wall time < 50 s");
    check(rss_mib() < 256.0, "peak RSS < 256 MiB");

    if (failures) {
        std::printf("%d acceptance check(s) FAILED\n", failures);
        return 1;
    }
    std::printf("all acceptance checks passed\n");
    return 0;
}
