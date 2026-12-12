// Command-line driver for the settling-column analysis.
//
//   column solve <scenarios.csv> [case]        analyse one / all cases
//   column verify <reference.csv>               independent reference check
//   column selftest                             built-in conservation checks
//
// Every mode prints a compact, machine-greppable report to stdout.  The
// analysis keeps conclusion *sets* (which candidates / which parameter
// intervals remain compatible) instead of collapsing to one reading.

#include "model.hpp"
#include "scenario.hpp"
#include "settling.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <vector>

using namespace column;

namespace {

std::string join(const std::vector<int>& v) {
    if (v.empty()) return "{}";
    std::ostringstream out;
    out << '{';
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i) out << ',';
        out << v[i];
    }
    out << '}';
    return out.str();
}

std::string interval_text(const Interval& i) {
    std::ostringstream out;
    if (i.empty) {
        out << "[none]";
    } else {
        out << '[' << std::setprecision(5) << i.lo << ',' << i.hi << ']';
    }
    return out.str();
}

double peak_rss_mib() {
    struct rusage usage {};
    getrusage(RUSAGE_SELF, &usage);
    return usage.ru_maxrss / 1024.0;  // ru_maxrss is KiB on Linux
}

void print_plan(const ScenarioAnalysis& a, const PlanRun& r) {
    const Candidate& cand =
        a.candidates[static_cast<std::size_t>(r.candidate)];
    std::cout << "  candidate " << r.candidate << " [" << cand.label
              << "] plan " << r.plan << '\n';
    std::cout << "    end_time=" << std::setprecision(4) << r.end_time
              << " remaining_window=" << r.remaining_window << '\n';
    std::cout << "    old_box(t=" << r.old_box_close_time << "): c1="
              << std::setprecision(6) << r.old_box.avg1
              << " c2=" << r.old_box.avg2
              << " sampled_m1=" << r.old_sampled_mass1
              << " sampled_m2=" << r.old_sampled_mass2
              << " coarse_fraction=" << r.old_coarse_fraction
              << " disturbed=" << (r.old_box_disturbed ? "yes" : "no") << '\n';
    std::cout << "    next_box(t=" << r.next_box_time << "): c1="
              << r.next_box.avg1 << " c2=" << r.next_box.avg2
              << " m1=" << r.next_box.mass1 << " m2=" << r.next_box.mass2
              << " carry1=" << r.carryover1 << " carry2=" << r.carryover2
              << '\n';
    std::cout << "    bottom_band c1=" << r.bottom_band.avg1
              << " c2=" << r.bottom_band.avg2 << " surface_band c1="
              << r.surface_band.avg1 << " c2=" << r.surface_band.avg2 << '\n';
    std::cout << "    optical: upper@0.9=" << r.opt_upper_090
              << " upper@1.3=" << r.opt_upper_130
              << " lower@1.3=" << r.opt_lower_130 << '\n';
    for (int sp = 0; sp < 2; ++sp) {
        const SpeciesSummary& s = sp == 0 ? r.coarse : r.fine;
        std::cout << "    " << (sp == 0 ? "coarse" : "fine")
                  << ": fed=" << s.fed << " water=" << s.water
                  << " captured=" << s.captured << " sampled=" << s.sampled
                  << " resuspended=" << s.resuspended
                  << " closure_rel=" << std::scientific << s.closure_relative
                  << std::defaultfloat << '\n';
    }
}

void print_check(const char* name, const OpticalCheck& c) {
    std::cout << "  " << name << " t=" << c.t << " (" << c.x << ',' << c.y
              << ") recorded=" << (c.recorded ? "yes" : "no") << " interval=["
              << std::setprecision(5) << c.lo << ',' << c.hi
              << "] compatible_union=" << join(c.compatible)
              << " A=" << join(c.compatible_A) << " B=" << join(c.compatible_B)
              << '\n';
    for (const auto& p : c.predictions) {
        std::cout << "    candidate " << p.candidate << " plan " << p.plan
                  << " optical=" << std::setprecision(6) << p.optical
                  << (p.compatible ? " (fits)" : " (excluded)") << '\n';
    }
    for (const auto& b : c.bounds) {
        std::cout << "    candidate " << b.candidate << " plan " << b.plan
                  << " bounds c1=" << interval_text(b.c1)
                  << " c2=" << interval_text(b.c2) << '\n';
    }
}

int solve(const std::string& path, const std::string& only) {
    const auto names = scenario_names(path);
    if (names.empty()) {
        std::cerr << "no scenarios in " << path << '\n';
        return 2;
    }
    std::vector<std::string> selected;
    for (const auto& n : names) {
        if (only.empty() || n == only) selected.push_back(n);
    }
    if (selected.empty()) {
        std::cerr << "scenario '" << only << "' not found\n";
        return 2;
    }

    Grid grid(224, 128);
    for (const auto& name : selected) {
        const Scenario scenario = load_scenario(path, name);
        const auto analysis = analyse_scenario(scenario, grid, 2.0, 2);
        std::cout << "scenario=" << name << '\n';

        for (char plan : {'A', 'B'}) {
            std::cout << "plan " << plan << ":\n";
            for (const auto& r : analysis.runs)
                if (r.plan == plan) print_plan(analysis, r);
        }

        print_check("upper_090", analysis.upper_090);
        print_check("upper_130", analysis.upper_130);
        print_check("lower_130", analysis.lower_130);

        std::cout << "residual_limits coarse<=" << analysis.coarse_limit
                  << " fine<=" << analysis.fine_limit << '\n';
        for (const auto& v : analysis.verdicts) {
            std::cout << "  verdict candidate=" << v.candidate
                      << " plan=" << v.plan << " next_c1=" << std::setprecision(6)
                      << v.coarse_mean << " next_c2=" << v.fine_mean
                      << " carry1=" << v.carryover1
                      << " carry2=" << v.carryover2
                      << " clean_conc=" << (v.clean_by_concentration ? "yes" : "no")
                      << " clean_frac=" << (v.clean_by_fraction ? "yes" : "no")
                      << '\n';
        }
        std::cout << "clean_set_A=" << join(analysis.clean_set_A)
                  << " clean_set_B=" << join(analysis.clean_set_B)
                  << "  (concentration reading)\n";
        std::cout << "clean_frac_set_A=" << join(analysis.clean_frac_set_A)
                  << " clean_frac_set_B=" << join(analysis.clean_frac_set_B)
                  << "  (fraction reading)\n";
        std::cout << "compatible_upper_090=" << join(analysis.upper_090.compatible)
                  << " compatible_lower_130="
                  << join(analysis.lower_130.compatible) << '\n';

        // Explicit A-vs-B comparison on the three axes the schedule asks
        // about: old-box usability, next-box amount of each species, and
        // remaining operable time.  Use candidate 0 as the reference display
        // but report the range over candidates.
        std::cout << "plan_compare (candidate 0; ranges over candidates):\n";
        const PlanRun* a0 = find_run(analysis, 0, 'A');
        const PlanRun* b0 = find_run(analysis, 0, 'B');
        if (a0 && b0) {
            double carrA_lo = 1e300, carrA_hi = -1e300;
            double carrB_lo = 1e300, carrB_hi = -1e300;
            double finA_lo = 1e300, finA_hi = -1e300;
            double finB_lo = 1e300, finB_hi = -1e300;
            for (const auto& v : analysis.verdicts) {
                if (v.plan == 'A') {
                    carrA_lo = std::min(carrA_lo, v.carryover1);
                    carrA_hi = std::max(carrA_hi, v.carryover1);
                    finA_lo = std::min(finA_lo, v.carryover2);
                    finA_hi = std::max(finA_hi, v.carryover2);
                } else {
                    carrB_lo = std::min(carrB_lo, v.carryover1);
                    carrB_hi = std::max(carrB_hi, v.carryover1);
                    finB_lo = std::min(finB_lo, v.carryover2);
                    finB_hi = std::max(finB_hi, v.carryover2);
                }
            }
            std::cout << "  old_box_usable A="
                      << (a0->old_box_disturbed ? "compromised" : "intact")
                      << " B=" << (b0->old_box_disturbed ? "compromised" : "intact")
                      << " (B stirring overlaps the [1,1.2] sealing window)\n";
            std::cout << "  next_coarse_mass A=" << a0->next_box.mass1
                      << " B=" << b0->next_box.mass1 << '\n';
            std::cout << "  next_fine_mass A=" << a0->next_box.mass2
                      << " B=" << b0->next_box.mass2 << '\n';
            std::cout << "  carryover_coarse_frac A=[" << carrA_lo << ',' << carrA_hi
                      << "] B=[" << carrB_lo << ',' << carrB_hi << "]\n";
            std::cout << "  carryover_fine_frac A=[" << finA_lo << ',' << finA_hi
                      << "] B=[" << finB_lo << ',' << finB_hi << "]\n";
            std::cout << "  remaining_window A=" << a0->remaining_window
                      << " B=" << b0->remaining_window << '\n';
            std::cout << "  retest_affordable A=upper(y=0.8) B=bottom(y=0.1)\n";

            // Surface-vs-bottom spread across candidates: the demonstration's
            // key phenomenon is that similar surface turbidity can hide
            // different bottom content.
            double sup_lo = 1e300, sup_hi = -1e300;
            double bot_lo = 1e300, bot_hi = -1e300;
            for (const auto& v : analysis.verdicts) {
                if (v.plan != 'A') continue;
                const PlanRun* r = find_run(analysis, v.candidate, 'A');
                if (!r) continue;
                sup_lo = std::min(sup_lo, r->surface_band.optical());
                sup_hi = std::max(sup_hi, r->surface_band.optical());
                bot_lo = std::min(bot_lo, r->bottom_band.optical());
                bot_hi = std::max(bot_hi, r->bottom_band.optical());
            }
            std::cout << "  surface_optical_spread=[" << sup_lo << ',' << sup_hi
                      << "] bottom_optical_spread=[" << bot_lo << ',' << bot_hi
                      << "] (plan A; similar surface can hide different bottom)\n";
        }
        if (analysis.has_resuspension) {
            std::cout << "resuspension_rate interval=["
                      << analysis.rate_lo << ',' << analysis.rate_hi
                      << "] nominal=" << analysis.rate_nominal << '\n';
            for (const auto& p : analysis.rate_sensitivity)
                std::cout << "  rate_point candidate=" << p.candidate
                          << " plan=" << p.plan << " rate=" << p.rate
                          << " next_c1=" << p.next_c1
                          << " next_c2=" << p.next_c2
                          << " next_m1=" << p.next_m1
                          << " next_m2=" << p.next_m2 << '\n';
        }
        std::cout << '\n';
    }

    std::cout << "peak_rss_mib=" << std::fixed << std::setprecision(1)
              << peak_rss_mib() << '\n';
    return 0;
}

int verify(const std::string& path) {
    const ReferenceReport r = verify_reference(path);
    std::cout << "reference a=" << std::setprecision(6) << r.a << " d=" << r.d
              << " t=" << r.t << " points=" << r.points << '\n';
    std::cout << "production_max_error=" << std::scientific
              << std::setprecision(6) << r.production_max_error
              << std::defaultfloat << '\n';
    static const char* band_names[3] = {"bottom", "middle", "top"};
    for (int b = 0; b < 3; ++b)
        std::cout << "band_error_" << band_names[b] << "=" << std::scientific
                  << std::setprecision(3) << r.band_error[b] << '\n';
    for (const auto& t : r.tiers)
        std::cout << "tier " << t.nx << "x" << t.ny << " steps=" << t.steps
                  << " max_error=" << std::scientific << std::setprecision(3)
                  << t.max_error << std::defaultfloat << '\n';
    std::cout << "peak_rss_mib=" << std::fixed << std::setprecision(1)
              << peak_rss_mib() << '\n';
    const bool ok = r.production_max_error <= 0.005;
    std::cout << "reference_ok=" << (ok ? "yes" : "no") << '\n';
    return ok ? 0 : 1;
}

int selftest() {
    int failures = 0;
    auto check = [&](bool ok, const char* what) {
        std::cout << (ok ? "PASS " : "FAIL ") << what << '\n';
        if (!ok) ++failures;
    };

    Grid g(224, 128);
    {
        Tank tank(g, {0.14, 0.012, 0.09}, {0.04, 0.018, 0.04});
        tank.feed(Box::centered(0.25, 0.75, 0.12, 0.12), 0.4, 0.3);
        for (int k = 0; k < 500; ++k) tank.step(0.004, 0.012, 0.018);
        const double rel1 =
            std::abs(tank.mass_error(tank.coarse())) / tank.coarse().fed;
        const double rel2 =
            std::abs(tank.mass_error(tank.fine())) / tank.fine().fed;
        check(rel1 < 3e-3, "coarse mass closure < 0.3%");
        check(rel2 < 3e-3, "fine mass closure < 0.3%");
    }
    {
        Tank tank(g, {0.14, 0.012, 0.0}, {0.04, 0.018, 0.0});
        tank.feed(Box::centered(0.25, 0.75, 0.12, 0.12), 1.0, 1.0);
        double m1 = tank.coarse().fed;
        for (int k = 0; k < 3000; ++k) tank.step(0.004, 0.012, 0.018);
        check(std::abs(tank.accounted(tank.coarse()) - m1) / m1 < 1e-10,
              "long settling conserves coarse mass");
    }
    check(peak_rss_mib() < 256.0, "RSS under 256 MiB");
    if (failures) {
        std::cout << failures << " selftest failure(s)\n";
        return 1;
    }
    std::cout << "selftest ok\n";
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) {
            std::cerr << "usage: column solve <scenarios.csv> [case] | "
                         "verify <reference.csv> | selftest\n";
            return 2;
        }
        const std::string mode = argv[1];
        if (mode == "solve") {
            if (argc < 3) {
                std::cerr << "solve needs a scenarios CSV\n";
                return 2;
            }
            return solve(argv[2], argc >= 4 ? argv[3] : "");
        }
        if (mode == "verify") {
            if (argc < 3) {
                std::cerr << "verify needs a reference CSV\n";
                return 2;
            }
            return verify(argv[2]);
        }
        if (mode == "selftest") return selftest();
        std::cerr << "unknown mode '" << mode << "'\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << '\n';
        return 1;
    }
}
