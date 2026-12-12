#include "model.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace column {

namespace {

constexpr double kCoarseSpeed = 0.14;
constexpr double kFineSpeed = 0.04;
constexpr double kCoarseCapture = 0.09;
constexpr double kFineCapture = 0.04;
constexpr double kStirIncrement = 0.015;

const Box kFeed = Box::centered(0.25, 0.75, 0.12, 0.12);
const Box kUpperBox = Box::centered(0.5, 0.8, 0.06, 0.06);
const Box kLowerBox = Box::centered(0.5, 0.1, 0.06, 0.06);
const Box kResuspendPatch = Box::centered(0.4, 0.1, 0.12, 0.12);

constexpr double kFeedCoarse = 0.4;
constexpr double kFeedFine = 0.3;

constexpr double kDt = 0.004;

struct TimelineOptions {
    bool stirring = false;
    bool resuspension = false;
    double resuspend_rate = 0.0;
    double end_time = 2.0;
    double sample_t0 = 1.0;
    double sample_t1 = 1.2;
    double sample_flow = 0.02;
};

struct ProbeSnapshot {
    double opt_upper_090 = NAN;
    double opt_upper_130 = NAN;
    double opt_lower_130 = NAN;
    double probe_c1_upper_090 = NAN, probe_c2_upper_090 = NAN;
    double probe_c1_upper_130 = NAN, probe_c2_upper_130 = NAN;
    double probe_c1_lower_130 = NAN, probe_c2_lower_130 = NAN;
    double mass_upper_window_coarse = 0.0;
    double mass_upper_window_fine = 0.0;
    RegionStats upper_at_close;
    double upper_close_time = NAN;
};

// Event boundaries at which a sub-step must be clipped so windows never leak
// across a boundary.
double next_boundary(double t, double target) {
    double b = target;
    for (double e : {0.8, 0.9, 1.0, 1.2, 1.3, 1.4}) {
        if (e > t + 1e-12 && e < b) b = e;
    }
    return b;
}

ProbeSnapshot advance(Tank& tank, double& t, double target,
                      const TimelineOptions& opt, double base_D1,
                      double base_D2) {
    ProbeSnapshot snap;
    bool sealed = false;
    bool g090 = false, g130u = false, g130l = false;

    auto maybe_probe = [&](bool& got, double when, double& optv, double& c1,
                           double& c2, double px, double py) {
        if (got || t < when - 1e-9) return;
        optv = tank.point_optical(px, py);
        c1 = tank.point_coarse(px, py);
        c2 = tank.point_fine(px, py);
        got = true;
    };

    while (t < target - 1e-12) {
        double h = std::min(kDt, target - t);
        const double edge = next_boundary(t, target);
        h = std::min(h, edge - t);
        if (h <= 0.0) break;

        if (opt.resuspension && t >= 0.8 - 1e-12 && t < 0.9 - 1e-12) {
            const double fraction = 1.0 - std::exp(-opt.resuspend_rate * h);
            const double released = tank.release_captured_coarse(fraction);
            tank.inject_coarse(kResuspendPatch, released);
        }

        double D1 = base_D1, D2 = base_D2;
        if (opt.stirring && t >= 1.0 - 1e-12 && t < 1.4 - 1e-12) {
            D1 += kStirIncrement;
            D2 += kStirIncrement;
        }
        tank.step(h, D1, D2);
        t += h;

        if (!sealed && t > opt.sample_t0 + 1e-12 && t <= opt.sample_t1 + 1e-12) {
            double m1 = 0.0, m2 = 0.0;
            tank.sample_step(kUpperBox, opt.sample_flow, h, m1, m2);
            snap.mass_upper_window_coarse += m1;
            snap.mass_upper_window_fine += m2;
        }
        if (!sealed && t >= opt.sample_t1 - 1e-9) {
            snap.upper_at_close = tank.measure(kUpperBox);
            snap.upper_close_time = t;
            sealed = true;
        }

        maybe_probe(g090, 0.9, snap.opt_upper_090, snap.probe_c1_upper_090,
                    snap.probe_c2_upper_090, 0.5, 0.8);
        maybe_probe(g130u, 1.3, snap.opt_upper_130, snap.probe_c1_upper_130,
                    snap.probe_c2_upper_130, 0.5, 0.8);
        maybe_probe(g130l, 1.3, snap.opt_lower_130, snap.probe_c1_lower_130,
                    snap.probe_c2_lower_130, 0.5, 0.1);
    }
    if (!sealed) {
        snap.upper_at_close = tank.measure(kUpperBox);
        snap.upper_close_time = t;
    }
    return snap;
}

SpeciesSummary summarise(const Tank& tank, const FieldState& f) {
    SpeciesSummary s;
    s.fed = f.fed;
    s.water = f.water(tank.grid());
    s.captured = f.captured_total();
    s.sampled = f.sampled;
    s.resuspended = f.resuspended;
    s.closure_error = tank.accounted(f) - f.fed;
    s.closure_relative =
        (f.fed > 0.0) ? std::abs(s.closure_error) / f.fed : 0.0;
    double lo = 1e300, hi = -1e300, sum = 0.0;
    for (double v : f.c) {
        lo = std::min(lo, v);
        hi = std::max(hi, v);
        sum += v;
    }
    s.cmin = lo;
    s.cmax = hi;
    s.cmean = f.c.empty() ? 0.0 : sum / static_cast<double>(f.c.size());
    return s;
}

PlanRun run_plan(const Candidate& cand, char plan, const Grid& grid,
                 double horizon, const Scenario& scenario, double rate,
                 bool use_resuspension) {
    (void)scenario;
    Tank tank(grid, {kCoarseSpeed, cand.D1, kCoarseCapture},
              {kFineSpeed, cand.D2, kFineCapture});
    tank.feed(kFeed, kFeedCoarse, kFeedFine);

    TimelineOptions opt;
    opt.stirring = (plan == 'B');
    opt.resuspension = use_resuspension;
    opt.resuspend_rate = rate;
    opt.end_time = (plan == 'B') ? 1.4 : 2.0;

    double t = 0.0;
    ProbeSnapshot snap = advance(tank, t, opt.end_time, opt, cand.D1, cand.D2);

    PlanRun run;
    run.candidate = cand.id;
    run.plan = plan;
    run.end_time = t;
    run.remaining_window = std::max(0.0, horizon - t);
    run.old_box = snap.upper_at_close;
    run.old_box_close_time = snap.upper_close_time;
    run.old_sampled_mass1 = snap.mass_upper_window_coarse;
    run.old_sampled_mass2 = snap.mass_upper_window_fine;
    run.next_box = tank.measure(kLowerBox);
    run.next_box_time = t;
    run.next_frac1 = tank.coarse().fed > 0.0
                         ? run.next_box.mass1 / tank.coarse().fed
                         : 0.0;
    run.next_frac2 =
        tank.fine().fed > 0.0 ? run.next_box.mass2 / tank.fine().fed : 0.0;
    // Carryover relative to the previous batch's fed mass.  The protocol's
    // residual numbers are read as fractions of the fed batch, which is the
    // only reading under which they discriminate between plans.
    run.carryover1 = run.next_frac1;
    run.carryover2 = run.next_frac2;
    run.old_box_disturbed = (plan == 'B');  // stirring covers [1,1.4] ∩ [1,1.2]
    const double old_sum = run.old_box.avg1 + run.old_box.avg2;
    run.old_coarse_fraction =
        old_sum > 0.0 ? run.old_box.avg1 / old_sum : 0.0;
    run.bottom_band = tank.measure(Box{0.0, 1.0, 0.0, 0.2});
    run.surface_band = tank.measure(Box{0.0, 1.0, 0.8, 1.0});
    run.opt_upper_090 = snap.opt_upper_090;
    run.opt_upper_130 = snap.opt_upper_130;
    run.opt_lower_130 = snap.opt_lower_130;
    run.probe_c1_upper_090 = snap.probe_c1_upper_090;
    run.probe_c2_upper_090 = snap.probe_c2_upper_090;
    run.probe_c1_upper_130 = snap.probe_c1_upper_130;
    run.probe_c2_upper_130 = snap.probe_c2_upper_130;
    run.probe_c1_lower_130 = snap.probe_c1_lower_130;
    run.probe_c2_lower_130 = snap.probe_c2_lower_130;
    run.coarse = summarise(tank, tank.coarse());
    run.fine = summarise(tank, tank.fine());
    return run;
}

void fill_check(OpticalCheck& check, double t, double x, double y, double lo,
                double hi, bool repeat, bool recorded, bool bottom,
                const std::vector<PlanRun>& runs) {
    check.t = t;
    check.x = x;
    check.y = y;
    check.lo = lo;
    check.hi = hi;
    check.repeat = repeat;
    check.recorded = recorded;

    const double w1 = 0.6, w2 = 0.9;
    for (const auto& run : runs) {
        double value = NAN, c1 = NAN, c2 = NAN;
        if (std::abs(t - 0.9) < 1e-6) {
            value = run.opt_upper_090;
            c1 = run.probe_c1_upper_090;
            c2 = run.probe_c2_upper_090;
        } else if (bottom) {
            value = run.opt_lower_130;
            c1 = run.probe_c1_lower_130;
            c2 = run.probe_c2_lower_130;
        } else {
            value = run.opt_upper_130;
            c1 = run.probe_c1_upper_130;
            c2 = run.probe_c2_upper_130;
        }
        OpticalCheck::Prediction p;
        p.candidate = run.candidate;
        p.plan = run.plan;
        p.optical = value;
        p.compatible = (value >= lo - 1e-12 && value <= hi + 1e-12);
        check.predictions.push_back(p);
        if (p.compatible) {
            if (run.plan == 'A')
                check.compatible_A.push_back(run.candidate);
            else
                check.compatible_B.push_back(run.candidate);
        }

        OpticalCheck::Bounds b;
        b.candidate = run.candidate;
        b.plan = run.plan;
        const double c1lo = (lo - w2 * c2) / w1;
        const double c1hi = (hi - w2 * c2) / w1;
        b.c1 = make_interval(std::max(0.0, c1lo), std::max(0.0, c1hi));
        const double c2lo = (lo - w1 * c1) / w2;
        const double c2hi = (hi - w1 * c1) / w2;
        b.c2 = make_interval(std::max(0.0, c2lo), std::max(0.0, c2hi));
        check.bounds.push_back(b);
    }
    // The union set is what stays compatible under at least one plan.
    for (int c : check.compatible_A) check.compatible.push_back(c);
    for (int c : check.compatible_B)
        if (std::find(check.compatible.begin(), check.compatible.end(), c) ==
            check.compatible.end())
            check.compatible.push_back(c);
}

}  // namespace

std::vector<Candidate> default_candidates() {
    return {
        {0, 0.012, 0.018, "D1=0.012,D2=0.018"},
        {1, 0.012, 0.030, "D1=0.012,D2=0.030"},
        {2, 0.020, 0.018, "D1=0.020,D2=0.018"},
        {3, 0.020, 0.030, "D1=0.020,D2=0.030"},
    };
}

ScenarioAnalysis analyse_scenario(const Scenario& scenario, const Grid& grid,
                                  double horizon, int threads) {
    ScenarioAnalysis analysis;
    analysis.scenario = scenario.name;
    analysis.candidates = default_candidates();

    const bool has_resuspension = !scenario.resuspends.empty();
    analysis.has_resuspension = has_resuspension;
    double rate_nominal = 0.0, rate_lo = 0.0, rate_hi = 0.0;
    if (has_resuspension) {
        const auto& r = scenario.resuspends.front();
        rate_nominal = r.nominal_rate;
        rate_lo = r.lo_rate;
        rate_hi = r.hi_rate;
    }
    analysis.rate_lo = rate_lo;
    analysis.rate_nominal = rate_nominal;
    analysis.rate_hi = rate_hi;

    std::vector<std::pair<int, char>> jobs;
    for (const auto& c : analysis.candidates) {
        jobs.emplace_back(c.id, 'A');
        jobs.emplace_back(c.id, 'B');
    }
    std::vector<PlanRun> results(jobs.size());
    const int workers =
        std::max(1, std::min<int>(threads, static_cast<int>(jobs.size())));
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> pool;
    for (int w = 0; w < workers; ++w) {
        pool.emplace_back([&]() {
            for (;;) {
                const std::size_t idx = next.fetch_add(1);
                if (idx >= jobs.size()) break;
                const Candidate& cand =
                    analysis.candidates[static_cast<std::size_t>(jobs[idx].first)];
                results[idx] = run_plan(cand, jobs[idx].second, grid, horizon,
                                        scenario, rate_nominal, has_resuspension);
            }
        });
    }
    for (auto& th : pool) th.join();
    analysis.runs = std::move(results);

    // Optical records.
    double lo090 = 0.002, hi090 = 0.14;
    double lo130 = 0.002, hi130 = 0.22;
    bool have090 = false, have130 = false;
    for (const auto& o : scenario.opticals) {
        if (!o.repeat && std::abs(o.t - 0.9) < 1e-6) {
            lo090 = o.lo;
            hi090 = o.hi;
            have090 = true;
        }
        if (o.repeat && std::abs(o.t - 1.3) < 1e-6) {
            lo130 = o.lo;
            hi130 = o.hi;
            have130 = true;
        }
    }
    fill_check(analysis.upper_090, 0.9, 0.5, 0.8, lo090, hi090, false, have090,
               false, analysis.runs);
    fill_check(analysis.upper_130, 1.3, 0.5, 0.8, lo130, hi130, have130, have130,
               false, analysis.runs);
    fill_check(analysis.lower_130, 1.3, 0.5, 0.1, lo130, hi130, have130, have130,
               true, analysis.runs);

    for (const auto& run : analysis.runs) {
        ScenarioAnalysis::CleanVerdict v;
        v.candidate = run.candidate;
        v.plan = run.plan;
        v.coarse_mean = run.next_box.avg1;
        v.fine_mean = run.next_box.avg2;
        v.carryover1 = run.carryover1;
        v.carryover2 = run.carryover2;
        v.coarse_mass = run.next_box.mass1;
        v.fine_mass = run.next_box.mass2;
        // Reading 1: the limit bounds the next-box region-mean concentration.
        v.clean_by_concentration = (v.coarse_mean <= analysis.coarse_limit &&
                                    v.fine_mean <= analysis.fine_limit);
        // Reading 2: the limit bounds carryover as a fraction of the previous
        // batch's fed mass.
        v.clean_by_fraction = (v.carryover1 <= analysis.coarse_limit &&
                               v.carryover2 <= analysis.fine_limit);
        analysis.verdicts.push_back(v);
        if (run.plan == 'A') {
            if (v.clean_by_concentration)
                analysis.clean_set_A.push_back(v.candidate);
            if (v.clean_by_fraction)
                analysis.clean_frac_set_A.push_back(v.candidate);
        } else {
            if (v.clean_by_concentration)
                analysis.clean_set_B.push_back(v.candidate);
            if (v.clean_by_fraction)
                analysis.clean_frac_set_B.push_back(v.candidate);
        }
    }

    // Rate sensitivity: re-run at the interval endpoints (plan B is the one
    // that carries the next batch).  This keeps the conclusion a set, because
    // the rate interval yields a range of next-box contamination.
    if (has_resuspension) {
        for (const auto& cand : analysis.candidates) {
            for (double rate : {rate_lo, rate_hi}) {
                if (rate == rate_nominal) continue;
                const PlanRun r =
                    run_plan(cand, 'B', grid, horizon, scenario, rate, true);
                RatePoint p;
                p.plan = 'B';
                p.candidate = cand.id;
                p.rate = rate;
                p.next_c1 = r.next_box.avg1;
                p.next_c2 = r.next_box.avg2;
                p.next_m1 = r.next_box.mass1;
                p.next_m2 = r.next_box.mass2;
                p.captured1 = r.coarse.captured;
                analysis.rate_sensitivity.push_back(p);
            }
        }
    }
    return analysis;
}

const PlanRun* find_run(const ScenarioAnalysis& a, int candidate, char plan) {
    for (const auto& r : a.runs)
        if (r.candidate == candidate && r.plan == plan) return &r;
    return nullptr;
}

// ---- reference verification -------------------------------------------------

std::vector<ReferenceRow> load_reference_csv(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::string line;
    if (!std::getline(in, line) || line != "a,d,t,x,y,reference")
        throw std::runtime_error("unexpected reference header in " + path);
    std::vector<ReferenceRow> rows;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream record(line);
        ReferenceRow r;
        if (!(record >> r.a >> r.d >> r.t >> r.x >> r.y >> r.reference))
            throw std::runtime_error("bad reference row in " + path);
        rows.push_back(r);
    }
    return rows;
}

namespace {

void seed_reference(Tank& tank, const Grid& g, double a, double d) {
    const double pi = std::acos(-1.0);
    std::vector<double> c(g.cells());
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) {
            const double y = g.y_center(j);
            c[g.index(i, j)] =
                a * std::exp(-0.15 * y / (2 * d)) * std::sin(pi * y);
        }
    tank.set_initial(c, std::vector<double>(g.cells(), 0.0));
}

double max_error_at(const Tank& tank, const std::vector<ReferenceRow>& rows,
                    double a, double d, double t, int band = -1) {
    double err = 0.0;
    for (const auto& r : rows) {
        if (std::abs(r.a - a) > 1e-9 || std::abs(r.d - d) > 1e-9 ||
            std::abs(r.t - t) > 1e-9)
            continue;
        if (band >= 0) {
            const int which =
                (r.y < 1.0 / 3.0) ? 0 : (r.y < 2.0 / 3.0 ? 1 : 2);
            if (which != band) continue;
        }
        const double value = (r.y <= 0.0 || r.y >= 1.0)
                                 ? 0.0
                                 : tank.point_coarse(r.x, r.y);
        err = std::max(err, std::abs(value - r.reference));
    }
    return err;
}

}  // namespace

ReferenceReport verify_reference(const std::string& csv_path,
                                 const Grid& production) {
    const auto rows = load_reference_csv(csv_path);
    if (rows.empty()) throw std::runtime_error("empty reference");
    ReferenceReport report;
    report.a = rows.front().a;
    report.d = rows.front().d;
    report.t = rows.front().t;
    report.points = static_cast<int>(rows.size());

    const int steps = 2000;

    {
        Tank tank(production, {0.15, report.d, 0.0}, {0.0, 1.0, 0.0},
                  VerticalBoundary::DirichletZero);
        seed_reference(tank, production, report.a, report.d);
        for (int k = 0; k < steps; ++k)
            tank.step(report.t / steps, report.d, 0.0);
        report.production_max_error =
            max_error_at(tank, rows, report.a, report.d, report.t);
        for (int b = 0; b < 3; ++b)
            report.band_error[b] =
                max_error_at(tank, rows, report.a, report.d, report.t, b);
    }

    auto tier = [&](int nx, int ny) {
        Grid g(nx, ny);
        Tank tank(g, {0.15, report.d, 0.0}, {0.0, 1.0, 0.0},
                  VerticalBoundary::DirichletZero);
        seed_reference(tank, g, report.a, report.d);
        for (int k = 0; k < steps; ++k)
            tank.step(report.t / steps, report.d, 0.0);
        return ReferenceTier{
            nx, ny, steps,
            max_error_at(tank, rows, report.a, report.d, report.t)};
    };
    report.tiers.push_back(tier(112, 64));
    report.tiers.push_back(tier(production.nx, production.ny));
    report.tiers.push_back(tier(448, 256));

    return report;
}

}  // namespace column
