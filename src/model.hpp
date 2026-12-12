#pragma once
// Scenario runner and inter-batch "residual judgment" analysis.
//
// Two operating plans are compared on the same 224x128 grid, for the two
// particle species and the four finite diffusivity candidates:
//
//   Plan A ("early box"): sample and seal the upper box over [1,1.2]; then
//           wait with the base diffusivity until the lower box is read at
//           t=2.  No stirring.
//   Plan B ("delay + stir"): raise the diffusivity by 0.015 over [1,1.4]
//           (mild stirring) and read the lower box at t=1.4.
//
// Both plans run the same upper-box sampling program.  A sealed box keeps its
// own timestamp and particle-size class; the later retest and the next box are
// stored as separate records and never overwrite it.
//
// A single extra optical measurement may be placed at the upper position or
// near the bottom, not both.  The analysis evaluates both positions at t=1.3
// and reports which conclusions survive under each plan.
//
// Conclusions are kept as sets.  A saturated optical reading yields only a
// credible interval; because the probe sensitivities (0.6 vs 0.9) differ, one
// reading cannot separate the species.  Per candidate we form the feasible
// per-species bounds from the response interval and keep the union over
// surviving candidates rather than collapsing to one "clean" number.  The
// resuspension rate is similarly carried as an interval, and the next-box
// contamination is reported as a range over that interval.

#include "scenario.hpp"
#include "settling.hpp"

#include <string>
#include <vector>

namespace column {

struct Candidate {
    int id = 0;
    double D1 = 0.0;  // coarse diffusivity
    double D2 = 0.0;  // fine diffusivity
    std::string label;
};

std::vector<Candidate> default_candidates();

struct SpeciesSummary {
    double fed = 0.0;
    double water = 0.0;
    double captured = 0.0;        // bottom reservoir (bottom capture)
    double sampled = 0.0;
    double resuspended = 0.0;
    double closure_error = 0.0;
    double closure_relative = 0.0;
    double cmin = 0.0, cmax = 0.0, cmean = 0.0;
};

struct PlanRun {
    int candidate = 0;
    char plan = 'A';
    double end_time = 0.0;
    double remaining_window = 0.0;

    // Old (upper) box, sealed at old_box_close_time.  Its identity is fixed:
    // time and species class are not overwritten by later sampling.
    RegionStats old_box;
    double old_box_close_time = 1.2;
    double old_sampled_mass1 = 0.0;
    double old_sampled_mass2 = 0.0;
    double old_sampled_volume = 0.0;
    // True when the mild stirring of plan B overlaps this box's sampling
    // window, so the sealed sample was drawn from a disturbed field.  The
    // sample cannot be replaced, so this marks reduced usability.
    bool old_box_disturbed = false;
    // Particle-size class validity: the protocol requires the old box to hold
    // the coarse+fines of the first batch.  Both are present in both plans,
    // but we expose the coarse fraction as a check.
    double old_coarse_fraction = 0.0;

    // Next (lower) box at the plan's end.
    RegionStats next_box;
    double next_box_time = 0.0;
    double next_frac1 = 0.0;  // next-box mass / fed mass, species 1
    double next_frac2 = 0.0;

    // Carryover as a fraction of the *previous batch's fed mass*.  This is
    // the quantity the residual limits are applied to: a new batch is
    // "clean" when the material carried over from the previous batch stays
    // below the stated fraction, even though the raw concentration in a
    // small box is always tiny.
    double carryover1 = 0.0;
    double carryover2 = 0.0;

    // Bottom and surface band means (region concentration).
    RegionStats bottom_band;   // y in [0,0.2]
    RegionStats surface_band;  // y in [0.8,1.0]

    double opt_upper_090 = 0.0;
    double opt_upper_130 = 0.0;
    double opt_lower_130 = 0.0;
    double probe_c1_upper_090 = 0.0, probe_c2_upper_090 = 0.0;
    double probe_c1_upper_130 = 0.0, probe_c2_upper_130 = 0.0;
    double probe_c1_lower_130 = 0.0, probe_c2_lower_130 = 0.0;

    SpeciesSummary coarse;
    SpeciesSummary fine;
};

struct OpticalCheck {
    double t = 0.0, x = 0.0, y = 0.0;
    double lo = 0.0, hi = 0.0;
    bool repeat = false;
    bool recorded = false;  // whether the scenario actually recorded this one

    struct Prediction {
        int candidate = 0;
        char plan = 'A';
        double optical = 0.0;
        bool compatible = false;
    };
    std::vector<Prediction> predictions;

    struct Bounds {
        int candidate = 0;
        char plan = 'A';
        Interval c1;
        Interval c2;
    };
    std::vector<Bounds> bounds;

    // Compatible candidates under each plan (the probe value at t=1.3 differs
    // between plans because plan B is still stirring there).
    std::vector<int> compatible;
    std::vector<int> compatible_A;
    std::vector<int> compatible_B;
};

// Effect of the resuspension-rate interval on the next box (boundary case).
struct RatePoint {
    char plan = 'A';
    int candidate = 0;
    double rate = 0.0;
    double next_c1 = 0.0, next_c2 = 0.0;
    double next_m1 = 0.0, next_m2 = 0.0;
    double captured1 = 0.0;
};

struct ScenarioAnalysis {
    std::string scenario;
    std::vector<Candidate> candidates;
    std::vector<PlanRun> runs;

    OpticalCheck upper_090;
    OpticalCheck upper_130;
    OpticalCheck lower_130;

    double coarse_limit = 0.001;  // next-box mean concentration threshold
    double fine_limit = 0.002;

    bool has_resuspension = false;
    double rate_lo = 0.0, rate_nominal = 0.0, rate_hi = 0.0;
    std::vector<RatePoint> rate_sensitivity;

    struct CleanVerdict {
        int candidate = 0;
        char plan = 'A';
        double coarse_mean = 0.0;  // next-box region-mean concentration
        double fine_mean = 0.0;
        double carryover1 = 0.0;  // next-box mass / previous fed coarse
        double carryover2 = 0.0;
        double coarse_mass = 0.0;  // next-box absolute mass
        double fine_mass = 0.0;
        // The protocol states the limit as an "amount" without pinning the
        // unit.  Two readings are compatible with the text, so both are kept:
        //   * concentration: compare the next-box mean concentration;
        //   * fraction: compare the carryover as a fraction of the previous
        //     batch's fed mass.
        // (The absolute-mass reading is reported too but is met by both plans
        // and therefore cannot discriminate; it is noted separately.)
        bool clean_by_concentration = false;
        bool clean_by_fraction = false;
    };
    std::vector<CleanVerdict> verdicts;
    std::vector<int> clean_set_A;  // concentration reading
    std::vector<int> clean_set_B;
    std::vector<int> clean_frac_set_A;  // fraction reading
    std::vector<int> clean_frac_set_B;
};

ScenarioAnalysis analyse_scenario(const Scenario& scenario, const Grid& grid,
                                  double horizon = 2.0, int threads = 2);

const PlanRun* find_run(const ScenarioAnalysis& a, int candidate, char plan);

// ---- reference verification -------------------------------------------------

struct ReferenceRow {
    double a = 0, d = 0, t = 0, x = 0, y = 0, reference = 0;
};

std::vector<ReferenceRow> load_reference_csv(const std::string& path);

struct ReferenceTier {
    int nx = 0, ny = 0;
    int steps = 0;
    double max_error = 0.0;
};

struct ReferenceReport {
    double a = 0.0, d = 0.0, t = 0.0;
    int points = 0;
    double production_max_error = 0.0;
    double band_error[3] = {0.0, 0.0, 0.0};  // bottom/middle/top of production
    std::vector<ReferenceTier> tiers;        // coarse, production, refined
};

ReferenceReport verify_reference(const std::string& csv_path,
                                 const Grid& production = Grid(224, 128));

}  // namespace column
