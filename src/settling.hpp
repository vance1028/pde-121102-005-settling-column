#pragma once
// Two-species settling / diffusion engine for the demonstration tank.
//
// Model (see docs/MODEL.md and protocol.md):
//
//   dc/dt = div(D grad c) + s dc/dy          y measured upward from the base
//
//   * all four walls have zero diffusive flux;
//   * the free surface is closed (nothing enters from above; the top cell
//     simply settles into the cell below);
//   * at the base the settling flux s*c is split: a fraction beta is captured
//     into a bottom reservoir, the remaining (1-beta) is reflected;
//   * an optional resuspension event releases a fraction rate k of the
//     currently captured coarse material back into a small bottom patch;
//   * samples withdraw a volume flow Q from a small box, replacing it with
//     clear water (proportional removal from every covered cell).
//
// The advective part is a conservative first-order upwind flux in y; the
// diffusive part is backward-Euler ADI (x then y) with no-flux sweeps.  Both
// parts are in flux form, so
//     water mass + captured mass + sampled mass == fed mass
// to round-off.  The resuspension event only moves mass between the captured
// reservoir and the water.
//
// A Dirichlet variant of the vertical boundary (zero at both ends) is used
// only by the reference verification; the business scenarios always use the
// capture/closed boundaries above.

#include "numeric.hpp"

#include <string>
#include <vector>

namespace column {

struct Box {
    double x0 = 0.0;
    double x1 = 0.0;
    double y0 = 0.0;
    double y1 = 0.0;

    static Box centered(double cx, double cy, double width, double height) {
        return {cx - 0.5 * width, cx + 0.5 * width, cy - 0.5 * height,
                cy + 0.5 * height};
    }
    double area() const { return (x1 - x0) * (y1 - y0); }
};

struct SpeciesModel {
    double s = 0.0;     // settling speed, downward (positive)
    double D = 0.0;     // diffusivity used for this run
    double beta = 0.0;  // captured fraction of the settling flux at the base
};

enum class VerticalBoundary {
    CaptureBase,    // business scenario: capture beta, reflect the rest
    DirichletZero,  // reference experiment: c = 0 at both ends
};

struct Region {
    std::vector<std::size_t> cells;
    double area = 0.0;  // covered cell area (midpoint rule)
};

Region region_cells(const Grid& g, const Box& box);

class DiffusionSolver {
public:
    explicit DiffusionSolver(const Grid& g);

    // Backward-Euler ADI.  `dirichlet_y` is used only for the reference run.
    void apply(std::vector<double>& field, double D, double dt,
               bool dirichlet_y);

private:
    void ensure(double D, double dt, bool dirichlet_y);

    Grid g_;
    double cached_D_ = -1.0;
    double cached_dt_ = -1.0;
    bool cached_dirichlet_ = false;
    TridiagonalFactor xfac_;
    TridiagonalFactor yfac_;
    std::vector<double> xin_, xout_;
    std::vector<double> yin_, yout_;
};

struct FieldState {
    std::vector<double> c;         // concentration field, nx*ny
    std::vector<double> captured;  // captured mass per x cell (mass per depth)
    double sampled = 0.0;          // mass withdrawn by samples
    double fed = 0.0;              // mass introduced (feed or initial state)
    double resuspended = 0.0;      // cumulative captured -> water transfer

    FieldState() = default;
    explicit FieldState(const Grid& g)
        : c(g.cells(), 0.0), captured(static_cast<std::size_t>(g.nx), 0.0) {}

    double water(const Grid& g) const;
    double captured_total() const;
};

struct RegionStats {
    double avg1 = 0.0;
    double avg2 = 0.0;
    double mass1 = 0.0;
    double mass2 = 0.0;
    double optical() const { return 0.6 * avg1 + 0.9 * avg2; }
};

class Tank {
public:
    Tank(const Grid& grid, SpeciesModel coarse, SpeciesModel fine,
         VerticalBoundary boundary = VerticalBoundary::CaptureBase);

    const Grid& grid() const { return g_; }
    VerticalBoundary boundary() const { return boundary_; }

    // t=0 feed block.  The stated masses (concentration * continuous block
    // area) are distributed uniformly over the covered cells, so the fed
    // mass is exactly the protocol's block-area mass.
    void feed(const Box& box, double concentration_coarse,
              double concentration_fine);

    // Reference initial state: fields are copied and become the fed mass.
    void set_initial(const std::vector<double>& coarse,
                     const std::vector<double>& fine);

    // Release a fraction (0..1) of the captured coarse reservoir, in
    // proportion to its spatial distribution.  Returns the released mass.
    double release_captured_coarse(double fraction);
    void inject_coarse(const Box& box, double mass);

    // One sampling sub-step: withdraw Q*dt volume from the box, replace with
    // clear water.  Removed mass is added to sampled and returned.
    void sample_step(const Box& box, double flow, double dt, double& out_mass1,
                     double& out_mass2);

    // Advance both species by dt.  D1/D2 may include the stirring increment.
    void step(double dt, double D1, double D2);

    RegionStats measure(const Box& box) const;
    double point_coarse(double x, double y) const;
    double point_fine(double x, double y) const;
    double point_optical(double x, double y) const;

    const FieldState& coarse() const { return f1_; }
    const FieldState& fine() const { return f2_; }
    FieldState& coarse() { return f1_; }
    FieldState& fine() { return f2_; }

    double accounted(const FieldState& f) const;
    double mass_error(const FieldState& f) const;

private:
    Grid g_;
    SpeciesModel sp1_;
    SpeciesModel sp2_;
    VerticalBoundary boundary_;
    FieldState f1_;
    FieldState f2_;
    DiffusionSolver diff1_;
    DiffusionSolver diff2_;
    std::vector<double> scratch_;

    void advect(FieldState& f, const SpeciesModel& sp, double dt);
};

RegionStats measure_region(const Tank& tank, const Box& box);
RegionStats band_stats(const Tank& tank, double y0, double y1);

}  // namespace column
