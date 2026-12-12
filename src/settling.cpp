#include "settling.hpp"

#include <algorithm>
#include <cmath>

namespace column {

namespace {

// Cells whose centre lies inside the box.  Every region operation uses the
// same set, so feeding, sampling and measurement see the same geometry.
void collect_cells(const Grid& g, const Box& box, std::vector<std::size_t>& out,
                   double& area) {
    out.clear();
    area = 0.0;
    const int i0 = std::max(0, static_cast<int>(std::floor(box.x0 / g.hx)));
    const int i1 =
        std::min(g.nx - 1, static_cast<int>(std::ceil(box.x1 / g.hx)) - 1);
    const int j0 = std::max(0, static_cast<int>(std::floor(box.y0 / g.hy)));
    const int j1 =
        std::min(g.ny - 1, static_cast<int>(std::ceil(box.y1 / g.hy)) - 1);
    for (int j = j0; j <= j1; ++j)
        for (int i = i0; i <= i1; ++i) {
            const double xc = g.x_center(i);
            const double yc = g.y_center(j);
            if (xc < box.x0 || xc > box.x1 || yc < box.y0 || yc > box.y1)
                continue;
            out.push_back(g.index(i, j));
            area += g.cell_area();
        }
}

}  // namespace

Region region_cells(const Grid& g, const Box& box) {
    Region r;
    collect_cells(g, box, r.cells, r.area);
    return r;
}

double FieldState::water(const Grid& g) const {
    double total = 0.0;
    for (double v : c) total += v;
    return total * g.cell_area();
}

double FieldState::captured_total() const {
    double total = 0.0;
    for (double v : captured) total += v;
    return total;
}

DiffusionSolver::DiffusionSolver(const Grid& g) : g_(g) {}

void DiffusionSolver::ensure(double D, double dt, bool dirichlet_y) {
    if (D == cached_D_ && dt == cached_dt_ && dirichlet_y == cached_dirichlet_)
        return;
    cached_D_ = D;
    cached_dt_ = dt;
    cached_dirichlet_ = dirichlet_y;

    // Dimensionally split backward Euler over the full step dt.  Each
    // directional sweep solves (I - dt D L_dir) u* = u^in, so a field that
    // varies only in one direction gets a full backward-Euler step in that
    // direction (not half).  Splitting introduces an O(dt) error, which the
    // driver keeps small by taking modest steps.
    const double alphax = D * dt / (g_.hx * g_.hx);
    const double alphay = D * dt / (g_.hy * g_.hy);

    std::vector<double> lo(g_.nx, 0.0), di(g_.nx, 0.0), up(g_.nx, 0.0);
    for (int i = 0; i < g_.nx; ++i) {
        lo[i] = (i > 0) ? -alphax : 0.0;
        up[i] = (i + 1 < g_.nx) ? -alphax : 0.0;
        di[i] = 1.0 + 2.0 * alphax;
        if (i == 0) di[i] -= alphax;
        if (i + 1 == g_.nx) di[i] -= alphax;
    }
    xfac_.factor(lo, di, up);

    lo.assign(g_.ny, 0.0);
    di.assign(g_.ny, 0.0);
    up.assign(g_.ny, 0.0);
    for (int j = 0; j < g_.ny; ++j) {
        lo[j] = (j > 0) ? -alphay : 0.0;
        up[j] = (j + 1 < g_.ny) ? -alphay : 0.0;
        di[j] = 1.0 + 2.0 * alphay;
        if (dirichlet_y) {
            // Wall at the physical face, half a cell outside the first
            // centre.  A ghost value c_ghost = -c_0 enforces c(wall)=0 by
            // linear interpolation, turning the wall row into
            //   (1 + 3 alpha) c_0 - alpha c_1 = rhs.
            if (j == 0) {
                lo[j] = 0.0;
                di[j] = 1.0 + 3.0 * alphay;
            }
            if (j + 1 == g_.ny) {
                up[j] = 0.0;
                di[j] = 1.0 + 3.0 * alphay;
            }
        } else {
            if (j == 0) di[j] -= alphay;
            if (j + 1 == g_.ny) di[j] -= alphay;
        }
    }
    yfac_.factor(lo, di, up);

    xin_.assign(g_.nx, 0.0);
    xout_.assign(g_.nx, 0.0);
    yin_.assign(g_.ny, 0.0);
    yout_.assign(g_.ny, 0.0);
}

void DiffusionSolver::apply(std::vector<double>& field, double D, double dt,
                            bool dirichlet_y) {
    if (D == 0.0 || dt == 0.0) return;
    if (field.size() != g_.cells()) throw std::invalid_argument("field size");
    ensure(D, dt, dirichlet_y);

    for (int j = 0; j < g_.ny; ++j) {
        const std::size_t base = g_.index(0, j);
        for (int i = 0; i < g_.nx; ++i) xin_[i] = field[base + i];
        xfac_.solve(xin_.data(), xout_.data());
        for (int i = 0; i < g_.nx; ++i) field[base + i] = xout_[i];
    }
    for (int i = 0; i < g_.nx; ++i) {
        for (int j = 0; j < g_.ny; ++j) yin_[j] = field[g_.index(i, j)];
        yfac_.solve(yin_.data(), yout_.data());
        for (int j = 0; j < g_.ny; ++j) field[g_.index(i, j)] = yout_[j];
    }
    // No post-hoc zeroing: the ghost-row construction in `ensure` already
    // enforces c=0 at the physical faces for the Dirichlet variant.  The
    // first and last cell centres sit half a cell inside the tank and carry
    // genuine (non-zero) values.
}

Tank::Tank(const Grid& grid, SpeciesModel coarse, SpeciesModel fine,
           VerticalBoundary boundary)
    : g_(grid),
      sp1_(coarse),
      sp2_(fine),
      boundary_(boundary),
      f1_(grid),
      f2_(grid),
      diff1_(grid),
      diff2_(grid),
      scratch_(grid.cells(), 0.0) {}

void Tank::feed(const Box& box, double concentration_coarse,
                double concentration_fine) {
    const Region r = region_cells(g_, box);
    if (r.cells.empty()) throw std::runtime_error("feed box covers no cells");
    // The protocol defines the feed mass by the continuous block area.  Place
    // exactly that mass on the covered cells (mass / covered volume per
    // cell), so `fed` and the material on the grid agree to round-off.  This
    // matters for the <0.3% mass-closure requirement: using the raw
    // concentration per cell would introduce an O(covered-block mismatch)
    // offset.
    const double volume = box.area();
    const double placed_volume =
        static_cast<double>(r.cells.size()) * g_.cell_area();
    const double per1 = concentration_coarse * volume / placed_volume;
    const double per2 = concentration_fine * volume / placed_volume;
    for (std::size_t k : r.cells) {
        f1_.c[k] += per1;
        f2_.c[k] += per2;
    }
    f1_.fed += concentration_coarse * volume;
    f2_.fed += concentration_fine * volume;
}

void Tank::set_initial(const std::vector<double>& coarse,
                       const std::vector<double>& fine) {
    if (coarse.size() != g_.cells() || fine.size() != g_.cells())
        throw std::invalid_argument("initial field size");
    f1_.c = coarse;
    f2_.c = fine;
    f1_.fed = f1_.water(g_);
    f2_.fed = f2_.water(g_);
}

double Tank::release_captured_coarse(double fraction) {
    const double total = f1_.captured_total();
    const double requested = clamp01(fraction) * total;
    if (requested <= 0.0 || total <= 0.0) return 0.0;
    const double factor = requested / total;
    double released = 0.0;
    for (double& m : f1_.captured) {
        const double take = m * factor;
        m -= take;
        released += take;
    }
    f1_.resuspended += released;
    return released;
}

void Tank::inject_coarse(const Box& box, double mass) {
    if (mass <= 0.0) return;
    const Region r = region_cells(g_, box);
    if (r.cells.empty())
        throw std::runtime_error("resuspension box covers no cells");
    const double per_cell = mass / r.area;
    for (std::size_t k : r.cells) f1_.c[k] += per_cell;
}

void Tank::sample_step(const Box& box, double flow, double dt,
                       double& out_mass1, double& out_mass2) {
    const Region r = region_cells(g_, box);
    if (r.cells.empty() || r.area <= 0.0) {
        out_mass1 = out_mass2 = 0.0;
        return;
    }
    const double vol = flow * dt;
    if (vol <= 0.0) {
        out_mass1 = out_mass2 = 0.0;
        return;
    }
    // Uniform relative withdrawal: a fraction min(1, vol/area) of every
    // covered cell leaves and is replaced by clear water.
    const double frac = std::min(1.0, vol / r.area);
    const double kept = 1.0 - frac;
    double m1 = 0.0, m2 = 0.0;
    for (std::size_t k : r.cells) {
        m1 += f1_.c[k] * (1.0 - kept) * g_.cell_area();
        m2 += f2_.c[k] * (1.0 - kept) * g_.cell_area();
        f1_.c[k] *= kept;
        f2_.c[k] *= kept;
    }
    f1_.sampled += m1;
    f2_.sampled += m2;
    out_mass1 = m1;
    out_mass2 = m2;
}

void Tank::advect(FieldState& f, const SpeciesModel& sp, double dt) {
    if (sp.s == 0.0 || dt == 0.0) return;
    const int nx = g_.nx, ny = g_.ny;
    std::vector<double>& c = f.c;
    scratch_.assign(c.size(), 0.0);
    const double cfl = sp.s * dt / g_.hy;

    // Second-order upwind (MUSCL) in y with a minmod limiter, flux form.
    // Material moves downward, so the flux leaving cell j crosses its lower
    // face (between cells j-1 and j) and arrives in cell j-1.  The face value
    // is reconstructed from the upstream cell j:
    //     c_face = c_j - 0.5 * slope_j
    // with slope_j = minmod(c_j - c_{j-1}, c_{j+1} - c_j).  The scheme is
    // conservative and does not create new extrema in smooth regions.
    auto minmod = [](double a, double b) {
        if (a * b <= 0.0) return 0.0;
        return (std::abs(a) < std::abs(b)) ? a : b;
    };

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t k = g_.index(i, j);
            const double cj = c[k];
            double face;
            if (j == 0) {
                // At the floor.  A Dirichlet wall (reference experiment) has
                // c = 0 exactly on the face, so no advective flux leaves.
                // The capture model instead sees the settling flux built
                // from the near-bed cell, with no downstream ghost slope.
                face = (boundary_ == VerticalBoundary::DirichletZero)
                           ? 0.0
                           : cj;
            } else if (j + 1 < ny) {
                const double slope =
                    minmod(cj - c[g_.index(i, j - 1)],
                           c[g_.index(i, j + 1)] - cj);
                face = cj - 0.5 * slope;
            } else {
                // Top cell: upstream ghost is zero (closed surface), which
                // reverts to first-order at the top face.
                face = cj;
            }
            if (face < 0.0) face = 0.0;
            const double out = cfl * face;
            scratch_[k] -= out;
            if (j > 0) {
                scratch_[g_.index(i, j - 1)] += out;
            } else if (boundary_ == VerticalBoundary::CaptureBase) {
                const double captured_conc = sp.beta * out;
                const double reflected = out - captured_conc;
                f.captured[static_cast<std::size_t>(i)] +=
                    captured_conc * g_.cell_area();
                scratch_[k] += reflected;
            }
            // Dirichlet floor: the (zero) outgoing flux is absorbed.
        }
    }
    for (std::size_t k = 0; k < c.size(); ++k) c[k] += scratch_[k];
}

void Tank::step(double dt, double D1, double D2) {
    if (dt <= 0.0) return;
    // Operator split: conservative upwind advection, then ADI diffusion.
    // The driver keeps the advective CFL well below 0.5 and the diffusion
    // step is unconditionally stable (backward Euler).
    advect(f1_, sp1_, dt);
    advect(f2_, sp2_, dt);
    const bool dirichlet = boundary_ == VerticalBoundary::DirichletZero;
    diff1_.apply(f1_.c, D1, dt, dirichlet);
    diff2_.apply(f2_.c, D2, dt, dirichlet);
}

RegionStats Tank::measure(const Box& box) const {
    const Region r = region_cells(g_, box);
    RegionStats s;
    if (r.cells.empty()) return s;
    double sum1 = 0.0, sum2 = 0.0;
    for (std::size_t k : r.cells) {
        sum1 += f1_.c[k];
        sum2 += f2_.c[k];
    }
    const double n = static_cast<double>(r.cells.size());
    s.avg1 = sum1 / n;
    s.avg2 = sum2 / n;
    s.mass1 = sum1 * g_.cell_area();
    s.mass2 = sum2 * g_.cell_area();
    return s;
}

double Tank::point_coarse(double x, double y) const {
    if (boundary_ == VerticalBoundary::DirichletZero && (y <= 0.0 || y >= 1.0))
        return 0.0;  // exact wall value of the reference problem
    return bilinear(f1_.c, g_, x, y);
}
double Tank::point_fine(double x, double y) const {
    if (boundary_ == VerticalBoundary::DirichletZero && (y <= 0.0 || y >= 1.0))
        return 0.0;
    return bilinear(f2_.c, g_, x, y);
}
double Tank::point_optical(double x, double y) const {
    return 0.6 * point_coarse(x, y) + 0.9 * point_fine(x, y);
}

double Tank::accounted(const FieldState& f) const {
    return f.water(g_) + f.captured_total() + f.sampled;
}

double Tank::mass_error(const FieldState& f) const {
    return accounted(f) - f.fed;
}

RegionStats measure_region(const Tank& tank, const Box& box) {
    return tank.measure(box);
}

RegionStats band_stats(const Tank& tank, double y0, double y1) {
    return tank.measure(Box{0.0, 1.0, y0, y1});
}

}  // namespace column
