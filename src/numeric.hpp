#pragma once
// Numerical helpers for the settling column.
//
// Everything is dependency free.  A 224x128 grid with two species and four
// diffusion candidates is small enough that a hand-written tridiagonal solve
// is faster and more predictable than pulling in a linear algebra library.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace column {

struct Grid {
    int nx = 224;
    int ny = 128;
    double hx = 1.0 / 224.0;
    double hy = 1.0 / 128.0;

    Grid() = default;
    Grid(int nx_, int ny_)
        : nx(nx_), ny(ny_), hx(1.0 / nx_), hy(1.0 / ny_) {
        if (nx_ < 4 || ny_ < 4) throw std::invalid_argument("grid too small");
    }

    std::size_t cells() const { return static_cast<std::size_t>(nx) * ny; }
    std::size_t index(int i, int j) const {
        return static_cast<std::size_t>(j) * nx + i;
    }
    double x_center(int i) const { return (i + 0.5) * hx; }
    double y_center(int j) const { return (j + 0.5) * hy; }
    double cell_area() const { return hx * hy; }
};

// Tridiagonal matrix factorised once, then solved for many right hand sides.
// This is the common pattern here: the same 1D operator is applied to every
// row (or every column) of a 2D field.  Factorisation is O(n); each extra
// solve is O(n).  Not safe to share across threads.
class TridiagonalFactor {
public:
    void factor(const std::vector<double>& lower,
                const std::vector<double>& diag,
                const std::vector<double>& upper);
    void solve(const double* rhs, double* out) const;
    void solve(const std::vector<double>& rhs, std::vector<double>& out) const {
        if (rhs.size() != pivots_.size()) throw std::invalid_argument("rhs size");
        out.resize(rhs.size());
        solve(rhs.data(), out.data());
    }

    int size() const { return static_cast<int>(pivots_.size()); }
    double diagonal() const { return pivots_.empty() ? 0.0 : pivots_.front(); }

private:
    std::vector<double> cprime_;
    std::vector<double> pivots_;  // d_i - a_i c'_{i-1}
    std::vector<double> lower_;
    mutable std::vector<double> dprime_;
};

// Bilinear interpolation of a cell-centred field (coordinates clamped to the
// outermost cell centres).
double bilinear(const std::vector<double>& field, const Grid& g, double x,
                double y);

inline double clamp01(double v) {
    return std::min(1.0, std::max(0.0, v));
}

// Credible interval.  Used for saturated optical readings, resuspension rate
// brackets, and per-species bounds when one optical reading cannot separate
// two species.
struct Interval {
    double lo = 0.0;
    double hi = 0.0;
    bool empty = false;

    bool degenerate() const { return !empty && lo == hi; }
    double width() const { return empty ? 0.0 : hi - lo; }
    bool contains(double v) const {
        return !empty && v >= lo - 1e-12 && v <= hi + 1e-12;
    }
};

inline Interval make_interval(double lo, double hi) {
    Interval r;
    r.lo = std::min(lo, hi);
    r.hi = std::max(lo, hi);
    return r;
}

Interval intersect(const Interval& a, const Interval& b);

}  // namespace column
