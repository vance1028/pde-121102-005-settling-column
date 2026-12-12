#include "numeric.hpp"

namespace column {

double bilinear(const std::vector<double>& field, const Grid& g, double x,
                double y) {
    if (field.size() != g.cells()) throw std::invalid_argument("field size");
    // Clamp the fractional index to [0, n-1], not to [0,1]: these are cell
    // indices, so an interior coordinate like x=0.5 maps to 111.5 on a
    // 224-wide grid.
    const double fx =
        std::min(static_cast<double>(g.nx - 1),
                 std::max(0.0, (x / g.hx) - 0.5));
    const double fy =
        std::min(static_cast<double>(g.ny - 1),
                 std::max(0.0, (y / g.hy) - 0.5));
    const int i0 = std::min(g.nx - 1, static_cast<int>(std::floor(fx)));
    const int j0 = std::min(g.ny - 1, static_cast<int>(std::floor(fy)));
    const int i1 = std::min(g.nx - 1, i0 + 1);
    const int j1 = std::min(g.ny - 1, j0 + 1);
    const double tx = fx - i0;
    const double ty = fy - j0;
    const double a = field[g.index(i0, j0)];
    const double b = field[g.index(i1, j0)];
    const double c = field[g.index(i0, j1)];
    const double d = field[g.index(i1, j1)];
    return (1 - tx) * (1 - ty) * a + tx * (1 - ty) * b + (1 - tx) * ty * c +
           tx * ty * d;
}

void TridiagonalFactor::factor(const std::vector<double>& lower,
                               const std::vector<double>& diag,
                               const std::vector<double>& upper) {
    const int n = static_cast<int>(diag.size());
    if (static_cast<int>(lower.size()) != n ||
        static_cast<int>(upper.size()) != n)
        throw std::invalid_argument("tridiagonal sizes");
    if (n == 0) throw std::invalid_argument("empty tridiagonal");
    cprime_.assign(n, 0.0);
    pivots_.assign(n, 0.0);
    lower_ = lower;
    dprime_.assign(n, 0.0);

    double pivot = diag[0];
    if (std::abs(pivot) < 1e-300) throw std::runtime_error("singular tridiagonal");
    pivots_[0] = pivot;
    cprime_[0] = (n > 1) ? upper[0] / pivot : 0.0;
    for (int i = 1; i < n; ++i) {
        pivot = diag[i] - lower[i] * cprime_[i - 1];
        if (std::abs(pivot) < 1e-300)
            throw std::runtime_error("singular tridiagonal");
        pivots_[i] = pivot;
        cprime_[i] = (i + 1 < n) ? upper[i] / pivot : 0.0;
    }
}

void TridiagonalFactor::solve(const double* rhs, double* out) const {
    const int n = size();
    dprime_[0] = rhs[0] / pivots_[0];
    for (int i = 1; i < n; ++i)
        dprime_[i] = (rhs[i] - lower_[i] * dprime_[i - 1]) / pivots_[i];
    out[n - 1] = dprime_[n - 1];
    for (int i = n - 1; i-- > 0;) out[i] = dprime_[i] - cprime_[i] * out[i + 1];
}

Interval intersect(const Interval& a, const Interval& b) {
    Interval r;
    if (a.empty || b.empty) {
        r.empty = true;
        return r;
    }
    r.lo = std::max(a.lo, b.lo);
    r.hi = std::min(a.hi, b.hi);
    r.empty = r.lo > r.hi + 1e-15;
    if (r.empty) r.lo = r.hi = 0.0;
    return r;
}

}  // namespace column
