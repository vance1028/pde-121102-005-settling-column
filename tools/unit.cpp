#include "../src/settling.hpp"

#include <cmath>
#include <cstdio>
#include <vector>

using namespace column;

static int failures = 0;
static void check(bool ok, const char* what) {
    std::printf("%s: %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) ++failures;
}

int main() {
    // 1. Pure diffusion of a point-like blob conserves mass and spreads.
    {
        Grid g(224, 128);
        Tank tank(g, {0.0, 0.02, 0.0}, {0.0, 0.02, 0.0},
                  VerticalBoundary::CaptureBase);
        tank.feed(Box::centered(0.5, 0.5, 0.12, 0.12), 1.0, 0.0);
        const double before = tank.accounted(tank.coarse());
        for (int k = 0; k < 200; ++k) tank.step(0.005, 0.02, 0.02);
        const double after = tank.accounted(tank.coarse());
        check(std::abs(after - before) < 1e-12, "diffusion conserves mass");
        const double centre = tank.point_coarse(0.5, 0.5);
        // Diffusion has spread material upward by t=1.0 with D=0.02.
        const double upper = tank.point_coarse(0.5, 0.8);
        check(centre < 0.12 && centre > 0.0, "blob concentration decays");
        check(upper > 0.0 && upper < centre,
              "diffusion spreads material upward");
    }

    // 2. Pure settling: mass ends up captured or reflected, never negative.
    {
        Grid g(224, 128);
        Tank tank(g, {0.14, 0.0, 1.0}, {0.04, 0.0, 1.0},
                  VerticalBoundary::CaptureBase);
        tank.feed(Box::centered(0.5, 0.5, 0.12, 0.12), 1.0, 0.5);
        const double m1 = tank.accounted(tank.coarse());
        const double m2 = tank.accounted(tank.fine());
        for (int k = 0; k < 400; ++k) tank.step(0.01, 0.0, 0.0);
        const double a1 = tank.accounted(tank.coarse());
        const double a2 = tank.accounted(tank.fine());
        check(std::abs(a1 - m1) < 1e-12, "settling conserves coarse mass");
        check(std::abs(a2 - m2) < 1e-12, "settling conserves fine mass");
        // The coarse block at y~0.75 needs about 0.75/0.14 ~ 5.4 time units
        // to reach the floor.  400 steps of 0.01 is only t=4, so most of the
        // coarse mass is still in transit; require that capture has started
        // and that reflected mass is reflected, not lost.
        check(tank.coarse().captured_total() > 0.0,
              "capture reservoir fills with beta=1");
    }

    // 3. Sampling removes mass and records it.
    {
        Grid g(224, 128);
        Tank tank(g, {0.14, 0.02, 0.09}, {0.04, 0.03, 0.04},
                  VerticalBoundary::CaptureBase);
        tank.feed(Box::centered(0.5, 0.5, 0.12, 0.12), 1.0, 0.5);
        const double before = tank.accounted(tank.coarse());
        for (int k = 0; k < 50; ++k) tank.step(0.01, 0.02, 0.03);
        const double mid = tank.accounted(tank.coarse());
        double r1 = 0, r2 = 0;
        tank.sample_step(Box::centered(0.5, 0.8, 0.06, 0.06), 0.1, 0.2, r1, r2);
        const double after = tank.accounted(tank.coarse());
        check(std::abs(mid - before) < 1e-12, "step conserves accounted mass");
        check(std::abs(after - before) < 1e-12, "sample conserves accounted mass");
        check(r1 > 0.0, "sample removes coarse mass");
        check(std::abs(tank.coarse().sampled - r1) < 1e-15, "sample recorded");
    }

    // 4. Resuspension cannot release more than captured.
    {
        Grid g(224, 128);
        Tank tank(g, {0.14, 0.02, 0.09}, {0.04, 0.03, 0.04},
                  VerticalBoundary::CaptureBase);
        tank.feed(Box::centered(0.5, 0.5, 0.12, 0.12), 1.0, 0.0);
        for (int k = 0; k < 400; ++k) tank.step(0.01, 0.02, 0.03);
        const double cap = tank.coarse().captured_total();
        const double rel = tank.release_captured_coarse(10.0);
        check(std::abs(rel - cap) < 1e-12, "release clamps to captured");
        check(tank.coarse().captured_total() < 1e-15, "captured emptied");
    }

    // 5. Dirichlet reference matches the analytic drift-diffusion solution.
    {
        const double pi = std::acos(-1.0);
        const double a = 0.8, s = 0.15, d = 0.045, t = 0.25;
        Grid g(224, 128);
        Tank tank(g, {s, d, 0.0}, {0.0, 1.0, 0.0},
                  VerticalBoundary::DirichletZero);
        std::vector<double> c(g.cells());
        for (int j = 0; j < g.ny; ++j)
            for (int i = 0; i < g.nx; ++i) {
                const double y = g.y_center(j);
                c[g.index(i, j)] =
                    a * std::exp(-s * y / (2 * d)) * std::sin(pi * y);
            }
        tank.set_initial(c, std::vector<double>(g.cells(), 0.0));
        const int steps = 500;
        const double dt = t / steps;
        for (int k = 0; k < steps; ++k) tank.step(dt, d, 0.0);
        // Compare at interior probe points.
        double maxerr = 0.0;
        for (int p = 1; p <= 15; ++p) {
            const double y = p / 16.0;
            const double exact = a * std::exp(-s * y / (2 * d)) *
                                 std::sin(pi * y) *
                                 std::exp(-(d * pi * pi + s * s / (4 * d)) * t);
            maxerr = std::max(maxerr, std::abs(tank.point_coarse(0.5, y) - exact));
        }
        std::printf("reference max error at t=%.2f: %.6f\n", t, maxerr);
        check(maxerr < 0.005, "reference within 0.005");
    }

    std::printf(failures ? "SOME TESTS FAILED (%d)\n" : "ALL TESTS PASSED\n",
                failures);
    return failures ? 1 : 0;
}
