#include "aviator/solver.hpp"
#include "check.hpp"

#include <algorithm>
#include <complex>
#include <iostream>
#include <numbers>

using namespace aviator;

int main ()
{
    constexpr double tau = 2 * std::numbers::pi;
    double previous = 0;
    for (const int n : {24, 48, 96})
    {
        const Grid grid(GridLayout({n, 4}, {1, .5}),
                        Boundary{.periodic_x = true,
                                 .periodic_y = true});
        auto velocity = grid.make_velocity(),
             output = grid.make_velocity();
        std::ranges::fill(velocity[horizontal], .4);
        const auto &f = grid.faces(vertical);
        for (int j = 0; j < 4; ++j)
            for (int i = 0; i < n; ++i)
                velocity[vertical][f.index(i, j)] =
                    .12 * std::sin(tau * (i + .5) / n);
        CutMomentum transport(grid.geometry());
        std::vector<Vec2> boundary;
        const int steps = n * n / 8;
        const double duration = .1, dt = duration / steps;
        for (int k = 0; k < steps; ++k)
        {
            const auto balance = transport.predict(
                velocity, 1, 0, dt, output, boundary
            );
            check(std::abs(balance.defect.y) <
                          balance.residual_bound.y &&
                      balance.reconstructed_links > 0,
                  "conservative higher-order periodic "
                  "transport");
            velocity.swap(output);
        }
        const auto implicit_multiplier = std::pow(
            1. + (.4 * dt * n) *
                     (1. - std::polar(1., -tau / n)),
            -steps
        );
        double high = 0, low = 0, peak = 0;
        for (int i = 0; i < n; ++i)
        {
            const double phase = tau * (i + .5) / n;
            const double exact =
                .12 * std::sin(phase - tau * .4 * duration);
            const double old =
                .12 * std::imag(std::polar(1., phase) *
                                implicit_multiplier);
            high += std::pow(
                velocity[vertical][f.index(i, 0)] - exact, 2
            );
            low += std::pow(old - exact, 2);
            peak = std::max(
                peak,
                std::abs(velocity[vertical][f.index(i, 0)])
            );
        }
        high = std::sqrt(high / n);
        low = std::sqrt(low / n);
        check(
            high < low && peak < .1205,
            "bounded transport improves on implicit upwind"
        );
        if (previous)
            check(previous / high > 2.0,
                  "manufactured transport demonstrates "
                  "improved spatial order");
        std::cout << n << " cells: limited RMS " << high
                  << " m/s, first-order RMS " << low
                  << " m/s, peak " << peak
                  << " m/s, observed order "
                  << (previous ? std::log2(previous / high)
                               : 0)
                  << '\n';
        previous = high;
    }

    constexpr double mu = .02, height = 1,
                     acceleration = .12;
    for (const bool couette : {false, true})
        for (const int n : {12, 24, 48})
        {
            const double speed = .35;
            const Boundary boundary{
                .periodic_x = true,
                .top_wall_speed = couette ? speed : 0};
            const Grid grid(GridLayout({8, n}, {1, height}),
                            boundary);
            auto exact = grid.make_velocity(),
                 next = grid.make_velocity();
            const auto &u = grid.faces(horizontal);
            const double h = height / n;
            const double error =
                couette ? 0
                        : acceleration * h * h / (8 * mu);
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < 8; ++i)
                {
                    const double y = (j + .5) * h;
                    exact[horizontal][u.index(i, j)] =
                        error +
                        (couette
                             ? speed * y / height
                             : acceleration * y *
                                   (height - y) / (2 * mu));
                }
            CutMomentum transport(grid.geometry());
            OperatorWork work;
            std::vector<Vec2> wall;
            const auto result = transport.predict(
                exact,
                1,
                mu,
                .005,
                next,
                wall,
                &work,
                {couette ? 0 : acceleration, 0}
            );
            double steady_defect = 0;
            for (std::size_t i = 0;
                 i < exact[horizontal].size();
                 ++i)
                steady_defect =
                    std::max(steady_defect,
                             std::abs(exact[horizontal][i] -
                                      next[horizontal][i]));
            check(steady_defect < 1e-13 &&
                      std::abs(result.defect.x) <=
                          result.residual_bound.x,
                  "analytical discrete Poiseuille or "
                  "Couette equilibrium");
            check(couette || (work.viscosity < 0 &&
                              std::abs(work.viscosity +
                                       work.body) < 1e-12),
                  "viscous dissipation balances analytical "
                  "body work");
            std::cout
                << (couette ? "Couette" : "Poiseuille")
                << ' ' << n
                << " cross-stream cells: steady defect "
                << steady_defect
                << " m/s, continuum discretisation offset "
                << error << " m/s\n";
        }
}
