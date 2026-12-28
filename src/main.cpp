#include "aviator/visualisation.hpp"
#ifdef AVIATOR_WINDOW
#include "aviator/window.hpp"

#include <SDL3/SDL_main.h>
#endif
#include "aviator/measurements.hpp"
#include "aviator/output.hpp"

#include <algorithm>
#include <chrono>
#include <iostream>
#include <thread>

namespace
{
using namespace aviator;

Occupancy make_occupancy (
    const Configuration &config
)
{
    const GridLayout layout(config.grid, config.domain);
    if (!config.cylinder ||
        config.geometry == GeometryModel::cut_cell)
        return Occupancy(layout);
    auto occupancy =
        project(Circle(config.centre, config.radius),
                layout);
    if (std::ranges::none_of(occupancy.cells(),
                             [] (auto value)
                             { return value != 0; }))
        throw ConfigurationError(
            "Cylinder covers no grid cell centres"
        );
    return occupancy;
}

void observe (
    const Solver &solver,
    Diagnostics &diagnostics,
    Measurements &measurements,
    std::string_view event,
    View view,
    bool show_probes
)
{
    diagnostics.step(solver, event);
    if (measurements.active() || view == View::vorticity ||
        view == View::force_history || show_probes)
    {
        measurements.accepted(solver, view, show_probes);
        diagnostics.measurement(solver, measurements);
    }
}

#ifdef AVIATOR_WINDOW
void show_window (
    const Configuration &config,
    Solver &solver,
    Diagnostics &diagnostics,
    Measurements &measurements
)
{
    using Clock = std::chrono::steady_clock;
    const auto period =
        std::chrono::duration<double>(1.0 / 60);
    Window window(config.window);
    Framebuffer frame(config.framebuffer);
    Visualisation visualisation(config);
    diagnostics.run(config, window.driver());
    solver.initialise(config.initial_velocity);
    bool show_probes = !config.probes.empty();
    observe(solver,
            diagnostics,
            measurements,
            "initial",
            config.view,
            show_probes);

    auto previous = Clock::now();
    double pending = 0;
    double previous_frame_ms = 0;
    bool paused = false;
    auto view = config.view;
    while (true)
    {
        const auto start = Clock::now();
        const auto events = window.poll();
        if (events.quit)
            break;
        if (events.changed_view)
            view = events.view;
        if (events.toggle_pause)
            paused = !paused;
        if (events.toggle_probes)
            show_probes = !show_probes;

        const double wall_seconds =
            std::chrono::duration<double>(start - previous)
                .count();
        previous = start;
        if (!paused && !events.toggle_pause)
            pending += wall_seconds;
        const auto can_step = [&]
        {
            return !config.bounded ||
                   solver.steps() < config.steps;
        };
        for (int count = 0;
             count < 4 && !paused && can_step() &&
             pending >= config.dt;
             ++count)
        {
            pending -= config.dt;
            solver.advance();
            observe(solver,
                    diagnostics,
                    measurements,
                    "step",
                    view,
                    show_probes);
        }
        double dropped = 0;
        if (pending >= config.dt)
        {
            const double remainder =
                std::fmod(pending, config.dt);
            dropped = pending - remainder;
            pending = remainder;
        }

        const auto draw_start = Clock::now();
        measurements.prepare_view(solver,
                                  view,
                                  show_probes);
        visualisation.draw(
            frame,
            solver,
            view,
            {wall_seconds > 0.001 ? 1 / wall_seconds : 0,
             previous_frame_ms,
             paused,
             true},
            measurements,
            show_probes
        );
        const auto present_start = Clock::now();
        window.present(frame);
        const auto end = Clock::now();
        const auto ms = [] (auto span)
        {
            return std::chrono::duration<double,
                                         std::milli>(span)
                .count();
        };
        previous_frame_ms = ms(end - start);
        diagnostics.frame(solver,
                          view,
                          window.size(),
                          ms(present_start - draw_start),
                          ms(end - present_start),
                          previous_frame_ms,
                          dropped);

        if (!can_step())
            break;
        std::this_thread::sleep_until(start + period);
    }
    if (!config.frame.empty())
        frame.save_ppm(config.frame);
}
#endif

void run_headless (
    const Configuration &config,
    Solver &solver,
    Diagnostics &diagnostics,
    Measurements &measurements
)
{
    diagnostics.run(config, "headless");
    solver.initialise(config.initial_velocity);
    const bool show_probes =
        !config.frame.empty() && !config.probes.empty();
    const auto view = config.view == View::force_history
                          ? config.view
                          : View::velocity;
    observe(solver,
            diagnostics,
            measurements,
            "initial",
            view,
            false);
    while (solver.steps() < config.steps)
    {
        solver.advance();
        observe(solver,
                diagnostics,
                measurements,
                "step",
                view,
                false);
    }
    if (!config.frame.empty())
    {
        measurements.prepare_view(solver,
                                  config.view,
                                  show_probes);
        Framebuffer frame(config.framebuffer);
        Visualisation(config).draw(frame,
                                   solver,
                                   config.view,
                                   {},
                                   measurements,
                                   show_probes);
        frame.save_ppm(config.frame);
    }
}

int run (
    const Configuration &config
)
{
#ifndef AVIATOR_WINDOW
    if (!config.headless)
        throw ConfigurationError(
            "This build requires --headless"
        );
#endif
    Diagnostics diagnostics(config.diagnostics);
    Solver solver(make_occupancy(config), config);
    Measurements measurements(solver.grid(),
                              config,
                              !config.headless);
    try
    {
        if (config.headless)
            run_headless(
                config, solver, diagnostics, measurements
            );
#ifdef AVIATOR_WINDOW
        else
            show_window(
                config, solver, diagnostics, measurements
            );
#endif
    }
    catch (const NumericalError &error)
    {
        diagnostics.step(solver, "failure", error.what());
        diagnostics.close();
        if (solver.initialised() &&
            !config.snapshot.empty())
            save_snapshot(config.snapshot,
                          solver,
                          config,
                          &measurements);
        throw;
    }
    catch (const std::ios_base::failure &)
    {
        if (solver.initialised() &&
            !config.snapshot.empty())
            try
            {
                save_snapshot(config.snapshot,
                              solver,
                              config,
                              &measurements);
            }
            catch (const std::ios_base::failure &)
            {
                // Preserve the original output failure.
            }
        throw;
    }
    if (!config.snapshot.empty())
        save_snapshot(
            config.snapshot, solver, config, &measurements
        );
    if (!config.surface_csv.empty())
        save_surface_csv(config.surface_csv,
                         solver,
                         config);
    measurements.close();
    diagnostics.close();
    const auto &report = solver.report();
    std::cout << "Accepted " << solver.steps()
              << " steps in " << solver.time()
              << " s of simulation, maximum divergence "
              << report.projection.after.maximum_abs
              << " /s\n";
    return 0;
}
} // namespace

int main (
    int argc, char **argv
)
{
    try
    {
        const auto config =
            aviator::parse_configuration(argc, argv);
        if (!config.help)
            return run(config);
        std::cout << aviator::usage();
        return 0;
    }
    catch (const aviator::ConfigurationError &error)
    {
        std::cerr << "Configuration error: " << error.what()
                  << '\n';
        return 2;
    }
    catch (const aviator::NumericalError &error)
    {
        std::cerr << "Numerical error: " << error.what()
                  << '\n';
        return 3;
    }
    catch (const std::exception &error)
    {
        std::cerr << "Operating-system error: "
                  << error.what() << '\n';
        return 4;
    }
}
