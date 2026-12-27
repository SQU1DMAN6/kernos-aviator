#include "aviator/configuration.hpp"

#include <charconv>
#include <cmath>
#include <string_view>

namespace aviator
{
Configuration parse_configuration (
    int argc, char **argv
)
{
    Configuration config;
    for (int i = 1; i < argc; ++i)
    {
        const std::string_view flag = argv[i];
        const auto argument = [&] () -> std::string_view
        {
            if (++i >= argc)
                throw ConfigurationError(
                    "Missing value for " + std::string(flag)
                );
            return argv[i];
        };
        const auto number = [&]<typename T>(T &value)
        {
            const auto input = argument();
            const auto [end, error] =
                std::from_chars(input.data(),
                                input.data() + input.size(),
                                value);
            if (error != std::errc{} ||
                end != input.data() + input.size() ||
                !std::isfinite(value))
                throw ConfigurationError(
                    "Invalid number for " +
                    std::string(flag)
                );
        };
        const auto extent = [&] (Extent &value)
        {
            number(value.width);
            number(value.height);
        };
        const auto vector = [&] (Vec2 &value)
        {
            number(value.x);
            number(value.y);
        };

        if (flag == "--help")
            config.help = true;
        else if (flag == "--grid")
            extent(config.grid);
        else if (flag == "--domain")
            vector(config.domain);
        else if (flag == "--density")
            number(config.density);
        else if (flag == "--viscosity")
            number(config.viscosity);
        else if (flag == "--initial-velocity")
            vector(config.initial_velocity);
        else if (flag == "--cylinder")
        {
            vector(config.centre);
            number(config.radius);
        }
        else if (flag == "--dt")
            number(config.dt);
        else if (flag == "--window")
            extent(config.window);
        else if (flag == "--framebuffer")
            extent(config.framebuffer);
        else if (flag == "--headless")
            config.headless = true;
        else if (flag == "--steps")
        {
            number(config.steps);
            config.bounded = true;
        }
        else if (flag == "--speed-range")
            number(config.speed_range);
        else if (flag == "--pressure-range")
            number(config.pressure_range);
        else if (flag == "--vector-interval")
            number(config.vector_interval);
        else if (flag == "--pressure-iterations")
            number(config.pressure_iterations);
        else if (flag == "--diagnostics")
            config.diagnostics = argument();
        else if (flag == "--snapshot")
            config.snapshot = argument();
        else if (flag == "--frame")
            config.frame = argument();
        else if (flag == "--scenario")
        {
            const auto scenario = argument();
            if (scenario != "cylinder" &&
                scenario != "empty")
                throw ConfigurationError(
                    "Unknown scenario"
                );
            config.cylinder = scenario == "cylinder";
        }
        else if (flag == "--visualisation")
        {
            const auto view = argument();
            if (view == "velocity")
                config.view = View::velocity;
            else if (view == "vectors")
                config.view = View::vectors;
            else if (view == "streamlines")
                config.view = View::streamlines;
            else if (view == "pressure")
                config.view = View::pressure;
            else
                throw ConfigurationError(
                    "Unknown visualisation"
                );
        }
        else
            throw ConfigurationError("Unknown option " +
                                     std::string(flag));
    }
    if (!config.help)
        validate(config);
    return config;
}

void validate (
    const Configuration &config
)
{
    const auto positive = [] (double value)
    { return std::isfinite(value) && value > 0; };
    const auto valid_extent =
        [] (Extent extent, int minimum, int maximum)
    {
        return extent.width >= minimum &&
               extent.height >= minimum &&
               extent.width <= maximum &&
               extent.height <= maximum;
    };
    if (!valid_extent(config.grid, 2, 2048) ||
        !valid_extent(config.window, 1, 8192) ||
        !valid_extent(config.framebuffer, 1, 8192))
        throw ConfigurationError(
            "Grid dimensions must be 2–2048 and display "
            "dimensions 1–8192"
        );
    if (!positive(config.domain.x) ||
        !positive(config.domain.y) ||
        !positive(config.density) || !positive(config.dt) ||
        !std::isfinite(config.viscosity) ||
        config.viscosity < 0 ||
        !std::isfinite(config.viscosity / config.density))
        throw ConfigurationError(
            "Domain, density and timestep must be finite "
            "and positive and viscosity finite and "
            "non-negative"
        );
    if (!positive(config.speed_range) ||
        !positive(config.pressure_range) ||
        config.vector_interval < 1 ||
        config.pressure_iterations < 0)
        throw ConfigurationError(
            "Invalid display range, vector interval or "
            "pressure iteration limit"
        );
    if (!std::isfinite(config.initial_velocity.x) ||
        !std::isfinite(config.initial_velocity.y))
        throw ConfigurationError(
            "Initial velocity must be finite"
        );
    if (config.cylinder &&
        (!positive(config.radius) ||
         !std::isfinite(config.centre.x) ||
         !std::isfinite(config.centre.y) ||
         config.centre.x - config.radius <= 0 ||
         config.centre.y - config.radius <= 0 ||
         config.centre.x + config.radius >=
             config.domain.x ||
         config.centre.y + config.radius >=
             config.domain.y))
        throw ConfigurationError(
            "Give the cylinder a finite positive radius "
            "and place it strictly inside the domain"
        );

    const double dx = config.domain.x / config.grid.width;
    const double dy = config.domain.y / config.grid.height;
    if (!positive(1.0 / (dx * dx)) ||
        !positive(1.0 / (dy * dy)) ||
        !positive(config.density / config.dt) ||
        !positive(config.dt / config.density))
        throw ConfigurationError(
            "Cell sizes, density and timestep must support "
            "finite numerical coefficients"
        );
    const double viscous =
        4 * (config.viscosity / config.density) *
        config.dt * (1.0 / (dx * dx) + 1.0 / (dy * dy));
    if (!std::isfinite(viscous) || viscous > 1)
        throw ConfigurationError(
            "Timestep exceeds the explicit diffusion limit "
            "for this grid and viscosity"
        );
}

const char *usage ()
{
    return "Kernos Aviator 0.0.1\n"
           "  --scenario cylinder|empty   --grid NX NY     "
           "     --domain WIDTH HEIGHT\n"
           "  --density KG_M3             --viscosity PA_S "
           "     --dt SECONDS\n"
           "  --initial-velocity UX UY    --cylinder X Y R "
           "      --pressure-iterations N\n"
           "  --headless                  --steps N        "
           "     --help\n"
           "  --window WIDTH HEIGHT      --framebuffer "
           "WIDTH HEIGHT\n"
           "  --visualisation "
           "velocity|vectors|streamlines|pressure\n"
           "  --speed-range M_S           --pressure-range "
           "PA    --vector-interval CELLS\n"
           "  --diagnostics JSONL         --snapshot JSON  "
           "      --frame PPM\n";
}
} // namespace aviator
