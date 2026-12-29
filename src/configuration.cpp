#include "aviator/configuration.hpp"
#include <algorithm>
#include <array>

#include <charconv>
#include <cmath>
#include <filesystem>
#include <set>
#include <string_view>

namespace aviator
{
Configuration parse_configuration (
    int argc, char **argv
)
{
    Configuration config;
    // First resolve the scenario while parsing the options
    // normally below. Values may themselves look like
    // flags, so apply presets to fields that were not
    // explicitly set instead of scanning unparsed arguments
    // twice.
    bool grid_set = false, domain_set = false,
         viscosity_set = false, cylinder_set = false;
    bool inlet_set = false, outlet_set = false,
         initial_set = false;
    bool speed_range_set = false,
         pressure_range_set = false;
    bool preconditioner_set = false;
    struct ProbeModifier
    {
        std::string id, label;
        bool disable;
    };
    std::vector<ProbeModifier> probe_modifiers;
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
        {
            extent(config.grid);
            grid_set = true;
        }
        else if (flag == "--domain")
        {
            vector(config.domain);
            domain_set = true;
        }
        else if (flag == "--density")
            number(config.density);
        else if (flag == "--viscosity")
        {
            number(config.viscosity);
            viscosity_set = true;
        }
        else if (flag == "--initial-velocity")
        {
            vector(config.initial_velocity);
            initial_set = true;
        }
        else if (flag == "--cylinder")
        {
            vector(config.centre);
            number(config.radius);
            cylinder_set = true;
        }
        else if (flag == "--body-force")
            vector(config.body_force);
        else if (flag == "--top-wall-speed")
            number(config.boundary.top_wall_speed);
        else if (flag == "--adaptive")
            config.adaptive = true;
        else if (flag == "--min-dt")
        {
            number(config.minimum_dt);
            if (config.minimum_dt <= 0)
                throw ConfigurationError(
                    "Minimum timestep must be positive"
                );
        }
        else if (flag == "--adaptive-cfl")
            number(config.adaptive_cfl);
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
        {
            number(config.speed_range);
            speed_range_set = true;
        }
        else if (flag == "--pressure-range")
        {
            number(config.pressure_range);
            pressure_range_set = true;
        }
        else if (flag == "--vorticity-range")
        {
            number(config.vorticity_range);
            if (config.vorticity_range <= 0)
                throw ConfigurationError(
                    "Vorticity range must be positive"
                );
        }
        else if (flag == "--vector-interval")
            number(config.vector_interval);
        else if (flag == "--pressure-iterations")
            number(config.pressure_iterations);
        else if (flag == "--pressure-preconditioner")
        {
            const auto kind = argument();
            if (kind == "jacobi")
                config.preconditioner =
                    Preconditioner::jacobi;
            else if (kind == "multigrid")
                config.preconditioner =
                    Preconditioner::multigrid;
            else
                throw ConfigurationError(
                    "Unknown pressure preconditioner"
                );
            preconditioner_set = true;
        }
        else if (flag == "--force-history")
            config.force_history = argument();
        else if (flag == "--probe-history")
            config.probe_history = argument();
        else if (flag == "--energy-history")
            config.energy_history = argument();
        else if (flag == "--history-every")
            number(config.history_every);
        else if (flag == "--snapshot-diagnostics")
            config.snapshot_diagnostics = true;
        else if (flag == "--channel-start")
        {
            const auto start = argument();
            if (start != "profile" && start != "rest")
                throw ConfigurationError(
                    "Unknown channel startup"
                );
            config.boundary.channel_rest = start == "rest";
        }
        else if (flag == "--probe" ||
                 flag == "--wake-probe")
        {
            ProbeConfiguration probe;
            probe.id = argument();
            probe.cylinder_relative =
                flag == "--wake-probe";
            vector(probe.position);
            config.probes.push_back(std::move(probe));
        }
        else if (flag == "--probe-label" ||
                 flag == "--disable-probe")
        {
            ProbeModifier modifier{std::string(argument()),
                                   {},
                                   flag ==
                                       "--disable-probe"};
            if (!modifier.disable)
                modifier.label = argument();
            probe_modifiers.push_back(std::move(modifier));
        }
        else if (flag == "--diagnostics")
            config.diagnostics = argument();
        else if (flag == "--snapshot")
            config.snapshot = argument();
        else if (flag == "--surface-csv")
            config.surface_csv = argument();
        else if (flag == "--frame")
            config.frame = argument();
        else if (flag == "--scenario")
        {
            const auto scenario = argument();
            if (scenario != "cylinder" &&
                scenario != "empty" &&
                scenario != "channel" &&
                scenario != "open-cylinder")
                throw ConfigurationError(
                    "Unknown scenario"
                );
            config.cylinder = scenario == "cylinder" ||
                              scenario == "open-cylinder";
            config.boundary.channel =
                scenario == "channel" ||
                scenario == "open-cylinder";
        }
        else if (flag == "--inlet")
        {
            const auto profile = argument();
            if (profile != "uniform" &&
                profile != "parabolic")
                throw ConfigurationError(
                    "Unknown inlet profile"
                );
            config.boundary.inlet = profile == "uniform"
                                        ? Inlet::uniform
                                        : Inlet::parabolic;
            number(config.boundary.inlet_mean);
            inlet_set = true;
        }
        else if (flag == "--outlet-pressure")
        {
            number(config.boundary.outlet_pressure);
            outlet_set = true;
        }
        else if (flag == "--periodic")
        {
            const auto axes = argument();
            if (axes != "x" && axes != "y" && axes != "xy")
                throw ConfigurationError(
                    "Periodic axes must be x, y or xy"
                );
            config.boundary.periodic_x = axes != "y";
            config.boundary.periodic_y = axes != "x";
        }
        else if (flag == "--visualisation")
        {
            const auto name = argument();
            int view = 0;
            for (; view <=
                   static_cast<int>(View::force_history);
                 ++view)
                if (name ==
                    view_name(static_cast<View>(view)))
                    break;
            if (view >
                static_cast<int>(View::force_history))
                throw ConfigurationError(
                    "Unknown visualisation"
                );
            config.view = static_cast<View>(view);
        }
        else
            throw ConfigurationError("Unknown option " +
                                     std::string(flag));
    }
    if (!config.help)
    {
        if (config.boundary.channel)
        {
            if (!grid_set)
                config.grid = {160, 40};
            if (!domain_set)
                config.domain = {8, 2};
            if (!viscosity_set)
                config.viscosity = 0.008;
            if (!preconditioner_set)
                config.preconditioner =
                    Preconditioner::multigrid;
            if (!speed_range_set)
                config.speed_range = 0.8;
            if (!pressure_range_set)
                config.pressure_range = 0.4;
            if (!cylinder_set)
            {
                config.centre = {2, 1};
                config.radius = 0.2;
            }
            if (initial_set)
                throw ConfigurationError(
                    "Use --inlet to set the channel "
                    "velocity"
                );
        }
        else if (inlet_set || outlet_set)
            throw ConfigurationError(
                "Inlet and outlet pressure require a "
                "channel scenario"
            );
        for (const auto &modifier : probe_modifiers)
        {
            const auto probe =
                std::ranges::find(config.probes,
                                  modifier.id,
                                  &ProbeConfiguration::id);
            if (probe == config.probes.end())
                throw ConfigurationError(
                    "Unknown probe ID " + modifier.id
                );
            if (modifier.disable)
                probe->enabled = false;
            else
                probe->label = modifier.label;
        }
        validate(config);
    }
    return config;
}

void validate (
    const Configuration &config
)
{
    const auto &boundary = config.boundary;
    if (!config.force_history.empty() ||
        !config.probe_history.empty() ||
        !config.energy_history.empty())
    {
        std::set<std::filesystem::path> paths;
        for (const auto *path : {&config.diagnostics,
                                 &config.snapshot,
                                 &config.frame,
                                 &config.surface_csv})
            if (!path->empty())
                paths.insert(
                    std::filesystem::weakly_canonical(
                        std::filesystem::absolute(*path)
                    )
                );
        for (const auto *path : {&config.force_history,
                                 &config.probe_history,
                                 &config.energy_history})
            if (!path->empty())
                for (const auto &file :
                     {*path, *path + ".meta.json"})
                    if (!paths
                             .insert(
                                 std::filesystem::
                                     weakly_canonical(
                                         std::filesystem::
                                             absolute(file)
                                     )
                             )
                             .second)
                        throw ConfigurationError(
                            "History output path conflicts "
                            "with another output"
                        );
    }
    if (config.history_every == 0)
        throw ConfigurationError(
            "History interval must be positive"
        );
    if (boundary.channel_rest && !boundary.channel)
        throw ConfigurationError(
            "Rest startup requires a channel"
        );
    for (auto probe = config.probes.begin();
         probe != config.probes.end();
         ++probe)
    {
        if (probe->id.empty() || probe->id.size() > 40 ||
            probe->id.find_first_not_of(
                "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOP"
                "QRSTUVWXYZ0123456789_-"
            ) != std::string::npos ||
            std::find_if(config.probes.begin(),
                         probe,
                         [&] (const auto &other)
                         {
                             return other.id == probe->id;
                         }) != probe)
            throw ConfigurationError(
                "Invalid or duplicate probe ID " + probe->id
            );
        const auto p = probe->position;
        if (!std::isfinite(p.x) || !std::isfinite(p.y) ||
            (probe->cylinder_relative &&
             (!boundary.channel || !config.cylinder ||
              p.x <= .5 ||
              !std::isfinite(config.centre.x +
                             2 * config.radius * p.x) ||
              !std::isfinite(config.centre.y +
                             2 * config.radius * p.y))))
            throw ConfigurationError(
                "Invalid probe position for " + probe->id
            );
    }
    if (boundary.channel &&
        (boundary.periodic_x || boundary.periodic_y))
        throw ConfigurationError(
            "Periodic axes are incompatible with the "
            "inlet-fed channel"
        );
    if (!std::isfinite(boundary.inlet_mean) ||
        boundary.inlet_mean < 0 ||
        !std::isfinite(boundary.outlet_pressure))
        throw ConfigurationError(
            "Inlet speed must be finite and non-negative "
            "and outlet pressure finite"
        );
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
    if (!std::isfinite(config.body_force.x) ||
        !std::isfinite(config.body_force.y) ||
        !std::isfinite(boundary.top_wall_speed) ||
        (boundary.top_wall_speed != 0 &&
         (boundary.channel || boundary.periodic_y)))
        throw ConfigurationError(
            "Body acceleration must be finite and a moving "
            "top wall requires a closed y boundary"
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
    if (!std::isfinite(config.minimum_dt) ||
        config.minimum_dt < 0 ||
        config.minimum_dt > config.dt ||
        !(config.adaptive_cfl > 0 &&
          config.adaptive_cfl <= .9))
        throw ConfigurationError(
            "Invalid minimum timestep or adaptive CFL "
            "safety factor"
        );
}

const char *scenario_name (
    const Configuration &config
)
{
    if (config.boundary.channel)
        return config.cylinder ? "open-cylinder"
                               : "channel";
    return config.cylinder ? "cylinder" : "empty";
}

const char *view_name (
    View view
)
{
    constexpr std::array names{"velocity",
                               "vectors",
                               "streamlines",
                               "pressure",
                               "surface-pressure",
                               "surface-shear",
                               "surface-normals",
                               "pressure-traction",
                               "viscous-traction",
                               "total-force",
                               "vorticity",
                               "force-history"};
    return names[static_cast<std::size_t>(view)];
}

const char *usage ()
{
    return "Kernos Aviator 0.0.5\n"
           "  --scenario "
           "cylinder|empty|channel|open-cylinder   --grid "
           "NX NY     "
           "     --domain WIDTH HEIGHT\n"
           "  --inlet uniform|parabolic U_MEAN   "
           "--outlet-pressure PA\n"
           "  --periodic x|y|xy   "
           "--pressure-preconditioner jacobi|multigrid\n"
           "  --density KG_M3             --viscosity PA_S "
           "     --dt SECONDS\n"
           "  --initial-velocity UX UY    --cylinder X Y R "
           "      --pressure-iterations N\n"
           "  --adaptive --min-dt SECONDS --adaptive-cfl "
           "FACTOR\n"
           "  --body-force AX AY          --top-wall-speed "
           "M_S\n"
           "  --headless                  --steps N        "
           "     --help\n"
           "  --window WIDTH HEIGHT      --framebuffer "
           "WIDTH HEIGHT\n"
           "  --visualisation "
           "velocity|vectors|streamlines|pressure\n"
           "                  "
           "surface-pressure|surface-shear|surface-"
           "normals\n"
           "                  "
           "pressure-traction|viscous-traction|total-"
           "force|vorticity|force-history\n"
           "  --vorticity-range PER_SECOND\n"
           "  --speed-range M_S           --pressure-range "
           "PA    --vector-interval CELLS\n"
           "  --diagnostics JSONL         --snapshot JSON  "
           "      --frame PPM\n"
           "  --surface-csv CSV\n"
           "  --probe ID X Y               --wake-probe ID "
           "X_PER_D Y_PER_D\n"
           "  --probe-label ID LABEL      --disable-probe "
           "ID\n";
}
} // namespace aviator
