#pragma once

#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace aviator
{
struct Vec2
{
    double x{};
    double y{};
};

struct Extent
{
    int width;
    int height;
};

struct Rect
{
    int x, y, width, height;
};

enum class View
{
    velocity,
    vectors,
    streamlines,
    pressure,
    surface_pressure,
    surface_shear,
    surface_normals,
    pressure_traction,
    viscous_traction,
    total_force,
    vorticity,
    force_history
};

enum class Preconditioner
{
    jacobi,
    multigrid
};

inline constexpr std::string_view version = "0.0.5";

enum class Inlet
{
    uniform,
    parabolic
};

struct Boundary
{
    bool channel{};
    bool periodic_x{};
    bool periodic_y{};
    Inlet inlet = Inlet::parabolic;
    double inlet_mean = 0.4;
    double outlet_pressure{};
    bool channel_rest{};
    double top_wall_speed{};
};

struct ProbeConfiguration
{
    std::string id, label;
    Vec2 position;
    bool enabled = true;
    bool cylinder_relative{};
};

struct Configuration
{
    Extent grid{64, 36};
    Vec2 domain{4.0, 2.25};
    double density = 1.0;
    double viscosity = 0.02;
    Vec2 initial_velocity{0.4, 0.0};
    Vec2 body_force{};
    Vec2 centre{1.25, 1.125};
    double radius = 0.25;
    double dt = 0.02;
    double minimum_dt{};
    double adaptive_cfl = .75;
    bool adaptive{};
    Extent window{1280, 720};
    Extent framebuffer{1280, 720};
    View view = View::velocity;
    double speed_range = 0.6;
    double pressure_range = 0.1;
    double vorticity_range{};
    int vector_interval = 5;
    int pressure_iterations = 0;
    Preconditioner preconditioner = Preconditioner::jacobi;
    Boundary boundary;
    bool cylinder = true;
    bool headless = false;
    bool help = false;
    bool bounded = false;
    std::size_t steps = 100;
    std::vector<ProbeConfiguration> probes;
    std::string diagnostics;
    std::string snapshot;
    std::string surface_csv;
    std::string frame;
    std::string force_history, probe_history,
        energy_history;
    std::size_t history_every = 1;
    bool snapshot_diagnostics{};
};

struct ConfigurationError : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

struct NumericalError : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

Configuration parse_configuration (int argc, char **argv);
void validate (const Configuration &config);
const char *scenario_name (const Configuration &config);
const char *view_name (View view);
const char *usage ();
} // namespace aviator
