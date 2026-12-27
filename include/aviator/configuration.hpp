#pragma once

#include <cstddef>
#include <stdexcept>
#include <string>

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
    pressure
};

struct Configuration
{
    Extent grid{64, 36};
    Vec2 domain{4.0, 2.25};
    double density = 1.0;
    double viscosity = 0.02;
    Vec2 initial_velocity{0.4, 0.0};
    Vec2 centre{1.25, 1.125};
    double radius = 0.25;
    double dt = 0.02;
    Extent window{1280, 720};
    Extent framebuffer{1280, 720};
    View view = View::velocity;
    double speed_range = 0.6;
    double pressure_range = 0.1;
    int vector_interval = 5;
    int pressure_iterations = 0;
    bool cylinder = true;
    bool headless = false;
    bool help = false;
    bool bounded = false;
    std::size_t steps = 100;
    std::string diagnostics;
    std::string snapshot;
    std::string frame;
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
const char *usage ();
} // namespace aviator
