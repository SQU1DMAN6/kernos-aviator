#include "aviator/visualisation.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <string_view>

namespace aviator
{
namespace
{
constexpr Colour background{12, 22, 34};
constexpr Colour panel{17, 31, 47};
constexpr Colour border{41, 61, 80};
constexpr Colour paper{230, 240, 246};
constexpr Colour muted{151, 176, 196};
constexpr Colour accent{102, 226, 213};
constexpr Colour solid{14, 22, 31};
constexpr Colour contact{255, 181, 95};
constexpr Colour exited{140, 172, 255};
constexpr Colour invalid{251, 109, 133};

constexpr std::array<std::uint64_t, 46> glyphs{
    0b01110'10001'10001'11111'10001'10001'10001ULL, // A
    0b11110'10001'10001'11110'10001'10001'11110ULL,
    0b01110'10001'10000'10000'10000'10001'01110ULL,
    0b11110'10001'10001'10001'10001'10001'11110ULL,
    0b11111'10000'10000'11110'10000'10000'11111ULL,
    0b11111'10000'10000'11110'10000'10000'10000ULL,
    0b01110'10001'10000'10111'10001'10001'01110ULL,
    0b10001'10001'10001'11111'10001'10001'10001ULL,
    0b01110'00100'00100'00100'00100'00100'01110ULL,
    0b00111'00010'00010'00010'10010'10010'01100ULL,
    0b10001'10010'10100'11000'10100'10010'10001ULL,
    0b10000'10000'10000'10000'10000'10000'11111ULL,
    0b10001'11011'10101'10101'10001'10001'10001ULL,
    0b10001'11001'10101'10011'10001'10001'10001ULL,
    0b01110'10001'10001'10001'10001'10001'01110ULL,
    0b11110'10001'10001'11110'10000'10000'10000ULL,
    0b01110'10001'10001'10001'10101'10010'01101ULL,
    0b11110'10001'10001'11110'10100'10010'10001ULL,
    0b01111'10000'10000'01110'00001'00001'11110ULL,
    0b11111'00100'00100'00100'00100'00100'00100ULL,
    0b10001'10001'10001'10001'10001'10001'01110ULL,
    0b10001'10001'10001'10001'10001'01010'00100ULL,
    0b10001'10001'10001'10101'10101'11011'10001ULL,
    0b10001'10001'01010'00100'01010'10001'10001ULL,
    0b10001'10001'01010'00100'00100'00100'00100ULL,
    0b11111'00001'00010'00100'01000'10000'11111ULL,
    0b01110'10001'10011'10101'11001'10001'01110ULL, // 0
    0b00100'01100'00100'00100'00100'00100'01110ULL,
    0b01110'10001'00001'00010'00100'01000'11111ULL,
    0b11110'00001'00001'01110'00001'00001'11110ULL,
    0b00010'00110'01010'10010'11111'00010'00010ULL,
    0b11111'10000'10000'11110'00001'00001'11110ULL,
    0b01110'10000'10000'11110'10001'10001'01110ULL,
    0b11111'00001'00010'00100'01000'01000'01000ULL,
    0b01110'10001'10001'01110'10001'10001'01110ULL,
    0b01110'10001'10001'01111'00001'00001'01110ULL,
    0b00000'00000'00000'00000'00000'00110'00110ULL, // .
    0b00000'00000'00000'01110'00000'00000'00000ULL,
    0b00000'00100'00100'11111'00100'00100'00000ULL,
    0b00001'00001'00010'00100'01000'10000'10000ULL,
    0b00000'00110'00110'00000'00110'00110'00000ULL,
    0b01110'01000'01000'01000'01000'01000'01110ULL,
    0b01110'00010'00010'00010'00010'00010'01110ULL,
    0b00000'00000'11111'00000'11111'00000'00000ULL,
    0b00000'00000'00000'00000'00000'00110'00100ULL,
    0};
constexpr std::string_view letters =
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789.-+/:[]=, ";

void text (
    Framebuffer &frame,
    int x,
    int y,
    std::string_view value,
    Colour colour,
    int scale
)
{
    for (char c : value)
    {
        if (c >= 'a' && c <= 'z')
            c = static_cast<char>(c - 'a' + 'A');
        const auto index = letters.find(c);
        if (index != std::string_view::npos)
        {
            const auto bits = glyphs[index];
            for (int row = 0; row < 7; ++row)
            {
                const unsigned pattern =
                    (bits >> (5 * (6 - row))) & 31;
                for (int col = 0; col < 5; ++col)
                    if (pattern & (16U >> col))
                        frame.rectangle({x + col * scale,
                                         y + row * scale,
                                         scale,
                                         scale},
                                        colour,
                                        true);
            }
        }
        x += 6 * scale;
    }
}

Colour between (
    Colour from, Colour to, double amount
)
{
    const auto channel =
        [&] (std::uint8_t a, std::uint8_t b)
    {
        return static_cast<std::uint8_t>(
            std::lround(std::lerp(a, b, amount))
        );
    };
    return {channel(from.r, to.r),
            channel(from.g, to.g),
            channel(from.b, to.b)};
}

Colour speed_colour (
    double speed
)
{
    constexpr std::array stops{Colour{24, 40, 66},
                               Colour{41, 86, 124},
                               Colour{34, 149, 154},
                               Colour{119, 206, 169},
                               Colour{251, 215, 123}};
    const double index =
        std::clamp(speed, 0.0, 1.0) * (stops.size() - 1);
    const auto left =
        std::min<std::size_t>(index, stops.size() - 2);
    return between(stops[left],
                   stops[left + 1],
                   index - left);
}

Colour pressure_colour (
    double pressure
)
{
    const auto middle = Colour{37, 49, 66};
    return between(middle,
                   pressure < 0 ? Colour{111, 168, 255}
                                : Colour{255, 148, 106},
                   std::min(1.0, std::abs(pressure)));
}

void projected_line (
    Framebuffer &frame,
    const Viewport &viewport,
    Vec2 a,
    Vec2 b,
    Colour colour
)
{
    const auto from = viewport.to_screen(a);
    const auto to = viewport.to_screen(b);
    frame.line(std::lround(from.x),
               std::lround(from.y),
               std::lround(to.x),
               std::lround(to.y),
               colour);
}

void draw_field (
    Framebuffer &frame,
    const Viewport &viewport,
    const Solver &solver,
    const Configuration &config,
    View view
)
{
    const auto &grid = solver.grid();
    const auto &layout = grid.layout();
    const auto [nx, ny] = layout.extent();
    const auto [dx, dy] = layout.spacing();
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const auto top_left =
                viewport.to_screen({i * dx, (j + 1) * dy});
            const auto bottom_right =
                viewport.to_screen({(i + 1) * dx, j * dy});
            const int x = std::ceil(top_left.x - 0.5);
            const int y = std::ceil(top_left.y - 0.5);
            const int right =
                std::ceil(bottom_right.x - 0.5);
            const int bottom =
                std::ceil(bottom_right.y - 0.5);
            if (right == x || bottom == y)
                continue;
            Colour colour = solid;
            if (grid.occupancy().fluid(i, j))
            {
                if (view == View::pressure)
                    colour = pressure_colour(
                        solver
                            .pressure()[layout.cell(i, j)] /
                        config.pressure_range
                    );
                else
                {
                    const auto velocity =
                        grid.cell_velocity(
                            solver.velocity(), i, j
                        );
                    colour = speed_colour(
                        std::hypot(velocity.x, velocity.y) /
                        config.speed_range
                    );
                }
            }
            frame.rectangle({x, y, right - x, bottom - y},
                            colour,
                            true);
        }
}

void draw_vectors (
    Framebuffer &frame,
    const Viewport &viewport,
    const Solver &solver,
    const Configuration &config
)
{
    const auto &grid = solver.grid();
    const auto [nx, ny] = grid.layout().extent();
    const auto [dx, dy] = grid.layout().spacing();
    const int interval = config.vector_interval;
    const double spacing = std::min(dx, dy) * interval;
    for (int j = interval / 2; j < ny; j += interval)
        for (int i = interval / 2; i < nx; i += interval)
        {
            if (!grid.occupancy().fluid(i, j))
                continue;
            const auto point = grid.layout().centre(i, j);
            const auto v =
                grid.cell_velocity(solver.velocity(), i, j);
            const double speed = std::hypot(v.x, v.y);
            if (speed <= 1e-10)
                continue;
            const double length =
                spacing * 0.85 *
                std::min(1.0, speed / config.speed_range);
            const auto trace = trace_segment(
                grid.occupancy(),
                point,
                {point.x + length * (v.x / speed),
                 point.y + length * (v.y / speed)}
            );
            const auto tip = trace.point;
            projected_line(
                frame, viewport, point, tip, paper
            );
            const Vec2 back{(tip.x - point.x) * 0.34,
                            (tip.y - point.y) * 0.34};
            projected_line(frame,
                           viewport,
                           tip,
                           {tip.x - back.x + 0.5 * back.y,
                            tip.y - back.y - 0.5 * back.x},
                           paper);
            projected_line(frame,
                           viewport,
                           tip,
                           {tip.x - back.x - 0.5 * back.y,
                            tip.y - back.y + 0.5 * back.x},
                           paper);
        }
}

void draw_streamlines (
    Framebuffer &frame,
    const Viewport &viewport,
    const Solver &solver
)
{
    const auto &grid = solver.grid();
    const auto [nx, ny] = grid.layout().extent();
    const auto [dx, dy] = grid.layout().spacing();
    const int stride_x = std::max(2, nx / 8);
    const int stride_y = std::max(2, ny / 5);
    const double spacing = 0.38 * std::min(dx, dy);
    for (int j = stride_y / 2; j < ny; j += stride_y)
        for (int i = stride_x / 2; i < nx; i += stride_x)
        {
            if (!grid.occupancy().fluid(i, j))
                continue;
            const auto seed = grid.layout().centre(i, j);
            for (const double direction : {1.0, -1.0})
            {
                auto point = seed;
                for (int step = 0; step < 110; ++step)
                {
                    const auto next =
                        streamline_step(grid,
                                        solver.velocity(),
                                        point,
                                        direction *
                                            spacing);
                    if (next.end != TraceEnd::invalid)
                        projected_line(frame,
                                       viewport,
                                       point,
                                       next.point,
                                       {157, 224, 227});
                    if (next.end != TraceEnd::complete)
                    {
                        const auto p =
                            viewport.to_screen(next.point);
                        const auto colour =
                            next.end == TraceEnd::solid
                                ? contact
                            : next.end == TraceEnd::outside
                                ? exited
                                : invalid;
                        frame.circle(std::lround(p.x),
                                     std::lround(p.y),
                                     2,
                                     colour,
                                     true);
                        break;
                    }
                    if (next.point.x == point.x &&
                        next.point.y == point.y)
                        break;
                    point = next.point;
                }
            }
        }
}

void diagnostics (
    Framebuffer &frame,
    const Solver &solver,
    const Configuration &config,
    Rect bounds,
    View view,
    FrameStatus status,
    int scale
)
{
    frame.rectangle(bounds, panel, true);
    frame.rectangle(bounds, border, false);
    const int left = bounds.x + 8 * scale;
    const int span = bounds.width - 16 * scale;
    int y = bounds.y + 10 * scale;
    const auto &report = solver.report();
    const auto &p = report.projection;
    const auto grid = solver.grid().layout().extent();
    char value[64];

    const auto label = [&] (std::string_view title)
    {
        text(frame, left, y, title, muted, scale);
        y += 10 * scale;
    };
    const auto line = [&] (std::string_view content,
                           Colour colour = paper)
    {
        text(frame, left, y, content, colour, scale);
        y += 12 * scale;
    };
    const auto section = [&] (std::string_view content)
    {
        text(frame, left, y, content, accent, scale);
        y += 14 * scale;
    };
    const auto divider = [&]
    {
        y += 3 * scale;
        frame.horizontal(left, left + span - 1, y, border);
        y += 10 * scale;
    };

    section("SIMULATION");
    label("TIME / STEP");
    std::snprintf(value,
                  sizeof(value),
                  "%.2f S / %.0f MS",
                  solver.time(),
                  config.dt * 1000);
    line(value);
    label("GRID / MAX SPEED");
    std::snprintf(value,
                  sizeof(value),
                  "%dX%d / %.3f",
                  grid.width,
                  grid.height,
                  report.maximum_speed);
    line(value);
    label("SPEED IN M/S");
    divider();

    section("PRESSURE SOLVE");
    label("MEAN / MAX DIV 1/S");
    std::snprintf(value,
                  sizeof(value),
                  "%.1E / %.1E",
                  p.after.mean_abs,
                  p.after.maximum_abs);
    line(value);
    std::snprintf(value,
                  sizeof(value),
                  "%d ITER / %s",
                  p.iterations,
                  p.converged ? "OK" : "FAILED");
    line(value, p.converged ? accent : invalid);
    divider();

    section("PRESENTATION");
    if (status.presented)
    {
        std::snprintf(value,
                      sizeof(value),
                      "%.0f FPS / %.1f MS",
                      status.frames_per_second,
                      status.frame_ms);
        line(value);
    }
    else
        line("FRAME CAPTURE", muted);
    line(status.paused ? "PAUSED" : "FIXED TIMESTEP",
         muted);
    divider();

    if (view == View::pressure)
        section("RELATIVE PRESSURE");
    else
        section("SPEED");
    for (int i = 0; i < span; ++i)
    {
        const double t =
            static_cast<double>(i) / std::max(1, span - 1);
        frame.vertical(y,
                       y + 5 * scale,
                       left + i,
                       view == View::pressure
                           ? pressure_colour(2 * t - 1)
                           : speed_colour(t));
    }
    y += 9 * scale;
    if (view == View::pressure)
        std::snprintf(value,
                      sizeof(value),
                      "-%.3G TO +%.3G PA",
                      config.pressure_range,
                      config.pressure_range);
    else
        std::snprintf(value,
                      sizeof(value),
                      "0 TO %.3G M/S",
                      config.speed_range);
    line(value);
    if (view == View::streamlines)
    {
        line("  SOLID CONTACT", contact);
        line("  DOMAIN EXIT", exited);
        line("  INVALID SAMPLE", invalid);
    }
}
} // namespace

Trace streamline_step (
    const Grid &grid,
    const Velocity &velocity,
    Vec2 point,
    double length
)
{
    const auto v = grid.sample_velocity(velocity, point);
    const double speed = std::hypot(v.x, v.y);
    if (!std::isfinite(speed) || !std::isfinite(length))
        return {point, TraceEnd::invalid};
    if (speed < 1e-10)
        return trace_segment(grid.occupancy(),
                             point,
                             point);
    const auto half = trace_segment(
        grid.occupancy(),
        point,
        {point.x + (v.x / speed) * length * 0.5,
         point.y + (v.y / speed) * length * 0.5}
    );
    if (half.end != TraceEnd::complete)
        return half;
    const auto mid =
        grid.sample_velocity(velocity, half.point);
    const double mid_speed = std::hypot(mid.x, mid.y);
    if (!std::isfinite(mid_speed))
        return {point, TraceEnd::invalid};
    if (mid_speed < 1e-10)
        return {point, TraceEnd::complete};
    return trace_segment(
        grid.occupancy(),
        point,
        {point.x + (mid.x / mid_speed) * length,
         point.y + (mid.y / mid_speed) * length}
    );
}

Visualisation::Visualisation (
    const Configuration &config
)
    : config_(config)
{
}

void Visualisation::draw (
    Framebuffer &frame,
    const Solver &solver,
    View view,
    FrameStatus status
) const
{
    const auto [width, height] = frame.extent();
    frame.clear(background);
    const int scale = std::clamp(
        std::min(width / 545, height / 350), 1, 3
    );
    const bool hud = width >= 540 && height >= 350;
    const int margin = hud ? 12 * scale : 0;
    const int panel_width = hud ? 128 * scale : 0;
    const int gap = hud ? 8 * scale : 0;
    const int top = hud ? 48 * scale : 0;
    const int plot_width =
        width - 2 * margin - gap - panel_width;
    const int plot_height = height - top - margin;
    const Rect plot{margin, top, plot_width, plot_height};
    const Viewport viewport(config_.domain, plot);
    frame.rectangle(plot, panel, true);
    draw_field(frame, viewport, solver, config_, view);
    if (view == View::vectors)
        draw_vectors(frame, viewport, solver, config_);
    if (view == View::streamlines)
        draw_streamlines(frame, viewport, solver);
    if (config_.cylinder)
    {
        const auto centre =
            viewport.to_screen(config_.centre);
        frame.circle(std::lround(centre.x),
                     std::lround(centre.y),
                     std::lround(config_.radius *
                                 viewport.scale()),
                     muted,
                     false);
    }
    frame.rectangle(viewport.pixels(), border, false);
    if (!hud)
        return;

    text(frame,
         margin,
         9 * scale,
         "KERNOS AVIATOR",
         paper,
         2 * scale);
    text(frame,
         margin + 177 * scale,
         14 * scale,
         config_.cylinder ? "ENCLOSED CYLINDER FLOW"
                          : "ENCLOSED FLOW",
         muted,
         scale);

    constexpr std::array labels{"1 VELOCITY",
                                "2 VECTORS",
                                "3 STREAMLINES",
                                "4 PRESSURE"};
    int x = margin;
    for (std::size_t i = 0; i < labels.size(); ++i)
    {
        const int size =
            (static_cast<int>(
                 std::string_view(labels[i]).size()
             ) * 6 +
             12) *
            scale;
        const bool selected =
            static_cast<std::size_t>(view) == i;
        frame.rectangle({x, 30 * scale, size, 14 * scale},
                        selected ? accent : panel,
                        true);
        text(frame,
             x + 6 * scale,
             33 * scale,
             labels[i],
             selected ? background : muted,
             scale);
        x += size + 4 * scale;
    }
    text(frame,
         width - 132 * scale,
         34 * scale,
         "SPACE PAUSE  ESC EXIT",
         muted,
         scale);

    diagnostics(frame,
                solver,
                config_,
                {margin + plot_width + gap,
                 top,
                 panel_width,
                 plot_height},
                view,
                status,
                scale);
}
} // namespace aviator
