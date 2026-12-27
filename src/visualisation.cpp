#include "aviator/visualisation.hpp"

#include "aviator/font.hpp"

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

void text (
    Framebuffer &frame,
    int x,
    int y,
    std::string_view value,
    Colour colour,
    BitmapFont font = BitmapFont::kernos_8x16
)
{
    draw_text(frame, x, y, value, {font, colour, {}});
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

double arrow_length (
    const Grid &grid,
    const Viewport &viewport,
    const Configuration &config
)
{
    const auto [dx, dy] = grid.layout().spacing();
    return std::min(0.85 * std::min(dx, dy) *
                        config.vector_interval,
                    80 / viewport.scale());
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
    const int interval = config.vector_interval;
    const double maximum_length =
        arrow_length(grid, viewport, config);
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
                maximum_length *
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
    int vector_pixels
)
{
    frame.rectangle(bounds, panel, true);
    frame.rectangle(bounds, border, false);
    const int left = bounds.x + 12;
    const int span = bounds.width - 24;
    int y = bounds.y + 10;
    int bottom = bounds.y + bounds.height - 8;
    const auto &report = solver.report();
    const auto &p = report.projection;
    const auto grid = solver.grid().layout().extent();
    char value[72];

    const auto line = [&] (std::string_view content,
                           Colour colour = paper)
    {
        if (y + 16 <= bottom)
            text(frame, left, y, content, colour);
        y += 20;
    };
    const auto divider = [&]
    {
        y += 3;
        if (y <= bottom)
            frame.horizontal(
                left, left + span - 1, y, border
            );
        y += 11;
    };

    line(view == View::pressure ? "Relative pressure (Pa)"
                                : "Air speed (m/s)",
         accent);
    if (y + 10 <= bottom)
        for (int i = 0; i < span; ++i)
        {
            const double t = static_cast<double>(i) /
                             std::max(1, span - 1);
            frame.vertical(y,
                           y + 9,
                           left + i,
                           view == View::pressure
                               ? pressure_colour(2 * t - 1)
                               : speed_colour(t));
        }
    y += 14;
    if (view == View::pressure)
        std::snprintf(value,
                      sizeof(value),
                      "%-.3g     0     %+.3g",
                      -config.pressure_range,
                      config.pressure_range);
    else
        std::snprintf(value,
                      sizeof(value),
                      "0  to  %.3g m/s",
                      config.speed_range);
    line(value);

    if (view == View::vectors)
    {
        line("Velocity vectors", accent);
        line("Arrow points with flow");
        if (y + 16 <= bottom)
        {
            frame.horizontal(
                left, left + vector_pixels, y + 8, paper
            );
            frame.line(left + vector_pixels - 5,
                       y + 4,
                       left + vector_pixels,
                       y + 8,
                       paper);
            frame.line(left + vector_pixels - 5,
                       y + 12,
                       left + vector_pixels,
                       y + 8,
                       paper);
        }
        y += 20;
        std::snprintf(value,
                      sizeof(value),
                      "Full arrow = %.3g m/s",
                      config.speed_range);
        line(value);
        line("Capped at scale limit", muted);
        line("Trimmed at walls", muted);
    }
    if (view == View::streamlines)
    {
        line("Instantaneous flow lines", accent);
        line("Solid contact", contact);
        line("Domain exit", exited);
        line("Invalid sample", invalid);
    }
    divider();

    if (const auto &flow = report.channel)
    {
        line("Volume flux per depth", accent);
        std::snprintf(value,
                      sizeof(value),
                      "In  %.4f m2/s",
                      flow->inlet_flux);
        line(value);
        std::snprintf(value,
                      sizeof(value),
                      "Out %.4f m2/s",
                      flow->outlet_flux);
        line(value);
        if (flow->backflow_steps)
        {
            std::snprintf(value,
                          sizeof(value),
                          "Backflow %.3g m2/s",
                          flow->backflow);
            line(value, contact);
        }
        divider();
    }

    line("Numerical diagnostics", accent);
    std::snprintf(value,
                  sizeof(value),
                  "Peak speed %.3f m/s",
                  report.maximum_speed);
    line(value);
    std::snprintf(value,
                  sizeof(value),
                  "%.2f s  |  dt %.3g s",
                  solver.time(),
                  config.dt);
    line(value);
    std::snprintf(value,
                  sizeof(value),
                  "Grid %d x %d",
                  grid.width,
                  grid.height);
    line(value);
    std::snprintf(value,
                  sizeof(value),
                  "Max div %.2e 1/s",
                  p.after.maximum_abs);
    line(value);
    std::snprintf(value,
                  sizeof(value),
                  "Mean div %.2e 1/s",
                  p.after.mean_abs);
    line(value);
    std::snprintf(value,
                  sizeof(value),
                  "Pressure %d iter / %s",
                  p.iterations,
                  p.converged ? "OK" : "failed");
    line(value, p.converged ? paper : invalid);
    if (status.presented)
    {
        std::snprintf(value,
                      sizeof(value),
                      "%.0f fps  |  %.1f ms",
                      status.frames_per_second,
                      status.frame_ms);
        line(value, muted);
    }
    line(status.paused ? "Paused" : "Fixed timestep",
         muted);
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
    const bool hud = width >= 600 && height >= 340;
    const int margin = hud ? 16 : 0;
    const int panel_width =
        hud ? std::clamp(width / 4, 228, 300) : 0;
    const int gap = hud ? 12 : 0;
    const int top = hud ? 86 : 0;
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
         10,
         "Kernos Aviator",
         paper,
         BitmapFont::kernos_16x32);
    text(frame,
         margin + 244,
         19,
         config_.boundary.channel
             ? (config_.cylinder ? "Sustained cylinder flow"
                                 : "Unobstructed channel")
             : (config_.cylinder ? "Enclosed cylinder flow"
                                 : "Enclosed flow"),
         muted);

    constexpr std::array labels{"1 Air speed",
                                "2 Velocity vectors",
                                "3 Streamlines",
                                "4 Pressure"};
    int x = margin;
    for (std::size_t i = 0; i < labels.size(); ++i)
    {
        const int size =
            static_cast<int>(
                std::string_view(labels[i]).size()
            ) * 8 +
            16;
        const bool selected =
            static_cast<std::size_t>(view) == i;
        frame.rectangle({x, 50, size, 26},
                        selected ? accent : panel,
                        true);
        text(frame,
             x + 8,
             55,
             labels[i],
             selected ? background : muted);
        x += size + 6;
    }
    if (width > x + 184)
        text(frame,
             width - 184,
             55,
             "Space pause  Esc exit",
             muted);

    if (config_.boundary.channel)
    {
        const auto field = viewport.pixels();
        if (field.y - top >= 44 && field.width >= 360)
        {
            frame.vertical(field.y,
                           field.y + field.height - 1,
                           field.x,
                           accent);
            frame.vertical(field.y,
                           field.y + field.height - 1,
                           field.x + field.width - 1,
                           exited);
            text(frame,
                 field.x + 4,
                 field.y - 24,
                 "Inlet",
                 accent);
            text(frame,
                 field.x + field.width - 56,
                 field.y - 24,
                 "Outlet",
                 exited);
            text(frame,
                 field.x + (field.width - 160) / 2,
                 field.y - 24,
                 "Stationary wall",
                 muted);
            text(frame,
                 field.x + (field.width - 160) / 2,
                 field.y + field.height + 8,
                 "Stationary wall",
                 muted);
        }
    }
    const int arrow_pixels = static_cast<int>(std::lround(
        arrow_length(solver.grid(), viewport, config_) *
        viewport.scale()
    ));
    diagnostics(
        frame,
        solver,
        config_,
        {margin + plot_width + gap,
         top,
         panel_width,
         plot_height},
        view,
        status,
        std::clamp(arrow_pixels, 1, panel_width - 26)
    );
}
} // namespace aviator
