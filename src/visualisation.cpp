#include "aviator/visualisation.hpp"

#include "aviator/font.hpp"
#include "aviator/measurements.hpp"
#include "aviator/surface.hpp"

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

Trace trace_flow (
    const Grid &grid, Vec2 from, Vec2 to
)
{
    if (const auto *cut = grid.cut_geometry())
    {
        const auto &circle = cut->cylinder();
        const Vec2 start{from.x - circle.centre().x,
                         from.y - circle.centre().y};
        const Vec2 delta{to.x - from.x, to.y - from.y};
        const double a =
            delta.x * delta.x + delta.y * delta.y;
        const double b =
            start.x * delta.x + start.y * delta.y;
        const double c = start.x * start.x +
                         start.y * start.y -
                         circle.radius() * circle.radius();
        if (c <= 0)
            return {from, TraceEnd::solid};
        const double determinant = b * b - a * c;
        if (a > 0 && b < 0 && determinant >= 0)
        {
            const double hit =
                c / (-b + std::sqrt(determinant));
            if (hit <= 1)
                return {{from.x + hit * delta.x,
                         from.y + hit * delta.y},
                        TraceEnd::solid};
        }
    }
    return trace_segment(grid.occupancy(), from, to);
}

void arrow (
    Framebuffer &frame,
    const Viewport &viewport,
    Vec2 point,
    Vec2 tip,
    Colour colour
)
{
    projected_line(frame, viewport, point, tip, colour);
    const Vec2 back{(tip.x - point.x) * .34,
                    (tip.y - point.y) * .34};
    projected_line(frame,
                   viewport,
                   tip,
                   {tip.x - back.x + .5 * back.y,
                    tip.y - back.y - .5 * back.x},
                   colour);
    projected_line(frame,
                   viewport,
                   tip,
                   {tip.x - back.x - .5 * back.y,
                    tip.y - back.y + .5 * back.x},
                   colour);
}

void draw_field (
    Framebuffer &frame,
    const Viewport &viewport,
    const Solver &solver,
    const Configuration &config,
    View view,
    std::span<const double> curl,
    double curl_scale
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
                if (view == View::vorticity)
                {
                    const double value =
                        curl[layout.cell(i, j)];
                    colour =
                        std::isfinite(value)
                            ? pressure_colour(value /
                                              curl_scale)
                            : Colour{99, 106, 112};
                }
                else if (view == View::pressure)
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
            const Vec2 tip{point.x + length * v.x / speed,
                           point.y + length * v.y / speed};
            arrow(frame,
                  viewport,
                  point,
                  trace_flow(grid, point, tip).point,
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

void draw_surface (
    Framebuffer &frame,
    Rect plot,
    Rect details,
    bool hud,
    const Solver &solver,
    const Configuration &config,
    View view
)
{
    const auto loads = measure_surface(solver, config);
    const std::array titles{"Surface pressure (Pa)",
                            "Wall shear (Pa)",
                            "Surface normals",
                            "Pressure traction (Pa)",
                            "Viscous traction (Pa)",
                            "Total traction (Pa)"};
    const auto title =
        titles[static_cast<int>(view) -
               static_cast<int>(View::surface_pressure)];
    if (loads.samples.empty())
    {
        text(frame,
             plot.x + 12,
             plot.y + 12,
             "No cylinder surface",
             muted);
        return;
    }
    const double size = 4 * config.radius;
    const Viewport viewport({size, size}, plot);
    const Vec2 shift{size / 2 - config.centre.x,
                     size / 2 - config.centre.y};
    const auto local = [&] (Vec2 point)
    { return Vec2{point.x + shift.x, point.y + shift.y}; };
    const auto traction =
        [view] (const SurfaceSample &sample)
    {
        if (view == View::surface_normals)
            return sample.normal;
        if (view == View::pressure_traction)
            return sample.pressure_traction;
        if (view == View::viscous_traction)
            return sample.viscous_traction;
        return sample.total_traction;
    };
    const bool scalar = view == View::surface_pressure ||
                        view == View::surface_shear;
    const auto value = [view] (const SurfaceSample &sample)
    {
        return view == View::surface_pressure
                   ? sample.pressure
                   : sample.shear;
    };
    double maximum = 0;
    for (const auto &sample : loads.samples)
        maximum =
            std::max(maximum,
                     scalar
                         ? std::abs(value(sample))
                         : std::hypot(traction(sample).x,
                                      traction(sample).y));
    const double safe_scale = maximum > 0 ? maximum : 1;
    if (solver.grid().cut_geometry())
    {
        const auto centre =
            viewport.to_screen(local(config.centre));
        frame.circle(std::lround(centre.x),
                     std::lround(centre.y),
                     std::lround(config.radius *
                                 viewport.scale()),
                     solid,
                     true);
    }
    double arrow_spacing = 0;
    for (const auto &sample : loads.samples)
    {
        const auto start = local(sample.start),
                   end = local(sample.end);
        if (scalar)
        {
            const auto colour =
                pressure_colour(value(sample) / safe_scale);
            for (int offset = -1; offset <= 1; ++offset)
                projected_line(
                    frame,
                    viewport,
                    {start.x + offset * sample.normal.x /
                                   viewport.scale(),
                     start.y + offset * sample.normal.y /
                                   viewport.scale()},
                    {end.x + offset * sample.normal.x /
                                 viewport.scale(),
                     end.y + offset * sample.normal.y /
                                 viewport.scale()},
                    colour
                );
            continue;
        }
        projected_line(frame, viewport, start, end, muted);
        arrow_spacing += sample.length * viewport.scale();
        if (arrow_spacing < 11)
            continue;
        arrow_spacing = 0;
        const auto t = traction(sample);
        const auto p = local(sample.centre);
        const double scale =
            .52 * config.radius / safe_scale;
        arrow(frame,
              viewport,
              p,
              {p.x + t.x * scale, p.y + t.y * scale},
              accent);
    }
    if (view == View::total_force)
    {
        const double force =
            std::hypot(loads.total_force.x,
                       loads.total_force.y);
        if (force > 0)
        {
            const auto p = local(config.centre);
            const double scale =
                .68 * config.radius / force;
            arrow(frame,
                  viewport,
                  p,
                  {p.x + loads.total_force.x * scale,
                   p.y + loads.total_force.y * scale},
                  contact);
        }
    }
    if (!hud)
        return;
    frame.rectangle(details, panel, true);
    frame.rectangle(details, border, false);
    int y = details.y + 12;
    const int x = details.x + 12;
    const auto line = [&] (std::string_view content,
                           Colour colour = paper)
    {
        if (y + 16 <= details.y + details.height - 8)
            text(frame, x, y, content, colour);
        y += 21;
    };
    char buffer[96];
    line(title, accent);
    if (scalar)
    {
        const int span = details.width - 24;
        if (y + 14 <= details.y + details.height)
            for (int i = 0; i < span; ++i)
                frame.vertical(y,
                               y + 12,
                               x + i,
                               pressure_colour(
                                   2.0 * i / (span - 1) - 1
                               ));
        y += 20;
        std::snprintf(buffer,
                      sizeof(buffer),
                      "%+.3g    0    %+.3g",
                      -maximum,
                      maximum);
        line(buffer);
        line(view == View::surface_shear
                 ? "Positive = anticlockwise"
                 : (config.boundary.channel
                        ? "Relative to outlet"
                        : "Relative to mean"),
             muted);
    }
    else if (view == View::surface_normals)
        line("Points into fluid");
    else
    {
        std::snprintf(buffer,
                      sizeof(buffer),
                      "Full arrow = %.3g Pa",
                      maximum);
        line(buffer);
        line("Traction on the solid", muted);
    }
    y += 13;
    line("Integrated load (N/m)", accent);
    if (view == View::total_force)
        line("Gold arrow = resultant", contact);
    std::snprintf(buffer,
                  sizeof(buffer),
                  "Drag (+x) %+.4g",
                  loads.total_force.x);
    line(buffer);
    std::snprintf(buffer,
                  sizeof(buffer),
                  "Lift (+y) %+.4g",
                  loads.total_force.y);
    line(buffer);
    if (loads.coefficients)
    {
        std::snprintf(buffer,
                      sizeof(buffer),
                      "CD %+.4g   CL %+.4g",
                      loads.coefficients->x,
                      loads.coefficients->y);
        line(buffer);
    }
    y += 13;
    line(solver.grid().cut_geometry()
             ? "Experimental cut-cell"
             : "Cell-centre geometry",
         muted);
    std::snprintf(
        buffer, sizeof(buffer), "Time %.3f s", solver.time()
    );
    line(buffer, muted);
    line("5 Pressure   6 Shear");
    line("7 Normals    8 Pressure tr.");
    line("9 Viscous tr.  0 Total tr.");
}

void draw_force_history (
    Framebuffer &frame,
    Rect plot,
    Rect details,
    bool hud,
    const Measurements &measurements
)
{
    const auto &points = measurements.forces();
    text(frame,
         plot.x + 12,
         plot.y + 12,
         "Surface-force history (N/m)",
         accent);
    if (points.size() < 2 || plot.width < 190 ||
        plot.height < 152)
    {
        text(frame,
             plot.x + 12,
             plot.y + 34,
             "Waiting for accepted force samples",
             muted);
        return;
    }
    const auto first = points.front().time,
               last = points.back().time;
    const std::array colours{contact, exited, accent};
    char label[64];
    for (int axis = 0; axis < 2; ++axis)
    {
        const auto component = [axis] (Vec2 v)
        { return axis == 0 ? v.x : v.y; };
        double scale = 0;
        for (const auto &p : points)
            scale =
                std::max({scale,
                          std::abs(component(p.pressure)),
                          std::abs(component(p.viscous)),
                          std::abs(component(p.total))});
        const double range = scale > 0 ? scale : 1;
        const int h = (plot.height - 48) / 2 - 12;
        const int y = plot.y + 47 + axis * (h + 12);
        const int left = plot.x + 88,
                  right = plot.x + plot.width - 14;
        const int mid = y + h / 2;
        frame.horizontal(left, right, mid, border);
        std::snprintf(label,
                      sizeof(label),
                      "%s",
                      axis == 0 ? "Drag +x" : "Lift +y");
        text(frame, plot.x + 12, y, label, paper);
        std::snprintf(label, sizeof(label), "+%.3g", range);
        text(frame, plot.x + 12, y + 20, label, muted);
        std::snprintf(label, sizeof(label), "-%.3g", range);
        text(frame, plot.x + 12, y + h - 16, label, muted);
        const auto location =
            [&] (const ForceSample &p, Vec2 f)
        {
            return std::array{
                left + static_cast<int>(std::lround(
                           (right - left) *
                           (p.time - first) / (last - first)
                       )),
                mid - static_cast<int>(std::lround(
                          .46 * h * component(f) / range
                      ))};
        };
        for (std::size_t i = 1; i < points.size(); ++i)
        {
            const auto &a = points[i - 1], &b = points[i];
            const std::array start{
                a.pressure, a.viscous, a.total},
                end{b.pressure, b.viscous, b.total};
            for (std::size_t curve = 0;
                 curve < colours.size();
                 ++curve)
            {
                const auto [x0, y0] =
                    location(a, start[curve]);
                const auto [x1, y1] =
                    location(b, end[curve]);
                frame.line(x0, y0, x1, y1, colours[curve]);
            }
        }
    }
    if (!hud)
        return;
    frame.rectangle(details, panel, true);
    frame.rectangle(details, border, false);
    text(frame,
         details.x + 12,
         details.y + 12,
         "Pressure force",
         colours[0]);
    text(frame,
         details.x + 12,
         details.y + 34,
         "Viscous force",
         colours[1]);
    text(frame,
         details.x + 12,
         details.y + 56,
         "Total force",
         colours[2]);
    std::snprintf(
        label, sizeof(label), "%.3g to %.3g s", first, last
    );
    text(
        frame, details.x + 12, details.y + 89, label, muted
    );
}

void draw_probes (
    Framebuffer &frame,
    const Viewport &viewport,
    Rect details,
    bool hud,
    const Probes &probes,
    Vec2 domain,
    View view,
    double scale,
    std::size_t saturated,
    bool fixed_scale
)
{
    int y = details.y + 44;
    if (hud)
    {
        frame.rectangle(details, panel, true);
        frame.rectangle(details, border, false);
        text(frame,
             details.x + 12,
             details.y + 12,
             "World-space probes",
             accent);
    }
    if (hud && view == View::vorticity)
    {
        char line[64];
        std::snprintf(
            line, sizeof(line), "Curl +/- %.3g 1/s", scale
        );
        text(frame, details.x + 12, y, line, paper);
        const int x = details.x + 12,
                  span = details.width - 24;
        for (int k = 0; k < span; ++k)
            frame.vertical(
                y + 20,
                y + 27,
                x + k,
                pressure_colour(2.0 * k / (span - 1) - 1)
            );
        text(
            frame, x, y + 32, "Blue -   0   + amber", muted
        );
        text(frame, x, y + 50, "Grey: unavailable", muted);
        if (fixed_scale)
        {
            std::snprintf(line,
                          sizeof(line),
                          "%zu cells beyond scale",
                          saturated);
            text(frame, x, y + 68, line, muted);
            y += 18;
        }
        y += 76;
    }
    for (std::size_t i = 0; i < probes.locations().size();
         ++i)
    {
        const auto &p = probes.locations()[i];
        const auto &s = probes.samples()[i];
        const Colour colour = s.status == ProbeStatus::valid
                                  ? accent
                                  : contact;
        if (s.status != ProbeStatus::disabled &&
            p.position.x >= 0 && p.position.x <= domain.x &&
            p.position.y >= 0 && p.position.y <= domain.y)
        {
            const auto point =
                viewport.to_screen(p.position);
            const int x = std::lround(point.x),
                      screen_y = std::lround(point.y);
            frame.circle(x, screen_y, 5, colour, false);
            frame.horizontal(
                x - 3, x + 3, screen_y, colour
            );
            frame.vertical(
                screen_y - 3, screen_y + 3, x, colour
            );
            text(frame,
                 x + 8,
                 screen_y - 18,
                 std::string_view(p.id).substr(0, 16),
                 paper);
        }
        if (!hud || y + 78 > details.y + details.height)
            continue;
        const int x = details.x + 12;
        const auto label =
            std::string_view(p.label.empty() ? p.id
                                             : p.label);
        text(frame,
             x,
             y,
             label.substr(0, (details.width - 24) / 8),
             colour);
        char row[64];
        if (s.status == ProbeStatus::valid)
        {
            std::snprintf(row,
                          sizeof(row),
                          "u %.3g  v %.3g m/s",
                          s.u,
                          s.v);
            text(frame, x, y + 18, row, paper);
            std::snprintf(
                row, sizeof(row), "Speed %.3g m/s", s.speed
            );
            text(frame, x, y + 36, row, paper);
            std::snprintf(
                row, sizeof(row), "p %.3g Pa", s.pressure
            );
            text(frame, x, y + 54, row, paper);
            std::snprintf(row,
                          sizeof(row),
                          "Curl %.3g 1/s",
                          s.vorticity);
            text(frame, x, y + 72, row, paper);
        }
        else
            text(frame,
                 x,
                 y + 18,
                 probe_status_name(s.status),
                 muted);
        y += 98;
    }
}

void diagnostics (
    Framebuffer &frame,
    const Solver &solver,
    const Configuration &config,
    Rect bounds,
    View view,
    FrameStatus status,
    int vector_pixels,
    double curl_scale,
    std::size_t saturated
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

    const bool signed_field =
        view == View::vorticity || view == View::pressure;
    const double range = view == View::vorticity
                             ? curl_scale
                             : config.pressure_range;
    line(view == View::vorticity  ? "Vorticity (1/s)"
         : view == View::pressure ? "Relative pressure (Pa)"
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
                           signed_field
                               ? pressure_colour(2 * t - 1)
                               : speed_colour(t));
        }
    y += 14;
    if (signed_field)
    {
        if (y + 16 <= bottom)
        {
            std::snprintf(
                value, sizeof(value), "%-.3g", -range
            );
            text(frame, left, y, value, paper);
            text(frame, left + span / 2 - 4, y, "0", paper);
            std::snprintf(
                value, sizeof(value), "%+.3g", range
            );
            text(frame,
                 left + span -
                     8 * static_cast<int>(
                             std::string_view(value).size()
                         ),
                 y,
                 value,
                 paper);
        }
        y += 20;
    }
    else
    {
        std::snprintf(value,
                      sizeof(value),
                      "0  to  %.3g m/s",
                      config.speed_range);
        line(value);
    }

    if (view == View::vorticity)
    {
        line("Positive: anticlockwise");
        line("Grey: unsupported stencil", muted);
        if (config.vorticity_range > 0)
        {
            std::snprintf(value,
                          sizeof(value),
                          "%zu cells beyond scale",
                          saturated);
            line(value);
        }
    }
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
        return trace_flow(grid, point, point);
    const auto half = trace_flow(
        grid,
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
    return trace_flow(
        grid,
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
    FrameStatus status,
    const Measurements &measurements,
    bool show_probes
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
    const Rect details{margin + plot_width + gap,
                       top,
                       panel_width,
                       plot_height};
    const bool surface_view =
        view >= View::surface_pressure &&
        view <= View::total_force;
    double curl_scale = config_.vorticity_range;
    double curl_peak = 0;
    std::size_t saturated = 0;
    std::span<const double> curl;
    if (view == View::vorticity)
    {
        curl = measurements.vorticity();
        for (const auto value : curl)
            if (std::isfinite(value))
            {
                curl_peak =
                    std::max(curl_peak, std::abs(value));
                saturated += curl_scale > 0 &&
                             std::abs(value) > curl_scale;
            }
        if (curl_scale == 0)
            curl_scale = curl_peak > 0 ? curl_peak : 1;
    }
    if (view == View::force_history)
        draw_force_history(
            frame, plot, details, hud, measurements
        );
    else if (surface_view)
        draw_surface(
            frame, plot, details, hud, solver, config_, view
        );
    else
    {
        draw_field(frame,
                   viewport,
                   solver,
                   config_,
                   view,
                   curl,
                   curl_scale);
        if (config_.cylinder &&
            solver.grid().cut_geometry())
        {
            const auto centre =
                viewport.to_screen(config_.centre);
            frame.circle(std::lround(centre.x),
                         std::lround(centre.y),
                         std::lround(config_.radius *
                                     viewport.scale()),
                         solid,
                         true);
        }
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
        if (show_probes && measurements.probes())
            draw_probes(frame,
                        viewport,
                        details,
                        hud,
                        *measurements.probes(),
                        config_.domain,
                        view,
                        curl_scale,
                        saturated,
                        config_.vorticity_range > 0);
    }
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
         solver.grid().cut_geometry()
             ? "Experimental cut-cell channel"
         : config_.boundary.channel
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
    if (width > x + 142)
        text(frame,
             x + 5,
             55,
             "5-0 Surface views",
             surface_view ? accent : muted);
    if (width > x + 340)
        text(frame,
             width - 216,
             55,
             "V Curl  P Probes  F Force",
             muted);

    if (surface_view || view == View::force_history)
        return;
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
    if (show_probes && measurements.probes())
        return;
    const int arrow_pixels = static_cast<int>(std::lround(
        arrow_length(solver.grid(), viewport, config_) *
        viewport.scale()
    ));
    diagnostics(
        frame,
        solver,
        config_,
        details,
        view,
        status,
        std::clamp(arrow_pixels, 1, panel_width - 26),
        curl_scale,
        saturated
    );
}
} // namespace aviator
