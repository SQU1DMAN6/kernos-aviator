#include "aviator/probes.hpp"
#include "aviator/cut_geometry.hpp"

#include <algorithm>

namespace aviator
{
namespace
{
bool clear_path (
    const Grid &grid, Vec2 a, Vec2 b
)
{
    return grid.geometry().trace(a, b, true).end ==
           TraceEnd::complete;
}

bool clear_rectangle (
    const Grid &grid, Vec2 low, Vec2 high
)
{
    const auto &circle = grid.geometry().cylinder();
    if (!circle)
        return true;
    auto c = circle->centre();
    const auto domain = grid.layout().domain();
    if (grid.boundary().periodic_x)
        c.x += domain.x *
               std::round(((low.x + high.x) / 2 - c.x) /
                          domain.x);
    if (grid.boundary().periodic_y)
        c.y += domain.y *
               std::round(((low.y + high.y) / 2 - c.y) /
                          domain.y);
    const Vec2 nearest{std::clamp(c.x, low.x, high.x),
                       std::clamp(c.y, low.y, high.y)};
    return std::hypot(nearest.x - c.x, nearest.y - c.y) >=
           circle->radius();
}

double snap_index (
    double coordinate
)
{
    const double nearest = std::round(coordinate);
    return std::abs(coordinate - nearest) <=
                   16 *
                       std::numeric_limits<
                           double>::epsilon() *
                       std::max(1., std::abs(coordinate))
               ? nearest
               : coordinate;
}
} // namespace

const char *probe_status_name (
    ProbeStatus status
)
{
    constexpr std::array names{"valid",
                               "outside-domain",
                               "inside-solid",
                               "insufficient-support",
                               "disabled"};
    return names[static_cast<std::size_t>(status)];
}

double Probes::Stencil::evaluate (
    std::span<const double> values
) const
{
    if (!valid)
        return unavailable;
    double value = 0;
    for (std::size_t k = 0; k < weight.size(); ++k)
        if (weight[k] > 0)
            value += weight[k] * values[index[k]];
    return value;
}

Probes::Probes (
    const Grid &grid,
    const Configuration &config,
    const FlowField &field
)
{
    const auto &layout = grid.layout();
    const auto [dx, dy] = layout.spacing();
    const auto [width, height] = layout.domain();
    const auto &boundary = grid.boundary();
    for (const auto &probe : config.probes)
    {
        auto p = probe.position;
        if (probe.cylinder_relative)
            p = {config.centre.x + 2 * config.radius * p.x,
                 config.centre.y + 2 * config.radius * p.y};
        locations_.push_back({probe.id, probe.label, p});
        auto &support = support_.emplace_back();
        support.status = ProbeStatus::insufficient_support;
        if (!probe.enabled)
            support.status = ProbeStatus::disabled;
        else if (p.x < 0 || p.x > width || p.y < 0 ||
                 p.y > height)
            support.status = ProbeStatus::outside_domain;
        else
        {
            if (boundary.periodic_x && p.x == width)
                p.x = 0;
            if (boundary.periodic_y && p.y == height)
                p.y = 0;
            if (grid.geometry().solid_at(p))
                support.status = ProbeStatus::inside_solid;
            else
                for (int component = 0; component < 4;
                     ++component)
                {
                    const auto *face =
                        component < 2
                            ? &grid.faces(
                                  static_cast<Component>(
                                      component
                                  )
                              )
                            : nullptr;
                    const Vec2 offset =
                        face ? face->offset : Vec2{.5, .5};
                    const double x = snap_index(p.x / dx -
                                                offset.x),
                                 y = snap_index(p.y / dy -
                                                offset.y);
                    const int i0 = static_cast<int>(
                                  std::floor(x)
                              ),
                              j0 = static_cast<int>(
                                  std::floor(y)
                              );
                    auto &stencil =
                        support.fields[component];
                    stencil.valid = true;
                    Vec2 low = p, high = p;
                    for (int k = 0; k < 4; ++k)
                    {
                        const int i = i0 + k % 2,
                                  j = j0 + k / 2;
                        stencil.weight[k] =
                            (k % 2 ? x - i0
                                   : 1 - (x - i0)) *
                            (k / 2 ? y - j0 : 1 - (y - j0));
                        if (stencil.weight[k] == 0)
                            continue;
                        const Vec2 sample{
                            (i + offset.x) * dx,
                            (j + offset.y) * dy};
                        low = {std::min(low.x, sample.x),
                               std::min(low.y, sample.y)};
                        high = {std::max(high.x, sample.x),
                                std::max(high.y, sample.y)};
                        if (!clear_path(grid, p, sample))
                        {
                            stencil.valid = false;
                            break;
                        }
                        if (face)
                        {
                            if (regular_velocity_face(
                                    grid,
                                    static_cast<Component>(
                                        component
                                    ),
                                    i,
                                    j
                                ))
                            {
                                stencil.index[k] =
                                    face->index(i, j);
                                continue;
                            }
                        }
                        else
                        {
                            const auto [ci, cj] =
                                grid.cell_coordinates(i, j);
                            const bool available =
                                component == 2
                                    ? regular_fluid_cell(
                                          grid, ci, cj
                                      )
                                    : grid.fluid(ci, cj) &&
                                          !grid.geometry()
                                               .solid_at(
                                                   layout.centre(
                                                       ci,
                                                       cj
                                                   )
                                               ) &&
                                          field.support()
                                                  [layout.cell(
                                                      ci, cj
                                                  )] !=
                                              GradientSupport::
                                                  unavailable;
                            if (available)
                            {
                                stencil.index[k] =
                                    layout.cell(ci, cj);
                                continue;
                            }
                        }
                        stencil.valid = false;
                        break;
                    }
                    if (stencil.valid)
                        stencil.valid = clear_rectangle(
                            grid, low, high
                        );
                }
        }
        if (std::ranges::all_of(support.fields,
                                &Stencil::valid))
            support.status = ProbeStatus::valid;
        samples_.push_back(ProbeSample{.status =
                                           support.status});
    }
}

void Probes::measure (
    const Velocity &velocity,
    std::span<const double> pressure,
    std::span<const double> vorticity
)
{
    for (std::size_t k = 0; k < support_.size(); ++k)
    {
        const auto &s = support_[k];
        const auto &f = s.fields;
        auto &sample = samples_[k];
        sample = {.status = s.status,
                  .u = f[0].evaluate(velocity[horizontal]),
                  .v = f[1].evaluate(velocity[vertical]),
                  .pressure = f[2].evaluate(pressure),
                  .vorticity = f[3].evaluate(vorticity)};
        if (std::isfinite(sample.u) &&
            std::isfinite(sample.v))
            sample.speed = std::hypot(sample.u, sample.v);
        if (sample.status == ProbeStatus::valid &&
            (!std::isfinite(sample.speed) ||
             !std::isfinite(sample.pressure) ||
             !std::isfinite(sample.vorticity)))
            sample.status =
                ProbeStatus::insufficient_support;
    }
}

std::size_t Probes::memory_bytes () const
{
    std::size_t bytes =
        locations_.capacity() * sizeof(ProbeLocation) +
        support_.capacity() * sizeof(Support) +
        samples_.capacity() * sizeof(ProbeSample);
    for (const auto &probe : locations_)
        bytes +=
            probe.id.capacity() + probe.label.capacity();
    return bytes;
}
} // namespace aviator
