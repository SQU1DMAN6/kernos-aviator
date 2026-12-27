#include "aviator/geometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace aviator
{
namespace
{
bool finite (
    Vec2 point
)
{
    return std::isfinite(point.x) && std::isfinite(point.y);
}
} // namespace

Circle::Circle (
    Vec2 centre, double radius
)
    : centre_(centre), radius_(radius)
{
    if (!finite(centre) || !std::isfinite(radius) ||
        radius <= 0)
        throw ConfigurationError(
            "A circle needs a finite centre and positive "
            "radius"
        );
}

bool Circle::contains (
    Vec2 point
) const
{
    return std::hypot(point.x - centre_.x,
                      point.y - centre_.y) <= radius_;
}

GridLayout::GridLayout (
    Extent extent, Vec2 domain
)
    : extent_(extent), domain_(domain)
{
    if (extent.width < 2 || extent.height < 2 ||
        extent.width > 2048 || extent.height > 2048 ||
        !finite(domain) || domain.x <= 0 || domain.y <= 0)
        throw ConfigurationError("Invalid grid layout");
    spacing_ = {domain.x / extent.width,
                domain.y / extent.height};
    if (spacing_.x == 0 || spacing_.y == 0)
        throw ConfigurationError("Grid spacing underflow");
}

bool GridLayout::contains (
    int i, int j
) const
{
    return i >= 0 && j >= 0 && i < extent_.width &&
           j < extent_.height;
}

Vec2 GridLayout::centre (
    int i, int j
) const
{
    return {(i + 0.5) * spacing_.x, (j + 0.5) * spacing_.y};
}

Vec2 GridLayout::grid_coordinates (
    Vec2 position
) const
{
    return {position.x / spacing_.x,
            position.y / spacing_.y};
}

std::size_t GridLayout::cell (
    int i, int j
) const
{
    return static_cast<std::size_t>(j) * extent_.width + i;
}

std::size_t GridLayout::cells () const
{
    return static_cast<std::size_t>(extent_.width) *
           extent_.height;
}

Occupancy::Occupancy (
    GridLayout layout, std::vector<std::uint8_t> solid
)
    : layout_(layout), solid_(std::move(solid))
{
    if (solid_.empty())
        solid_.resize(layout_.cells());
    if (solid_.size() != layout_.cells())
        throw ConfigurationError(
            "Occupancy size does not match the grid"
        );
}

bool Occupancy::fluid (
    int i, int j
) const
{
    return layout_.contains(i, j) &&
           !solid_[layout_.cell(i, j)];
}

Occupancy project (
    const Circle &circle, const GridLayout &layout
)
{
    std::vector<std::uint8_t> solid(layout.cells());
    const auto [width, height] = layout.extent();
    const auto centre = circle.centre();
    const auto radius = circle.radius();
    for (int j = 0; j < height; ++j)
        for (int i = 0; i < width; ++i)
        {
            const auto point = layout.centre(i, j);
            solid[layout.cell(i, j)] =
                std::abs(point.x - centre.x) <= radius &&
                std::abs(point.y - centre.y) <= radius &&
                circle.contains(point);
        }
    return Occupancy(layout, std::move(solid));
}

Viewport::Viewport (
    Vec2 domain, Rect bounds
)
{
    if (!finite(domain) || domain.x <= 0 || domain.y <= 0 ||
        bounds.width <= 0 || bounds.height <= 0)
        throw ConfigurationError(
            "Invalid viewport or world dimensions"
        );
    scale_ = std::min(bounds.width / domain.x,
                      bounds.height / domain.y);
    if (!std::isfinite(scale_) || scale_ <= 0)
        throw ConfigurationError(
            "Viewport scale is not representable"
        );
    size_ = {scale_ * domain.x, scale_ * domain.y};
    origin_ = {bounds.x + (bounds.width - size_.x) / 2,
               bounds.y + (bounds.height + size_.y) / 2};
}

Vec2 Viewport::to_screen (
    Vec2 world
) const
{
    return {origin_.x + world.x * scale_,
            origin_.y - world.y * scale_};
}

Vec2 Viewport::to_world (
    Vec2 screen
) const
{
    return {(screen.x - origin_.x) / scale_,
            (origin_.y - screen.y) / scale_};
}

Rect Viewport::pixels () const
{
    const auto edge = [] (double value)
    {
        return static_cast<int>(
            std::clamp(std::ceil(value - 0.5),
                       static_cast<double>(
                           std::numeric_limits<int>::min()
                       ),
                       static_cast<double>(
                           std::numeric_limits<int>::max()
                       ))
        );
    };
    const int left = edge(origin_.x);
    const int top = edge(origin_.y - size_.y);
    const int right = edge(origin_.x + size_.x);
    const int bottom = edge(origin_.y);
    return {left, top, right - left, bottom - top};
}

int wrap_index (
    int index, int size
)
{
    const int remainder = index % size;
    return remainder < 0 ? remainder + size : remainder;
}

Trace trace_segment (
    const Occupancy &occupancy,
    Vec2 from,
    Vec2 to,
    bool periodic_x,
    bool periodic_y
)
{
    if (!finite(from) || !finite(to))
        return {from, TraceEnd::invalid};
    const auto &layout = occupancy.layout();
    const auto a = layout.grid_coordinates(from);
    const auto b = layout.grid_coordinates(to);
    const auto [nx, ny] = layout.extent();
    if (!finite(a) || !finite(b))
        return {from, TraceEnd::invalid};
    if ((!periodic_x && (a.x < 0 || a.x >= nx)) ||
        (!periodic_y && (a.y < 0 || a.y >= ny)))
        return {from, TraceEnd::outside};
    // Transport candidates cross only a few cells in a
    // stable timestep. Bound periodic traces before
    // converting coordinates to integer indices.
    if ((periodic_x && (std::abs(a.x) > 2 * nx ||
                        std::abs(b.x) > 3 * nx)) ||
        (periodic_y && (std::abs(a.y) > 2 * ny ||
                        std::abs(b.y) > 3 * ny)))
        return {from, TraceEnd::invalid};
    const auto fluid = [&] (int x, int y)
    {
        return occupancy.fluid(
            periodic_x ? wrap_index(x, nx) : x,
            periodic_y ? wrap_index(y, ny) : y
        );
    };
    int i = static_cast<int>(std::floor(a.x));
    int j = static_cast<int>(std::floor(a.y));
    if (!fluid(i, j))
        return {from, TraceEnd::solid};

    const double dx = b.x - a.x;
    const double dy = b.y - a.y;
    const int sx = (dx > 0) - (dx < 0);
    const int sy = (dy > 0) - (dy < 0);
    const auto infinity =
        std::numeric_limits<double>::infinity();
    double tx =
        sx == 0 ? infinity : (i + (sx > 0) - a.x) / dx;
    double ty =
        sy == 0 ? infinity : (j + (sy > 0) - a.y) / dy;
    const double stepx =
        sx == 0 ? infinity : 1 / std::abs(dx);
    const double stepy =
        sy == 0 ? infinity : 1 / std::abs(dy);
    while (std::min(tx, ty) <= 1)
    {
        const double time = std::min(tx, ty);
        const bool cross_x = tx <= ty;
        const bool cross_y = ty <= tx;
        const int next_i = i + (cross_x ? sx : 0);
        const int next_j = j + (cross_y ? sy : 0);
        const Vec2 point{std::lerp(from.x, to.x, time),
                         std::lerp(from.y, to.y, time)};
        if ((!periodic_x && (next_i < 0 || next_i >= nx)) ||
            (!periodic_y && (next_j < 0 || next_j >= ny)))
            return {point, TraceEnd::outside};
        if (!fluid(next_i, next_j) ||
            (cross_x && cross_y &&
             (!fluid(next_i, j) || !fluid(i, next_j))))
            return {point, TraceEnd::solid};
        i = next_i;
        j = next_j;
        if (cross_x)
            tx += stepx;
        if (cross_y)
            ty += stepy;
    }
    return {to, TraceEnd::complete};
}
} // namespace aviator
