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

} // namespace aviator
