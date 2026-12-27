#pragma once

#include "aviator/configuration.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace aviator
{
class Circle
{
  public:
    Circle (Vec2 centre, double radius);
    Vec2 centre () const
    {
        return centre_;
    }
    double radius () const
    {
        return radius_;
    }
    bool contains (Vec2 point) const;

  private:
    Vec2 centre_;
    double radius_;
};

class GridLayout
{
  public:
    GridLayout (Extent extent, Vec2 domain);
    Extent extent () const
    {
        return extent_;
    }
    Vec2 domain () const
    {
        return domain_;
    }
    Vec2 spacing () const
    {
        return spacing_;
    }
    bool contains (int i, int j) const;
    Vec2 centre (int i, int j) const;
    Vec2 grid_coordinates (Vec2 position) const;
    std::size_t cell (int i, int j) const;
    std::size_t cells () const;

  private:
    Extent extent_;
    Vec2 domain_;
    Vec2 spacing_;
};

class Occupancy
{
  public:
    explicit Occupancy (
        GridLayout layout,
        std::vector<std::uint8_t> solid = {}
    );
    const GridLayout &layout () const
    {
        return layout_;
    }
    std::span<const std::uint8_t> cells () const
    {
        return solid_;
    }
    bool fluid (int i, int j) const;

  private:
    GridLayout layout_;
    std::vector<std::uint8_t> solid_;
};

Occupancy project (const Circle &circle,
                   const GridLayout &layout);

class Viewport
{
  public:
    Viewport (Vec2 domain, Rect bounds);
    Vec2 to_screen (Vec2 world) const;
    Vec2 to_world (Vec2 screen) const;
    Rect pixels () const;
    double scale () const
    {
        return scale_;
    }

  private:
    double scale_;
    Vec2 origin_;
    Vec2 size_;
};

enum class TraceEnd
{
    complete,
    solid,
    outside,
    invalid
};

struct Trace
{
    Vec2 point;
    TraceEnd end;
};

Trace trace_segment (const Occupancy &occupancy,
                     Vec2 from,
                     Vec2 to,
                     bool periodic_x = false,
                     bool periodic_y = false);
int wrap_index (int index, int size);
} // namespace aviator
