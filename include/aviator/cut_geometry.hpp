#pragma once

#include "aviator/geometry.hpp"

#include <array>
#include <vector>

namespace aviator
{
struct Box
{
    double left, bottom, right, top;
};

struct Aperture
{
    double length{};
    double centre{};
};

struct SurfaceSegment
{
    Vec2 centre;
    Vec2 normal;
    Vec2 normal_integral; // integral of the
                          // outward-from-solid normal
    double length;
    double angle;
    int cell;
    std::array<int, 2> dual;
};

struct DualMetrics
{
    Extent extent;
    std::vector<double> volume;
    std::vector<double> group_volume;
    std::vector<double> piece_volume;
    std::vector<int> piece_owner;
    std::size_t index (int i, int j) const;
};

class CutGeometry
{
  public:
    CutGeometry (GridLayout layout, Circle cylinder);
    const GridLayout &layout () const
    {
        return layout_;
    }
    const Circle &cylinder () const
    {
        return cylinder_;
    }
    const std::vector<double> &volume () const
    {
        return volume_;
    }
    const std::vector<Aperture> &faces (
        int axis
    ) const
    {
        return faces_[axis];
    }
    const DualMetrics &dual (
        int axis
    ) const
    {
        return dual_[axis];
    }
    const std::vector<SurfaceSegment> &surface () const
    {
        return surface_;
    }
    Box cell_box (int i, int j) const;
    Box half_box (int axis, int i, int j, int half) const;
    int half_index (int i, int j, int half) const;
    Aperture aperture (int axis,
                       double coordinate,
                       double low,
                       double high) const;
    Occupancy occupancy () const;
    std::size_t memory_bytes () const;

  private:
    double fluid_area (Box box) const;
    void attach_fragments (int axis);
    GridLayout layout_;
    Circle cylinder_;
    std::vector<double> volume_;
    std::array<std::vector<Aperture>, 2> faces_;
    std::array<DualMetrics, 2> dual_;
    std::vector<SurfaceSegment> surface_;
};
} // namespace aviator
