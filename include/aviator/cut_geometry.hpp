#pragma once

#include "aviator/geometry.hpp"

#include <array>
#include <optional>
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
    Vec2 centroid;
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
    bool periodic_x{}, periodic_y{};
    std::vector<double> volume;
    std::vector<double> group_volume;
    std::vector<double> piece_volume;
    std::vector<int> piece_owner;
    std::size_t index (int i, int j) const;
};

class CutGeometry
{
  public:
    CutGeometry (GridLayout layout,
                 std::optional<Circle> cylinder = {},
                 Boundary boundary = {});
    const GridLayout &layout () const
    {
        return layout_;
    }
    const std::optional<Circle> &cylinder () const
    {
        return cylinder_;
    }
    const Boundary &boundary () const
    {
        return boundary_;
    }
    bool solid_at (Vec2 point) const;
    Vec2 face_point (int axis, std::size_t face) const;
    Trace
    trace (Vec2 from, Vec2 to, bool wrap = false) const;
    double solid_area (int i, int j) const;
    double minimum_fraction () const;
    double dual_solid_area (int axis,
                            std::size_t face) const;
    std::size_t small_cells () const;
    std::size_t attached_fragments () const;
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
    std::size_t memory_bytes () const;

  private:
    double fluid_area (Box box) const;
    void attach_fragments (int axis);
    GridLayout layout_;
    std::optional<Circle> cylinder_;
    Boundary boundary_;
    std::vector<double> volume_;
    std::array<std::vector<Aperture>, 2> faces_;
    std::array<DualMetrics, 2> dual_;
    std::vector<SurfaceSegment> surface_;
};
} // namespace aviator
