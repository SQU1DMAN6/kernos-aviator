#include "aviator/flow_field.hpp"
#include "aviator/cut_geometry.hpp"
#include "aviator/wall.hpp"

#include <algorithm>

namespace aviator
{
const char *gradient_support_name (
    GradientSupport support
)
{
    switch (support)
    {
    case GradientSupport::interior:
        return "interior";
    case GradientSupport::wall_reconstructed:
        return "wall-reconstructed";
    default:
        return "unavailable";
    }
}

bool regular_fluid_cell (
    const Grid &grid, int i, int j
)
{
    if (!grid.fluid(i, j))
        return false;
    if (const auto &circle = grid.geometry().cylinder())
    {
        const auto [x, y] = grid.cell_coordinates(i, j);
        const auto b = grid.geometry().cell_box(x, y);
        const auto c = circle->centre();
        const Vec2 closest{
            std::clamp(c.x, b.left, b.right),
            std::clamp(c.y, b.bottom, b.top)};
        return std::hypot(closest.x - c.x,
                          closest.y - c.y) >=
               circle->radius();
    }
    return true;
}

bool regular_velocity_face (
    const Grid &grid, Component axis, int i, int j
)
{
    const auto &face = grid.faces(axis);
    const auto role = face.role(i, j);
    if (role == FaceRole::wall)
        return false;
    const auto f = face.index(i, j);
    const auto &dual = grid.geometry().dual(axis);
    return dual.group_volume[f] == dual.volume[f] &&
           (role == FaceRole::inlet ||
            regular_fluid_cell(grid,
                               i - (axis == horizontal),
                               j - (axis == vertical))) &&
           (role == FaceRole::outlet ||
            regular_fluid_cell(grid, i, j));
}

FlowField::FlowField (
    const Grid &grid
)
    : grid_(grid)
{
    const auto [nx, ny] = grid.layout().extent();
    corners_.resize(static_cast<std::size_t>(nx + 1) *
                    (ny + 1));
    derivatives_.resize(corners_.size());
    vorticity_.resize(grid.layout().cells(), unavailable);
    cross_strain_.resize(vorticity_.size(), unavailable);
    for (int j = 0; j <= ny; ++j)
        for (int i = 0; i <= nx; ++i)
            corners_[static_cast<std::size_t>(j) *
                         (nx + 1) +
                     i] =
                regular_fluid_cell(grid, i - 1, j - 1) &&
                regular_fluid_cell(grid, i, j - 1) &&
                regular_fluid_cell(grid, i - 1, j) &&
                regular_fluid_cell(grid, i, j) &&
                regular_velocity_face(
                    grid, horizontal, i, j - 1
                ) &&
                regular_velocity_face(
                    grid, horizontal, i, j
                ) &&
                regular_velocity_face(
                    grid, vertical, i - 1, j
                ) &&
                regular_velocity_face(grid, vertical, i, j);
    support_.resize(vorticity_.size(),
                    GradientSupport::unavailable);
    if (grid.wall())
        wall_normal_strain_.resize(vorticity_.size());
    const auto h = grid.layout().spacing();
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            const auto c = grid.layout().cell(i, j);
            if (supported(i, j))
            {
                support_[c] = GradientSupport::interior;
                continue;
            }
            if (!grid.wall() || !grid.fluid(i, j))
                continue;
            auto point = grid.layout().centre(i, j);
            const auto &circle =
                *grid.geometry().cylinder();
            const Vec2 delta{point.x - circle.centre().x,
                             point.y - circle.centre().y};
            const double radius =
                std::hypot(delta.x, delta.y);
            if (radius == 0 ||
                std::abs(radius - circle.radius()) >
                    1.75 * std::max(h.x, h.y))
                continue;
            // If the Cartesian centre is in solid, the
            // radial wall point is the fluid-side
            // evaluation limit for this partial cell.
            if (radius < circle.radius())
                point = {
                    circle.centre().x +
                        circle.radius() * delta.x / radius,
                    circle.centre().y +
                        circle.radius() * delta.y / radius};
            const auto arc =
                grid.wall()->nearest_arc(point);
            if (grid.wall()->supported(arc))
            {
                support_[c] =
                    GradientSupport::wall_reconstructed;
                wall_cells_.push_back({c, arc, point});
            }
        }
}

bool FlowField::supported (
    int i, int j
) const
{
    const auto nx = grid_.layout().extent().width;
    const auto k =
        static_cast<std::size_t>(j) * (nx + 1) + i;
    return corners_[k] && corners_[k + 1] &&
           corners_[k + nx + 1] && corners_[k + nx + 2];
}

void FlowField::calculate (
    const Velocity &velocity
)
{
    const auto &layout = grid_.layout();
    const auto [nx, ny] = layout.extent();
    const auto [dx, dy] = layout.spacing();
    const auto &u = grid_.faces(horizontal);
    const auto &v = grid_.faces(vertical);
    for (int j = 0; j <= ny; ++j)
        for (int i = 0; i <= nx; ++i)
        {
            const auto k =
                static_cast<std::size_t>(j) * (nx + 1) + i;
            if (!corners_[k])
                continue;
            derivatives_[k] = {
                (velocity[vertical][v.index(i, j)] -
                 velocity[vertical][v.index(i - 1, j)]) /
                    dx,
                (velocity[horizontal][u.index(i, j)] -
                 velocity[horizontal][u.index(i, j - 1)]) /
                    dy};
        }
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
        {
            if (!supported(i, j))
                continue;
            const auto k =
                static_cast<std::size_t>(j) * (nx + 1) + i;
            Vec2 sum{};
            for (const auto corner :
                 {k, k + 1, k + nx + 1, k + nx + 2})
            {
                sum.x += derivatives_[corner].x;
                sum.y += derivatives_[corner].y;
            }
            const auto c = layout.cell(i, j);
            vorticity_[c] = .25 * (sum.x - sum.y);
            cross_strain_[c] = .25 * (sum.x + sum.y);
        }
    for (const auto &cell : wall_cells_)
    {
        const auto g = *grid_.wall()->gradient(cell.arc,
                                               cell.point,
                                               velocity);
        vorticity_[cell.index] = g.v.x - g.u.y;
        cross_strain_[cell.index] = g.u.y + g.v.x;
        wall_normal_strain_[cell.index] = {g.u.x, g.v.y};
    }
}

std::size_t FlowField::memory_bytes () const
{
    return support_.capacity() * sizeof(GradientSupport) +
           wall_cells_.capacity() * sizeof(WallCell) +
           wall_normal_strain_.capacity() * sizeof(Vec2) +
           corners_.capacity() +
           derivatives_.capacity() * sizeof(Vec2) +
           (vorticity_.capacity() +
            cross_strain_.capacity()) *
               sizeof(double);
}
} // namespace aviator
