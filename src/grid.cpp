#include "aviator/grid.hpp"

#include <algorithm>
#include <limits>
#include <numbers>

namespace aviator
{
std::size_t FaceLayout::index (
    int i, int j
) const
{
    return static_cast<std::size_t>(j) * extent.width + i;
}

bool FaceLayout::active (
    int i, int j
) const
{
    return i >= 0 && j >= 0 && i < extent.width &&
           j < extent.height && open[index(i, j)];
}

Grid::Grid (
    Occupancy occupancy
)
    : occupancy_(std::move(occupancy))
{
    if (std::ranges::none_of(occupancy_.cells(),
                             [] (auto solid)
                             { return solid == 0; }))
        throw ConfigurationError(
            "The grid must contain at least one fluid cell"
        );
    const auto [nx, ny] = layout().extent();
    faces_[horizontal] = {{nx + 1, ny}, {0, 0.5}, {}};
    faces_[vertical] = {{nx, ny + 1}, {0.5, 0}, {}};

    for (const auto component : {horizontal, vertical})
    {
        auto &face = faces_[component];
        face.open.resize(
            static_cast<std::size_t>(face.extent.width) *
            face.extent.height
        );
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
                face.open[face.index(i, j)] =
                    occupancy_.fluid(i, j) &&
                    occupancy_.fluid(
                        i - (component == horizontal),
                        j - (component == vertical)
                    );
    }
}

Velocity Grid::make_velocity () const
{
    return {
        std::vector<double>(faces_[horizontal].open.size()),
        std::vector<double>(faces_[vertical].open.size())};
}

Velocity Grid::initial_velocity (
    Vec2 scale
) const
{
    auto velocity = make_velocity();
    const auto [dx, dy] = layout().spacing();
    const auto [length, height] = layout().domain();
    const auto [nx, ny] = layout().extent();
    std::vector<double> psi(
        static_cast<std::size_t>(nx + 1) * (ny + 1)
    );
    const auto corner = [nx] (int i, int j)
    { return static_cast<std::size_t>(j) * (nx + 1) + i; };
    for (int j = 1; j < ny; ++j)
    {
        const double y = j * dy;
        const double sy =
            std::sin(std::numbers::pi * j / ny);
        for (int i = 1; i < nx; ++i)
        {
            const double x = i * dx;
            const double sx =
                std::sin(std::numbers::pi * i / nx);
            psi[corner(i, j)] =
                (scale.x * (y - height / 2) -
                 scale.y * (x - length / 2)) *
                sx * sx * sy * sy;
        }
    }
    for (const auto component : {horizontal, vertical})
    {
        const auto &face = faces_[component];
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
            {
                const auto index = face.index(i, j);
                if (face.open[index])
                    velocity[component][index] =
                        component == horizontal
                            ? (psi[corner(i, j + 1)] -
                               psi[corner(i, j)]) /
                                  dy
                            : -(psi[corner(i + 1, j)] -
                                psi[corner(i, j)]) /
                                  dx;
            }
    }
    return velocity;
}

double Grid::divergence (
    const Velocity &velocity, int i, int j
) const
{
    const auto [dx, dy] = layout().spacing();
    const auto u = faces_[horizontal].index(i, j);
    const auto v = faces_[vertical].index(i, j);
    return (velocity[horizontal][u + 1] -
            velocity[horizontal][u]) /
               dx +
           (velocity[vertical]
                    [v + faces_[vertical].extent.width] -
            velocity[vertical][v]) /
               dy;
}

Vec2 Grid::cell_velocity (
    const Velocity &velocity, int i, int j
) const
{
    const auto u = faces_[horizontal].index(i, j);
    const auto v = faces_[vertical].index(i, j);
    return {(velocity[horizontal][u + 1] +
             velocity[horizontal][u]) *
                0.5,
            (velocity[vertical]
                     [v + faces_[vertical].extent.width] +
             velocity[vertical][v]) *
                0.5};
}

double Grid::sample_component (
    const Velocity &velocity,
    Component component,
    Vec2 point
) const
{
    const auto coordinates =
        layout().grid_coordinates(point);
    if (!std::isfinite(coordinates.x) ||
        !std::isfinite(coordinates.y))
        return std::numeric_limits<double>::quiet_NaN();
    const auto [nx, ny] = layout().extent();
    if (coordinates.x < 0 || coordinates.y < 0 ||
        coordinates.x >= nx || coordinates.y >= ny)
        return 0;
    const int cell_i = static_cast<int>(coordinates.x);
    const int cell_j = static_cast<int>(coordinates.y);
    if (!occupancy_.fluid(cell_i, cell_j))
        return 0;

    const auto &face = faces_[component];
    return numerical::bilinear(
        {coordinates.x - face.offset.x,
         coordinates.y - face.offset.y},
        [&] (int i, int j)
        {
            if (face.active(i, j))
                return velocity[component]
                               [face.index(i, j)];
            const int mirror_i =
                component == horizontal ? i : cell_i;
            const int mirror_j =
                component == horizontal ? cell_j : j;
            // A blocked normal sample remains zero. Mirror
            // only through a wall on the transverse side of
            // the containing fluid cell.
            const bool transverse_wall =
                component == horizontal
                    ? !occupancy_.fluid(cell_i, j)
                    : !occupancy_.fluid(i, cell_j);
            if (transverse_wall &&
                face.active(mirror_i, mirror_j))
                return -velocity[component]
                                [face.index(mirror_i,
                                            mirror_j)];
            return 0.0;
        }
    );
}

Vec2 Grid::sample_velocity (
    const Velocity &velocity, Vec2 point
) const
{
    return {sample_component(velocity, horizontal, point),
            sample_component(velocity, vertical, point)};
}
} // namespace aviator
