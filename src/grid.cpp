#include "aviator/grid.hpp"
#include "aviator/cut_geometry.hpp"
#include "aviator/wall.hpp"

#include <algorithm>
#include <limits>
#include <numbers>

namespace aviator
{
std::size_t FaceLayout::index (
    int i, int j
) const
{
    if (periodic_x && (i < 0 || i >= extent.width))
        i = wrap_index(i, extent.width);
    if (periodic_y && (j < 0 || j >= extent.height))
        j = wrap_index(j, extent.height);
    return static_cast<std::size_t>(j) * extent.width + i;
}

FaceRole FaceLayout::role (
    int i, int j
) const
{
    if ((!periodic_x && (i < 0 || i >= extent.width)) ||
        (!periodic_y && (j < 0 || j >= extent.height)))
        return FaceRole::wall;
    return roles[index(i, j)];
}

bool FaceLayout::active (
    int i, int j
) const
{
    return role(i, j) != FaceRole::wall;
}

Grid::Grid (
    CutGeometry geometry
)
    : geometry_(std::move(geometry))
{
    const auto &boundary = geometry_.boundary();
    if (boundary.channel &&
        (boundary.periodic_x || boundary.periodic_y))
        throw ConfigurationError(
            "Periodic axes are incompatible with a channel"
        );
    const auto [nx, ny] = layout().extent();
    faces_[horizontal] = {{nx + !boundary.periodic_x, ny},
                          {0, 0.5},
                          boundary.periodic_x,
                          boundary.periodic_y,
                          {}};
    faces_[vertical] = {{nx, ny + !boundary.periodic_y},
                        {0.5, 0},
                        boundary.periodic_x,
                        boundary.periodic_y,
                        {}};

    int inlet_count = 0, outlet_count = 0;
    double parabolic_weight = 0;
    for (const auto component : {horizontal, vertical})
    {
        auto &face = faces_[component];
        face.roles.resize(
            static_cast<std::size_t>(face.extent.width) *
            face.extent.height
        );
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
            {
                auto &role = face.roles[face.index(i, j)];
                if (geometry_
                        .faces(component)[face.index(i, j)]
                        .length == 0)
                {
                    role = FaceRole::wall;
                    continue;
                }
                if (boundary.channel &&
                    component == horizontal && i == 0 &&
                    fluid(0, j))
                {
                    role = FaceRole::inlet;
                    ++inlet_count;
                    const double eta = (j + 0.5) / ny;
                    parabolic_weight += eta * (1 - eta);
                }
                else if (boundary.channel &&
                         component == horizontal &&
                         i == nx && fluid(nx - 1, j))
                {
                    role = FaceRole::outlet;
                    ++outlet_count;
                }
                else if (fluid(i, j) &&
                         fluid(i - (component ==
                                    horizontal),
                               j - (component == vertical)))
                {
                    const bool seam =
                        (component == horizontal &&
                         i == 0 && boundary.periodic_x) ||
                        (component == vertical && j == 0 &&
                         boundary.periodic_y);
                    role = seam ? FaceRole::periodic
                                : FaceRole::interior;
                }
                else
                    role = FaceRole::wall;
            }
    }

    if (boundary.channel &&
        (inlet_count == 0 || outlet_count == 0))
        throw ConfigurationError(
            "The channel needs at least one open inlet and "
            "outlet face"
        );
    if (boundary.channel)
    {
        inlet_scale_ =
            boundary.inlet == Inlet::uniform
                ? boundary.inlet_mean
                : boundary.inlet_mean *
                      (inlet_count / parabolic_weight);
        if (!std::isfinite(inlet_scale_))
            throw ConfigurationError(
                "Inlet profile exceeds finite velocity "
                "range"
            );
    }
    if (geometry_.cylinder())
        wall_ = std::make_unique<WallReconstruction>(*this);
}

Grid::Grid (
    GridLayout layout,
    Boundary boundary,
    std::optional<Circle> cylinder
)
    : Grid(CutGeometry(layout, cylinder, boundary))
{
}

Grid::~Grid () = default;

std::array<int, 2> Grid::cell_coordinates (
    int i, int j
) const
{
    const auto [nx, ny] = layout().extent();
    if (boundary().periodic_x && (i < 0 || i >= nx))
        i = wrap_index(i, nx);
    if (boundary().periodic_y && (j < 0 || j >= ny))
        j = wrap_index(j, ny);
    return {i, j};
}

bool Grid::fluid (
    int i, int j
) const
{
    const auto cell = cell_coordinates(i, j);
    return layout().contains(cell[0], cell[1]) &&
           geometry_.volume()[layout().cell(cell[0],
                                            cell[1])] > 0;
}

double Grid::inlet_velocity (
    int j
) const
{
    const auto &face = faces_[horizontal];
    if (face.role(0, j) != FaceRole::inlet)
        return 0;
    if (boundary().inlet == Inlet::uniform)
        return inlet_scale_;
    const double eta = (j + 0.5) / layout().extent().height;
    return inlet_scale_ * eta * (1 - eta);
}

Velocity Grid::make_velocity () const
{
    return {
        std::vector<double>(
            faces_[horizontal].roles.size()
        ),
        std::vector<double>(faces_[vertical].roles.size())};
}

Velocity Grid::initial_velocity (
    Vec2 scale
) const
{
    auto velocity = make_velocity();
    if (boundary().channel)
    {
        const auto &face = faces_[horizontal];
        for (int j = 0; j < face.extent.height; ++j)
            for (int i = 0; i < face.extent.width; ++i)
                if (face.active(i, j) &&
                    (!boundary().channel_rest || i == 0))
                    velocity[horizontal][face.index(i, j)] =
                        inlet_velocity(j);
        return velocity;
    }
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
                if (face.roles[index] != FaceRole::wall)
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
    const double area =
        geometry_.volume()[layout().cell(i, j)];
    if (area == 0)
        return 0;
    const auto flux = [&] (Component axis, int x, int y)
    {
        const auto f = faces_[axis].index(x, y);
        return velocity[axis][f] *
               geometry_.faces(axis)[f].length;
    };
    return (flux(horizontal, i + 1, j) -
            flux(horizontal, i, j) +
            flux(vertical, i, j + 1) -
            flux(vertical, i, j)) /
           area;
}

Vec2 Grid::cell_velocity (
    const Velocity &velocity, int i, int j
) const
{
    const auto &u = faces_[horizontal];
    const auto &v = faces_[vertical];
    return {(velocity[horizontal][u.index(i + 1, j)] +
             velocity[horizontal][u.index(i, j)]) *
                0.5,
            (velocity[vertical][v.index(i, j + 1)] +
             velocity[vertical][v.index(i, j)]) *
                0.5};
}

double Grid::sample_component (
    const Velocity &velocity,
    Component component,
    Vec2 point
) const
{
    if (geometry_.solid_at(point))
        return 0;
    auto coordinates = layout().grid_coordinates(point);
    if (!std::isfinite(coordinates.x) ||
        !std::isfinite(coordinates.y))
        return std::numeric_limits<double>::quiet_NaN();
    const auto [nx, ny] = layout().extent();
    const auto wrap = [] (double value, int size)
    {
        if (value >= 0 && value < size)
            return value;
        value = std::fmod(value, size);
        const double wrapped =
            value < 0 ? value + size : value;
        return wrapped == size ? 0.0 : wrapped;
    };
    if (boundary().periodic_x)
        coordinates.x = wrap(coordinates.x, nx);
    if (boundary().periodic_y)
        coordinates.y = wrap(coordinates.y, ny);
    if (boundary().channel)
        coordinates.x =
            std::clamp(coordinates.x,
                       0.0,
                       std::nextafter(double(nx), 0.0));
    if (coordinates.x < 0 || coordinates.y < 0 ||
        coordinates.x >= nx || coordinates.y >= ny)
        return 0;
    const int cell_i = static_cast<int>(coordinates.x);
    const int cell_j = static_cast<int>(coordinates.y);
    if (!fluid(cell_i, cell_j))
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
            if (boundary().channel &&
                component == vertical && i >= nx &&
                face.active(nx - 1, j))
                return velocity[component]
                               [face.index(nx - 1, j)];
            const int mirror_i =
                component == horizontal ? i : cell_i;
            const int mirror_j =
                component == horizontal ? cell_j : j;
            // A blocked normal sample remains zero. Mirror
            // only through a wall on the transverse side of
            // the containing fluid cell.
            const bool transverse_wall =
                component == horizontal ? !fluid(cell_i, j)
                                        : !fluid(i, cell_j);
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
