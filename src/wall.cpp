#include "aviator/wall.hpp"
#include "aviator/flow_field.hpp"

#include <algorithm>
#include <numbers>

namespace aviator
{
namespace
{
double dot (
    Vec2 a, Vec2 b
)
{
    return a.x * b.x + a.y * b.y;
}

Vec2 difference (
    Vec2 a, Vec2 b
)
{
    return {a.x - b.x, a.y - b.y};
}
} // namespace

WallReconstruction::WallReconstruction (
    const Grid &grid
)
    : geometry_(grid.geometry()),
      scale_(std::max(grid.layout().spacing().x,
                      grid.layout().spacing().y)),
      fits_(geometry_.surface().size())
{
    const auto [nx, ny] = grid.layout().extent();
    const auto h = grid.layout().spacing();
    for (std::size_t index = 0; index < fits_.size();
         ++index)
    {
        const auto &arc = geometry_.surface()[index];
        const Vec2 tangent{-arc.normal.y, arc.normal.x};
        const Vec2 seed{
            arc.centre.x + 1e-7 * scale_ * arc.normal.x,
            arc.centre.y + 1e-7 * scale_ * arc.normal.y};
        for (int field = 0; field < 3; ++field)
        {
            auto &fit = fits_[index][field];
            std::array<std::array<double, 6>, 3>
                augmented{};
            const auto *face =
                field < 2
                    ? &grid.faces(
                          static_cast<Component>(field)
                      )
                    : nullptr;
            const auto extent =
                face ? face->extent : Extent{nx, ny};
            for (int j = std::max(
                     0,
                     static_cast<int>((arc.centre.y -
                                       3.25 * scale_) /
                                      h.y)
                 );
                 j < extent.height &&
                 j * h.y <= arc.centre.y + 3.25 * scale_;
                 ++j)
                for (int i = std::max(
                         0,
                         static_cast<int>((arc.centre.x -
                                           3.25 * scale_) /
                                          h.x)
                     );
                     i < extent.width &&
                     i * h.x <=
                         arc.centre.x + 3.25 * scale_;
                     ++i)
                {
                    const auto k =
                        face ? face->index(i, j)
                             : grid.layout().cell(i, j);
                    if (face ? (!face->active(i, j) ||
                                geometry_.dual(field)
                                        .group_volume[k] !=
                                    geometry_.dual(field)
                                        .volume[k])
                             : !regular_fluid_cell(grid,
                                                   i,
                                                   j))
                        continue;
                    const Vec2 p =
                        face
                            ? geometry_.face_point(field, k)
                            : grid.layout().centre(i, j);
                    const auto d =
                        difference(p, arc.centre);
                    const double r2 =
                        dot(d, d) / (scale_ * scale_);
                    if (r2 > 3.25 * 3.25 ||
                        geometry_.trace(seed, p).end !=
                            TraceEnd::complete)
                        continue;
                    const auto radial = difference(
                        p, geometry_.cylinder()->centre()
                    );
                    const double n =
                        (std::hypot(radial.x, radial.y) -
                         geometry_.cylinder()->radius()) /
                        scale_;
                    if (n < .03)
                        continue;
                    const double s =
                        dot(d, tangent) / scale_;
                    const std::array basis =
                        face ? std::array{n, n * s, n * n}
                             : std::array{
                                   1.,
                                   s,
                                   dot(d, arc.normal) /
                                       scale_};
                    const double weight =
                        1 / ((1 + r2) * (1 + r2));
                    fit.push_back({k,
                                   {weight * basis[0],
                                    weight * basis[1],
                                    weight * basis[2]}});
                    for (int row = 0; row < 3; ++row)
                        for (int col = 0; col < 3; ++col)
                            augmented[row][col] +=
                                weight * basis[row] *
                                basis[col];
                }
            // Invert the weighted normal equations once on
            // the static mesh.
            const double scale =
                std::max({augmented[0][0],
                          augmented[1][1],
                          augmented[2][2]});
            bool supported = fit.size() >= 6 && scale > 0;
            for (int k = 0; k < 3; ++k)
                augmented[k][k + 3] = 1;
            for (int k = 0; k < 3 && supported; ++k)
            {
                int pivot = k;
                for (int row = k + 1; row < 3; ++row)
                    if (std::abs(augmented[row][k]) >
                        std::abs(augmented[pivot][k]))
                        pivot = row;
                if (std::abs(augmented[pivot][k]) <
                    1e-8 * scale)
                {
                    supported = false;
                    break;
                }
                std::swap(augmented[k], augmented[pivot]);
                const double diagonal = augmented[k][k];
                for (double &value : augmented[k])
                    value /= diagonal;
                for (int row = 0; row < 3; ++row)
                    if (row != k)
                    {
                        const double factor =
                            augmented[row][k];
                        for (int col = 0; col < 6; ++col)
                            augmented[row][col] -=
                                factor * augmented[k][col];
                    }
            }
            if (!supported)
            {
                fit.clear();
                continue;
            }
            for (auto &term : fit)
            {
                const auto weights = term.weights;
                for (int k = 0; k < 3; ++k)
                    term.weights[k] =
                        augmented[k][3] * weights[0] +
                        augmented[k][4] * weights[1] +
                        augmented[k][5] * weights[2];
            }
        }
    }
}

std::optional<VelocityGradient>
WallReconstruction::gradient (
    std::size_t index, Vec2 point, const Velocity &velocity
) const
{
    const auto &arc = geometry_.surface()[index];
    const auto &fit = fits_[index];
    if (fit[horizontal].empty() || fit[vertical].empty())
        return std::nullopt;
    const Vec2 tangent{-arc.normal.y, arc.normal.x};
    const auto radial =
        difference(point, geometry_.cylinder()->centre());
    const double radius = std::hypot(radial.x, radial.y);
    const double n =
        std::max(0.,
                 radius - geometry_.cylinder()->radius()) /
        scale_;
    const double s =
        dot(difference(point, arc.centre), tangent) /
        scale_;
    const Vec2 normal = radius > 0 ? Vec2{radial.x / radius,
                                          radial.y / radius}
                                   : arc.normal;
    const auto reconstruct = [&] (Component axis)
    {
        std::array<double, 3> c{};
        for (const auto &term : fit[axis])
            for (int k = 0; k < 3; ++k)
                c[k] += term.weights[k] *
                        velocity[axis][term.index];
        const double normal_derivative =
            (c[0] + c[1] * s + 2 * c[2] * n) / scale_;
        const double tangent_derivative = c[1] * n / scale_;
        return Vec2{normal.x * normal_derivative +
                        tangent.x * tangent_derivative,
                    normal.y * normal_derivative +
                        tangent.y * tangent_derivative};
    };
    return VelocityGradient{reconstruct(horizontal),
                            reconstruct(vertical)};
}

std::optional<WallPressure> WallReconstruction::pressure (
    std::size_t index, std::span<const double> cells
) const
{
    const auto &fit = fits_[index][2];
    if (fit.empty())
        return std::nullopt;
    std::array<double, 3> c{};
    for (const auto &term : fit)
        for (int k = 0; k < 3; ++k)
            c[k] += term.weights[k] * cells[term.index];
    const auto n = geometry_.surface()[index].normal;
    return WallPressure{
        c[0],
        {(n.x * c[2] - n.y * c[1]) / scale_,
         (n.y * c[2] + n.x * c[1]) / scale_}};
}

bool WallReconstruction::supported (
    std::size_t index
) const
{
    return !fits_[index][horizontal].empty() &&
           !fits_[index][vertical].empty();
}

std::size_t WallReconstruction::nearest_arc (
    Vec2 point
) const
{
    const auto d =
        difference(point, geometry_.cylinder()->centre());
    double angle = std::atan2(d.y, d.x);
    constexpr double turn = 2 * std::numbers::pi;
    if (angle < 0)
        angle += turn;
    const auto &arcs = geometry_.surface();
    const auto right = std::ranges::lower_bound(
        arcs, angle, {}, &SurfaceSegment::angle
    );
    const auto a =
        right == arcs.end()
            ? 0
            : static_cast<std::size_t>(right -
                                       arcs.begin());
    const auto b = (a + arcs.size() - 1) % arcs.size();
    return std::abs(std::remainder(arcs[a].angle - angle,
                                   turn)) <
                   std::abs(std::remainder(
                       arcs[b].angle - angle, turn
                   ))
               ? a
               : b;
}

std::size_t WallReconstruction::memory_bytes () const
{
    std::size_t bytes = fits_.capacity() * sizeof(fits_[0]);
    for (const auto &arc : fits_)
        for (const auto &fit : arc)
            bytes += fit.capacity() * sizeof(Term);
    return bytes;
}

Vec2 viscous_traction (
    VelocityGradient g, Vec2 n, double mu
)
{
    const double shear = g.u.y + g.v.x;
    return {mu * (2 * g.u.x * n.x + shear * n.y),
            mu * (shear * n.x + 2 * g.v.y * n.y)};
}
} // namespace aviator
