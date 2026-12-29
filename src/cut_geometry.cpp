#include "aviator/cut_geometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <queue>
#include <tuple>

namespace aviator
{
namespace
{
constexpr long double turn =
    2 * std::numbers::pi_v<long double>;

void intersection (
    std::vector<long double> &angles,
    int axis,
    long double coordinate,
    long double centre,
    long double radius
)
{
    const long double q = (coordinate - centre) / radius;
    if (q <= -1 || q >= 1)
        return; // tangencies carry no finite arc or
                // aperture
    if (axis == 0)
    {
        const auto angle = std::acos(q);
        angles.push_back(angle);
        angles.push_back(turn - angle);
    }
    else
    {
        const auto angle = std::asin(q);
        angles.push_back(angle < 0 ? angle + turn : angle);
        angles.push_back(std::numbers::pi_v<long double> -
                         angle);
    }
}

void order (
    std::vector<long double> &angles
)
{
    std::ranges::sort(angles);
    const auto last =
        std::unique(angles.begin(),
                    angles.end(),
                    [] (auto a, auto b)
                    {
                        return std::abs(a - b) <
                               128 * std::numeric_limits<
                                         double>::epsilon();
                    });
    angles.erase(last, angles.end());
}

Vec2 normal_at (
    long double angle
)
{
    return {static_cast<double>(std::cos(angle)),
            static_cast<double>(std::sin(angle))};
}

Vec2 integrated_normal (
    long double a, long double b, double r
)
{
    return {static_cast<double>(r * (std::sin(b) -
                                     std::sin(a))),
            static_cast<double>(r * (std::cos(a) -
                                     std::cos(b)))};
}
} // namespace

std::size_t DualMetrics::index (
    int i, int j
) const
{
    if (periodic_x && (i < 0 || i >= extent.width))
        i = wrap_index(i, extent.width);
    if (periodic_y && (j < 0 || j >= extent.height))
        j = wrap_index(j, extent.height);
    return static_cast<std::size_t>(j) * extent.width + i;
}

Aperture CutGeometry::aperture (
    int axis, double coordinate, double low, double high
) const
{
    if (!cylinder_)
        return {high - low, (low + high) / 2};
    const auto [x, y] = cylinder_->centre();
    const long double centre = axis == 0 ? y : x;
    const long double offset =
        static_cast<long double>(coordinate) -
        (axis == 0 ? x : y);
    const long double r = cylinder_->radius();
    if (std::abs(offset) >= r)
        return {high - low, (low + high) / 2};
    const auto half = std::sqrt((r - std::abs(offset)) *
                                (r + std::abs(offset)));
    const long double a =
        std::clamp(centre - half,
                   static_cast<long double>(low),
                   static_cast<long double>(high));
    const long double b =
        std::clamp(centre + half,
                   static_cast<long double>(low),
                   static_cast<long double>(high));
    const long double left = a - low, right = high - b;
    const auto length = left + right;
    if (length <= 0)
        return {};
    return {static_cast<double>(length),
            static_cast<double>((left * (low + a) +
                                 right * (b + high)) /
                                (2 * length))};
}

double CutGeometry::fluid_area (
    Box b
) const
{
    const double full =
        (b.right - b.left) * (b.top - b.bottom);
    if (!cylinder_)
        return full;
    const auto [cx, cy] = cylinder_->centre();
    const long double r = cylinder_->radius();
    if (b.right <= cx - r || b.left >= cx + r ||
        b.top <= cy - r || b.bottom >= cy + r)
        return full;
    const auto inside = [&] (double x, double y)
    {
        return std::hypot(static_cast<long double>(x) - cx,
                          static_cast<long double>(y) -
                              cy) <= r;
    };
    if (inside(b.left, b.bottom) && inside(b.left, b.top) &&
        inside(b.right, b.bottom) && inside(b.right, b.top))
        return 0;

    std::vector<long double> angles{0, turn};
    intersection(angles, 0, b.left, cx, r);
    intersection(angles, 0, b.right, cx, r);
    intersection(angles, 1, b.bottom, cy, r);
    intersection(angles, 1, b.top, cy, r);
    order(angles);
    // Green's theorem in box-local coordinates. South and
    // west make zero contribution, and the arcs form
    // clockwise fluid boundaries.
    long double twice_area =
        (b.right - b.left) *
            aperture(0, b.right, b.bottom, b.top).length +
        (b.top - b.bottom) *
            aperture(1, b.top, b.left, b.right).length;
    int arc_ends = 0;
    bool previous_inside = false;
    bool first_inside = false;
    for (std::size_t k = 1; k < angles.size(); ++k)
    {
        const auto a = angles[k - 1], z = angles[k];
        const auto mid = (a + z) / 2;
        const auto x = cx + r * std::cos(mid),
                   y = cy + r * std::sin(mid);
        const bool inside_box = x > b.left && x < b.right &&
                                y > b.bottom && y < b.top;
        if (k == 1)
            first_inside = inside_box;
        else if (inside_box != previous_inside)
            ++arc_ends;
        previous_inside = inside_box;
        if (inside_box)
        {
            const auto area_normal = integrated_normal(
                a, z, static_cast<double>(r)
            );
            twice_area -= (cx - b.left) * area_normal.x +
                          (cy - b.bottom) * area_normal.y +
                          r * r * (z - a);
        }
    }
    arc_ends += previous_inside != first_inside;
    if (arc_ends > 2)
        throw ConfigurationError(
            "Disconnected fluid fragments in cut box at (" +
            std::to_string(b.left) + ", " +
            std::to_string(b.bottom) + ")"
        );
    const double area = static_cast<double>(twice_area / 2);
    const double roundoff =
        256 * std::numeric_limits<double>::epsilon() *
        (full + static_cast<double>(r * r));
    if (area < -roundoff || area > full + roundoff)
        throw ConfigurationError("Invalid cut-cell area");
    if (area <= 0)
        throw ConfigurationError(
            "Positive cut-cell fragment is below geometric "
            "resolution at (" +
            std::to_string(b.left) + ", " +
            std::to_string(b.bottom) + ")"
        );
    return std::min(area, full);
}

Box CutGeometry::cell_box (
    int i, int j
) const
{
    const auto [dx, dy] = layout_.spacing();
    return {i * dx, j * dy, (i + 1) * dx, (j + 1) * dy};
}

Box CutGeometry::half_box (
    int axis, int i, int j, int half
) const
{
    auto box = cell_box(i, j);
    auto &low = axis == 0 ? box.left : box.bottom;
    auto &high = axis == 0 ? box.right : box.top;
    const double centre = (low + high) / 2;
    if (half == 0)
        high = centre;
    else
        low = centre;
    return box;
}

int CutGeometry::half_index (
    int i, int j, int half
) const
{
    return static_cast<int>(2 * layout_.cell(i, j) + half);
}

CutGeometry::CutGeometry (
    GridLayout layout,
    std::optional<Circle> cylinder,
    Boundary boundary
)
    : layout_(layout), cylinder_(cylinder),
      boundary_(boundary), volume_(layout.cells())
{
    const auto [nx, ny] = layout_.extent();
    const auto [dx, dy] = layout_.spacing();
    if (cylinder_)
    {
        const auto [cx, cy] = cylinder_->centre();
        const auto radius = cylinder_->radius();
        if (cx - radius <= 0 || cy - radius <= 0 ||
            cx + radius >= layout_.domain().x ||
            cy + radius >= layout_.domain().y)
            throw ConfigurationError(
                "Cut-cell cylinder must lie strictly "
                "inside the domain"
            );
    }

    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            volume_[layout_.cell(i, j)] =
                fluid_area(cell_box(i, j));

    for (int axis : {0, 1})
    {
        auto &dual = dual_[axis];
        dual.extent = {
            nx + (axis == 0 && !boundary_.periodic_x),
            ny + (axis == 1 && !boundary_.periodic_y)};
        dual.periodic_x = boundary_.periodic_x;
        dual.periodic_y = boundary_.periodic_y;
        const auto size =
            static_cast<std::size_t>(dual.extent.width) *
            dual.extent.height;
        faces_[axis].resize(size);
        dual.volume.resize(size);
        for (int j = 0; j < dual.extent.height; ++j)
            for (int i = 0; i < dual.extent.width; ++i)
            {
                const auto k = dual.index(i, j);
                if (axis == 0)
                    faces_[axis][k] = aperture(
                        0, i * dx, j * dy, (j + 1) * dy
                    );
                else
                    faces_[axis][k] = aperture(
                        1, j * dy, i * dx, (i + 1) * dx
                    );
            }
        attach_fragments(axis);
    }

    if (!cylinder_)
        return;
    const auto [cx, cy] = cylinder_->centre();
    const auto radius = cylinder_->radius();
    // Split once on the half-grid so pressure and both
    // velocity volumes share the same physical arc segments
    // and quadrature locations.
    std::vector<long double> angles{0, turn};
    for (int i = 1; i < 2 * nx; ++i)
        intersection(
            angles,
            0,
            i % 2 ? ((i / 2) * dx + (i / 2 + 1) * dx) / 2
                  : (i / 2) * dx,
            cx,
            radius
        );
    for (int j = 1; j < 2 * ny; ++j)
        intersection(
            angles,
            1,
            j % 2 ? ((j / 2) * dy + (j / 2 + 1) * dy) / 2
                  : (j / 2) * dy,
            cy,
            radius
        );
    order(angles);
    for (std::size_t k = 1; k < angles.size(); ++k)
    {
        const auto a = angles[k - 1], b = angles[k];
        const auto angle = (a + b) / 2;
        const auto normal = normal_at(angle);
        // Classify before rounding the point used for
        // display. A near-tangent arc can have a finite
        // length and a midpoint within one double-precision
        // ulp of the grid line.
        const long double x = cx + radius * std::cos(angle);
        const long double y = cy + radius * std::sin(angle);
        const auto cell = [] (long double p, double h)
        {
            int i = static_cast<int>(p / h);
            if (p < i * h)
                --i;
            else if (p >= (i + 1) * h)
                ++i;
            return i;
        };
        const int i = cell(x, dx), j = cell(y, dy);
        const Box box = cell_box(i, j);
        const Vec2 point{static_cast<double>(x),
                         static_cast<double>(y)};
        const auto u = half_index(
            i, j, x >= (box.left + box.right) / 2
        );
        const auto v = half_index(
            i, j, y >= (box.bottom + box.top) / 2
        );
        const Vec2 normal_integral =
            integrated_normal(a, b, radius);
        const double length =
            static_cast<double>(radius * (b - a));
        surface_.push_back(
            {point,
             {cx + radius * normal_integral.x / length,
              cy + radius * normal_integral.y / length},
             normal,
             normal_integral,
             length,
             static_cast<double>(angle),
             static_cast<int>(layout_.cell(i, j)),
             {dual_[0].piece_owner[u],
              dual_[1].piece_owner[v]}}
        );
    }
}

void CutGeometry::attach_fragments (
    int axis
)
{
    auto &d = dual_[axis];
    const auto [nx, ny] = layout_.extent();
    d.group_volume.assign(d.volume.size(), 0);
    d.piece_volume.resize(2 * layout_.cells());
    d.piece_owner.assign(d.piece_volume.size(), -1);

    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            for (int half : {0, 1})
            {
                const auto piece = half_index(i, j, half);
                const int face =
                    d.index(i + (axis == 0 ? half : 0),
                            j + (axis == 1 ? half : 0));
                d.piece_volume[piece] =
                    fluid_area(half_box(axis, i, j, half));
                d.volume[face] += d.piece_volume[piece];
                if (d.piece_volume[piece] > 0 &&
                    faces_[axis][face].length > 0)
                {
                    d.piece_owner[piece] = face;
                }
            }

    using Candidate = std::tuple<double, int, int>;
    std::priority_queue<Candidate> pending;
    const auto offer =
        [&] (int i, int j, int half, int owner)
    {
        const auto b = half_box(axis, i, j, half);
        const auto neighbour =
            [&] (int x, int y, int h, Aperture opening)
        {
            if (!layout_.contains(x, y) ||
                opening.length == 0)
                return;
            const int k = half_index(x, y, h);
            if (d.piece_volume[k] > 0 &&
                d.piece_owner[k] < 0)
                pending.emplace(opening.length, -k, -owner);
        };
        const auto west =
            aperture(0, b.left, b.bottom, b.top);
        const auto east =
            aperture(0, b.right, b.bottom, b.top);
        const auto south =
            aperture(1, b.bottom, b.left, b.right);
        const auto north =
            aperture(1, b.top, b.left, b.right);
        if (axis == 0)
        {
            neighbour(i - (half == 0), j, 1 - half, west);
            neighbour(i + (half == 1), j, 1 - half, east);
            neighbour(i, j - 1, half, south);
            neighbour(i, j + 1, half, north);
        }
        else
        {
            neighbour(i - 1, j, half, west);
            neighbour(i + 1, j, half, east);
            neighbour(i, j - (half == 0), 1 - half, south);
            neighbour(i, j + (half == 1), 1 - half, north);
        }
    };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            for (int half : {0, 1})
                if (const int owner =
                        d.piece_owner[half_index(i,
                                                 j,
                                                 half)];
                    owner >= 0)
                    offer(i, j, half, owner);
    while (!pending.empty())
    {
        const auto [width, key, target] = pending.top();
        pending.pop();
        const int k = -key;
        if (d.piece_owner[k] >= 0)
            continue;
        d.piece_owner[k] = -target;
        offer((k / 2) % nx, (k / 2) / nx, k % 2, -target);
    }
    for (std::size_t k = 0; k < d.piece_volume.size(); ++k)
        if (d.piece_volume[k] > 0)
        {
            if (d.piece_owner[k] < 0)
                throw ConfigurationError(
                    "Unattached dual fragment at index " +
                    std::to_string(k)
                );
            d.group_volume[d.piece_owner[k]] +=
                d.piece_volume[k];
        }
}

double CutGeometry::solid_area (
    int i, int j
) const
{
    const auto b = cell_box(i, j);
    return (b.right - b.left) * (b.top - b.bottom) -
           volume_[layout_.cell(i, j)];
}

double CutGeometry::minimum_fraction () const
{
    const auto h = layout_.spacing();
    double minimum = 1;
    for (const auto area : volume_)
        if (area > 0)
            minimum = std::min(minimum, area / (h.x * h.y));
    return minimum;
}

double CutGeometry::dual_solid_area (
    int axis, std::size_t face
) const
{
    const auto &d = dual_[axis];
    const auto h = layout_.spacing();
    const std::size_t i = face % d.extent.width,
                      j = face / d.extent.width;
    const bool half =
        axis == 0 ? !d.periodic_x &&
                        (i == 0 ||
                         i + 1 == static_cast<std::size_t>(
                                      d.extent.width
                                  ))
                  : !d.periodic_y &&
                        (j == 0 ||
                         j + 1 == static_cast<std::size_t>(
                                      d.extent.height
                                  ));
    return std::max(
        0., (half ? .5 : 1.) * h.x * h.y - d.volume[face]
    );
}

std::size_t CutGeometry::small_cells () const
{
    const auto h = layout_.spacing();
    return std::ranges::count_if(
        volume_,
        [&] (double area)
        { return area > 0 && area < .1 * h.x * h.y; }
    );
}

std::size_t CutGeometry::attached_fragments () const
{
    std::size_t count = 0;
    for (const auto &d : dual_)
        for (std::size_t i = 0; i < d.volume.size(); ++i)
            count += d.group_volume[i] > 0 &&
                     d.group_volume[i] != d.volume[i];
    return count;
}

Vec2 CutGeometry::face_point (
    int axis, std::size_t face
) const
{
    const auto &d = dual_[axis];
    const auto h = layout_.spacing();
    const auto f = faces_[axis][face];
    const auto i = face % d.extent.width,
               j = face / d.extent.width;
    return axis == 0 ? Vec2{i * h.x, f.centre}
                     : Vec2{f.centre, j * h.y};
}

bool CutGeometry::solid_at (
    Vec2 point
) const
{
    if (!cylinder_)
        return false;
    const auto domain = layout_.domain();
    const auto c = cylinder_->centre();
    if (boundary_.periodic_x)
        point.x =
            c.x + std::remainder(point.x - c.x, domain.x);
    if (boundary_.periodic_y)
        point.y =
            c.y + std::remainder(point.y - c.y, domain.y);
    return cylinder_->contains(point);
}

Trace CutGeometry::trace (
    Vec2 from, Vec2 to, bool wrap
) const
{
    const auto [width, height] = layout_.domain();
    const Vec2 step{to.x - from.x, to.y - from.y};
    if (!std::isfinite(from.x) || !std::isfinite(from.y) ||
        !std::isfinite(step.x) || !std::isfinite(step.y))
        return {from, TraceEnd::invalid};
    if (solid_at(from))
        return {from, TraceEnd::solid};
    double end = 1;
    TraceEnd status = TraceEnd::complete;
    const auto clip = [&] (double a,
                           double delta,
                           double span,
                           bool periodic)
    {
        if (wrap && periodic)
            return;
        if (a < 0 || a > span)
            end = 0, status = TraceEnd::outside;
        else if ((delta > 0 && a + delta > span) ||
                 (delta < 0 && a + delta < 0))
        {
            end = std::min(
                end, ((delta > 0 ? span : 0) - a) / delta
            );
            status = TraceEnd::outside;
        }
    };
    clip(from.x, step.x, width, boundary_.periodic_x);
    clip(from.y, step.y, height, boundary_.periodic_y);
    const double a = step.x * step.x + step.y * step.y;
    if (cylinder_ && a > 0)
    {
        const auto c = cylinder_->centre();
        const int px = wrap && boundary_.periodic_x,
                  py = wrap && boundary_.periodic_y;
        for (int j = -py; j <= py; ++j)
            for (int i = -px; i <= px; ++i)
            {
                const Vec2 origin{from.x - c.x - i * width,
                                  from.y - c.y -
                                      j * height};
                const double b =
                    origin.x * step.x + origin.y * step.y;
                const double c0 = origin.x * origin.x +
                                  origin.y * origin.y -
                                  cylinder_->radius() *
                                      cylinder_->radius();
                const double d = b * b - a * c0;
                if (b < 0 && d >= 0)
                {
                    const double hit =
                        c0 / (-b + std::sqrt(d));
                    if (hit >= 0 && hit <= end)
                        end = hit, status = TraceEnd::solid;
                }
            }
    }
    return {{from.x + end * step.x, from.y + end * step.y},
            status};
}

std::size_t CutGeometry::memory_bytes () const
{
    std::size_t bytes =
        volume_.capacity() * sizeof(double) +
        surface_.capacity() * sizeof(SurfaceSegment);
    for (const int axis : {0, 1})
    {
        const auto &d = dual_[axis];
        bytes +=
            faces_[axis].capacity() * sizeof(Aperture) +
            (d.volume.capacity() +
             d.group_volume.capacity() +
             d.piece_volume.capacity()) *
                sizeof(double) +
            d.piece_owner.capacity() * sizeof(int);
    }
    return bytes;
}
} // namespace aviator
