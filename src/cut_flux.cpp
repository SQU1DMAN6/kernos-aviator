#include "aviator/cut_flux.hpp"
#include <algorithm>

namespace aviator
{
double DualLink::flux (
    const Velocity &velocity
) const
{
    double result = 0;
    for (int k = 0; k < term_count; ++k)
    {
        const auto &term = terms[k];
        result += term.signed_length *
                  velocity[term.axis][term.face];
    }
    return result;
}

double CutFluxes::cell_balance (
    const Velocity &velocity, int i, int j
) const
{
    const auto flux = [&] (int axis, int x, int y)
    {
        const auto f = geometry_.dual(axis).index(x, y);
        return geometry_.faces(axis)[f].length *
               velocity[axis][f];
    };
    return flux(0, i + 1, j) - flux(0, i, j) +
           flux(1, i, j + 1) - flux(1, i, j);
}

CutFluxes::CutFluxes (
    const CutGeometry &g
)
    : geometry_(g)
{
    const auto [nx, ny] = g.layout().extent();
    const auto [dx, dy] = g.layout().spacing();
    const auto u = [&] (int i, int j)
    { return static_cast<int>(g.dual(0).index(i, j)); };
    const auto v = [&] (int i, int j)
    { return static_cast<int>(g.dual(1).index(i, j)); };

    for (int axis : {0, 1})
    {
        auto &links = links_[axis];
        const auto &dual = g.dual(axis);
        const auto owner = [&] (int i, int j, int half)
        {
            return dual
                .piece_owner[g.half_index(i, j, half)];
        };
        const auto side = [&] (int minus,
                               int plus,
                               double length,
                               double distance,
                               CutBoundary boundary,
                               FluxTerm term,
                               int normal_axis)
        {
            if (length > 0 && minus != plus &&
                (minus >= 0 || plus >= 0))
                links.push_back({minus,
                                 plus,
                                 length,
                                 distance,
                                 boundary,
                                 {term},
                                 1,
                                 normal_axis});
        };

        // Midlines split the projected cell balance in
        // proportion to actual half volumes. The other
        // three fluxes of the lower half are known.
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
            {
                const int minus = owner(i, j, 0);
                const int plus = owner(i, j, 1);
                const auto b = g.half_box(axis, i, j, 0);
                const double opening =
                    axis == 0
                        ? g.aperture(
                               0, b.right, b.bottom, b.top
                          )
                              .length
                        : g.aperture(
                               1, b.top, b.left, b.right
                          )
                              .length;
                if (opening == 0 || minus < 0 || plus < 0 ||
                    minus == plus)
                    continue;
                const auto base = g.half_index(i, j, 0);
                const double share =
                    dual.piece_volume[base] /
                    (dual.piece_volume[base] +
                     dual.piece_volume[base + 1]);
                const double west =
                    g.faces(0)[u(i, j)].length;
                const double east =
                    g.faces(0)[u(i + 1, j)].length;
                const double south =
                    g.faces(1)[v(i, j)].length;
                const double north =
                    g.faces(1)[v(i, j + 1)].length;
                const auto terms =
                    axis == 0
                        ? std::array<
                              FluxTerm,
                              4>{FluxTerm{0,
                                          u(i, j),
                                          (1 - share) *
                                              west},
                                 FluxTerm{0,
                                          u(i + 1, j),
                                          share * east},
                                 FluxTerm{
                                     1,
                                     v(i, j),
                                     g.aperture(1,
                                                b.bottom,
                                                b.left,
                                                b.right)
                                             .length -
                                         share * south},
                                 FluxTerm{
                                     1,
                                     v(i, j + 1),
                                     share * north -
                                         g.aperture(1,
                                                    b.top,
                                                    b.left,
                                                    b.right)
                                             .length}}
                        : std::array<FluxTerm, 4>{
                              FluxTerm{0,
                                       u(i, j),
                                       g.aperture(0,
                                                  b.left,
                                                  b.bottom,
                                                  b.top)
                                               .length -
                                           share * west},
                              FluxTerm{
                                  0,
                                  u(i + 1, j),
                                  share * east -
                                      g.aperture(0,
                                                 b.right,
                                                 b.bottom,
                                                 b.top)
                                          .length},
                              FluxTerm{1,
                                       v(i, j),
                                       (1 - share) * south},
                              FluxTerm{1,
                                       v(i, j + 1),
                                       share * north}};
                links.push_back({minus,
                                 plus,
                                 opening,
                                 axis == 0 ? dx : dy,
                                 CutBoundary::interior,
                                 terms,
                                 4,
                                 axis});
            }

        // A periodic transverse face links its two physical
        // half-cells once.
        const auto &boundary = g.boundary();
        const int normal = 1 - axis;
        const bool periodic = normal == 0
                                  ? boundary.periodic_x
                                  : boundary.periodic_y;
        const int count = normal == 0 ? nx : ny;
        const double spacing = normal == 0 ? dx : dy;
        for (int n = 0; n < count + !periodic; ++n)
            for (int t = 0; t < (normal == 0 ? ny : nx);
                 ++t)
                for (int h : {0, 1})
                {
                    const int i = normal == 0
                                      ? std::min(n, nx - 1)
                                      : t;
                    const int j = normal == 1
                                      ? std::min(n, ny - 1)
                                      : t;
                    const auto b =
                        g.half_box(axis, i, j, h);
                    const double length =
                        normal == 0 ? g.aperture(0,
                                                 n * dx,
                                                 b.bottom,
                                                 b.top)
                                          .length
                                    : g.aperture(1,
                                                 n * dy,
                                                 b.left,
                                                 b.right)
                                          .length;
                    const auto at = [&] (int k)
                    {
                        return normal == 0 ? owner(k, t, h)
                                           : owner(t, k, h);
                    };
                    const int minus = n ? at(n - 1)
                                      : periodic
                                          ? at(count - 1)
                                          : -1;
                    const int plus = n < count ? at(n) : -1;
                    const bool interior =
                        minus >= 0 && plus >= 0;
                    const auto tag =
                        periodic || (n > 0 && n < count)
                            ? CutBoundary::interior
                        : normal == 0 && boundary.channel
                            ? (n == 0 ? CutBoundary::inlet
                                      : CutBoundary::outlet)
                            : CutBoundary::wall;
                    if (tag == CutBoundary::interior &&
                        !interior)
                    {
                        if (length > 0)
                            throw ConfigurationError(
                                "Open transverse face has "
                                "a missing dual owner"
                            );
                        continue;
                    }
                    side(minus,
                         plus,
                         length,
                         interior ? spacing : spacing / 2,
                         tag,
                         {normal,
                          normal == 0 ? u(n, t) : v(t, n),
                          length},
                         normal);
                }
        const bool longitudinal_periodic =
            axis == 0 ? boundary.periodic_x
                      : boundary.periodic_y;
        if (!longitudinal_periodic)
            for (int t = 0; t < (axis == 0 ? ny : nx); ++t)
            {
                const int lower =
                    axis == 0 ? u(0, t) : v(t, 0);
                const int upper =
                    axis == 0 ? u(nx, t) : v(t, ny);
                const double
                    low = g.faces(axis)[lower].length,
                    high = g.faces(axis)[upper].length;
                const double distance =
                    (axis == 0 ? dx : dy) / 2;
                const auto low_tag =
                    axis == 0 && boundary.channel
                        ? CutBoundary::inlet
                        : CutBoundary::wall;
                const auto high_tag =
                    axis == 0 && boundary.channel
                        ? CutBoundary::outlet
                        : CutBoundary::wall;
                side(-1,
                     axis == 0 ? owner(0, t, 0)
                               : owner(t, 0, 0),
                     low,
                     distance,
                     low_tag,
                     {axis, lower, low},
                     axis);
                side(axis == 0 ? owner(nx - 1, t, 1)
                               : owner(t, ny - 1, 1),
                     -1,
                     high,
                     distance,
                     high_tag,
                     {axis, upper, high},
                     axis);
            }
        // Two-point diffusion uses the normal separation of
        // the aperture representatives. Aggregated owners
        // can project onto the same line.
        if (g.cylinder())
            for (auto &link : links)
                if (link.boundary == CutBoundary::interior)
                {
                    const auto a = g.face_point(axis,
                                                link.minus),
                               b = g.face_point(axis,
                                                link.plus);
                    const bool x = link.normal_axis == 0;
                    double separation =
                        x ? b.x - a.x : b.y - a.y;
                    if (x ? boundary.periodic_x
                          : boundary.periodic_y)
                        separation = std::remainder(
                            separation,
                            x ? g.layout().domain().x
                              : g.layout().domain().y
                        );
                    link.distance =
                        std::max(.25 * (x ? dx : dy),
                                 std::abs(separation));
                }
    }
}
} // namespace aviator
