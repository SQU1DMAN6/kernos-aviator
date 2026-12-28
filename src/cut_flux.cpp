#include "aviator/cut_flux.hpp"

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
                               FluxTerm term)
        {
            if (length > 0 && minus != plus &&
                (minus >= 0 || plus >= 0))
                links.push_back({minus,
                                 plus,
                                 length,
                                 distance,
                                 boundary,
                                 {term},
                                 1});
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
                                 4});
            }

        // Transverse edges use the measure of the
        // appropriate half of the normal pressure face,
        // with its one shared projected velocity.
        if (axis == 0)
        {
            for (int j = 0; j <= ny; ++j)
                for (int i = 0; i < nx; ++i)
                    for (int h : {0, 1})
                    {
                        const auto b =
                            g.half_box(axis, i, j, h);
                        const double length =
                            g.aperture(
                                 1, j * dy, b.left, b.right
                            )
                                .length;
                        side(j ? owner(i, j - 1, h) : -1,
                             j < ny ? owner(i, j, h) : -1,
                             length,
                             j && j < ny ? dy : dy / 2,
                             j && j < ny
                                 ? CutBoundary::interior
                                 : CutBoundary::wall,
                             {1, v(i, j), length});
                    }
            for (int j = 0; j < ny; ++j)
            {
                const double west =
                    g.faces(0)[u(0, j)].length;
                const double east =
                    g.faces(0)[u(nx, j)].length;
                side(-1,
                     owner(0, j, 0),
                     west,
                     dx / 2,
                     CutBoundary::inlet,
                     {0, u(0, j), west});
                side(owner(nx - 1, j, 1),
                     -1,
                     east,
                     dx / 2,
                     CutBoundary::outlet,
                     {0, u(nx, j), east});
            }
        }
        else
        {
            for (int i = 0; i <= nx; ++i)
                for (int j = 0; j < ny; ++j)
                    for (int h : {0, 1})
                    {
                        const auto b =
                            g.half_box(axis, i, j, h);
                        const double length =
                            g.aperture(
                                 0, i * dx, b.bottom, b.top
                            )
                                .length;
                        const auto boundary =
                            i == 0 ? CutBoundary::inlet
                            : i == nx
                                ? CutBoundary::outlet
                                : CutBoundary::interior;
                        side(i ? owner(i - 1, j, h) : -1,
                             i < nx ? owner(i, j, h) : -1,
                             length,
                             i && i < nx ? dx : dx / 2,
                             boundary,
                             {0, u(i, j), length});
                    }
            for (int i = 0; i < nx; ++i)
            {
                const double south =
                    g.faces(1)[v(i, 0)].length;
                const double north =
                    g.faces(1)[v(i, ny)].length;
                side(-1,
                     owner(i, 0, 0),
                     south,
                     dy / 2,
                     CutBoundary::wall,
                     {1, v(i, 0), south});
                side(owner(i, ny - 1, 1),
                     -1,
                     north,
                     dy / 2,
                     CutBoundary::wall,
                     {1, v(i, ny), north});
            }
        }
    }
}
} // namespace aviator
