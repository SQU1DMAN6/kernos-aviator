#include "aviator/framebuffer.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>

namespace aviator
{
static_assert(sizeof(Colour) == 4);

Framebuffer::Framebuffer (
    Extent extent, std::size_t stride
)
{
    resize(extent, stride);
}

void Framebuffer::resize (
    Extent extent, std::size_t stride
)
{
    if (extent.width < 1 || extent.height < 1)
        throw ConfigurationError(
            "Invalid framebuffer dimensions"
        );
    const std::size_t width = extent.width;
    const std::size_t height = extent.height;
    const std::size_t pitch =
        stride ? stride / sizeof(Colour) : width;
    if (stride % sizeof(Colour) || pitch < width ||
        pitch > pixels_.max_size() / height)
        throw ConfigurationError(
            "Invalid framebuffer stride or allocation size"
        );

    std::vector<Colour> storage(pitch * height,
                                Colour{0, 0, 0});
    pixels_.swap(storage);
    extent_ = extent;
    stride_ = pitch;
}

std::span<Colour> Framebuffer::row (
    int y
)
{
    if (y < 0 || y >= extent_.height)
        return {};
    return {pixels_.data() + y * stride_,
            static_cast<std::size_t>(extent_.width)};
}

std::span<const Colour> Framebuffer::row (
    int y
) const
{
    if (y < 0 || y >= extent_.height)
        return {};
    return {pixels_.data() + y * stride_,
            static_cast<std::size_t>(extent_.width)};
}

void Framebuffer::clear (
    Colour colour
)
{
    for (int y = 0; y < extent_.height; ++y)
        std::ranges::fill(row(y), colour);
}

void Framebuffer::plot (
    int x, int y, Colour colour
)
{
    if (x >= 0 && x < extent_.width && y >= 0 &&
        y < extent_.height)
        row(y)[x] = colour;
}

void Framebuffer::horizontal (
    int x0, int x1, int y, Colour colour
)
{
    if (y < 0 || y >= extent_.height)
        return;
    const int left = std::max(0, std::min(x0, x1));
    const int right =
        std::min(extent_.width - 1, std::max(x0, x1));
    if (left <= right)
        std::fill_n(row(y).begin() + left,
                    right - left + 1,
                    colour);
}

void Framebuffer::vertical (
    int y0, int y1, int x, Colour colour
)
{
    if (x < 0 || x >= extent_.width)
        return;
    const int top = std::max(0, std::min(y0, y1));
    const int bottom =
        std::min(extent_.height - 1, std::max(y0, y1));
    for (int y = top; y <= bottom; ++y)
        row(y)[x] = colour;
}

void Framebuffer::line (
    int x0, int y0, int x1, int y1, Colour colour
)
{
    const double dx = static_cast<double>(x1) - x0;
    const double dy = static_cast<double>(y1) - y0;
    double start = 0;
    double end = 1;
    const auto clip =
        [&] (double direction, double distance)
    {
        if (direction == 0)
            return distance >= 0;
        const double intersection = distance / direction;
        if (direction < 0)
            start = std::max(start, intersection);
        else
            end = std::min(end, intersection);
        return start <= end;
    };
    if (!clip(-dx, x0) ||
        !clip(dx, extent_.width - 1.0 - x0) ||
        !clip(-dy, y0) ||
        !clip(dy, extent_.height - 1.0 - y0))
        return;

    std::int64_t x = std::lround(x0 + start * dx);
    std::int64_t y = std::lround(y0 + start * dy);
    const std::int64_t target_x =
        std::lround(x0 + end * dx);
    const std::int64_t target_y =
        std::lround(y0 + end * dy);
    const auto run = std::abs(target_x - x);
    const auto rise = -std::abs(target_y - y);
    auto error = run + rise;
    while (true)
    {
        plot(static_cast<int>(x),
             static_cast<int>(y),
             colour);
        if (x == target_x && y == target_y)
            break;
        const auto twice = 2 * error;
        if (twice >= rise)
        {
            error += rise;
            x += x < target_x ? 1 : -1;
        }
        if (twice <= run)
        {
            error += run;
            y += y < target_y ? 1 : -1;
        }
    }
}

void Framebuffer::rectangle (
    Rect bounds, Colour colour, bool filled
)
{
    if (bounds.width <= 0 || bounds.height <= 0)
        return;
    const int right = std::min<std::int64_t>(
        std::numeric_limits<int>::max(),
        std::int64_t{bounds.x} + bounds.width - 1
    );
    const int bottom = std::min<std::int64_t>(
        std::numeric_limits<int>::max(),
        std::int64_t{bounds.y} + bounds.height - 1
    );
    if (filled)
    {
        const int first = std::max(0, bounds.y);
        const int last =
            std::min(extent_.height - 1, bottom);
        for (int y = first; y <= last; ++y)
            horizontal(bounds.x, right, y, colour);
    }
    else
    {
        horizontal(bounds.x, right, bounds.y, colour);
        horizontal(bounds.x, right, bottom, colour);
        vertical(bounds.y, bottom, bounds.x, colour);
        vertical(bounds.y, bottom, right, colour);
    }
}

void Framebuffer::circle (
    int cx, int cy, int radius, Colour colour, bool filled
)
{
    if (radius < 0)
        return;
    const auto spans = [&] (int along,
                            int across,
                            int along_size,
                            int across_size,
                            bool columns)
    {
        const auto first = std::max<std::int64_t>(
            0, std::int64_t{along} - radius
        );
        const auto last = std::min<std::int64_t>(
            along_size - 1, std::int64_t{along} + radius
        );
        for (auto coordinate = first; coordinate <= last;
             ++coordinate)
        {
            const auto offset = coordinate - along;
            const auto remaining =
                std::int64_t{radius} * radius -
                offset * offset;
            auto reach = static_cast<std::int64_t>(
                std::sqrt(static_cast<double>(remaining))
            );
            if (reach * reach > remaining)
                --reach;
            else if ((reach + 1) * (reach + 1) <= remaining)
                ++reach;
            const auto low = across - reach;
            const auto high = across + reach;
            if (filled)
            {
                if (high >= 0 && low < across_size)
                    horizontal(std::max<std::int64_t>(0,
                                                      low),
                               std::min<std::int64_t>(
                                   across_size - 1, high
                               ),
                               coordinate,
                               colour);
                continue;
            }
            for (const auto edge : {low, high})
            {
                if (edge < 0 || edge >= across_size)
                    continue;
                if (columns)
                    plot(coordinate, edge, colour);
                else
                    plot(edge, coordinate, colour);
            }
        }
    };
    spans(cy, cx, extent_.height, extent_.width, false);
    if (!filled)
        spans(cx, cy, extent_.width, extent_.height, true);
}

void Framebuffer::save_ppm (
    const std::filesystem::path &path
) const
{
    std::ofstream file;
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.open(path, std::ios::binary);
    file << "P6\n"
         << extent_.width << ' ' << extent_.height
         << "\n255\n";
    std::vector<char> bytes(
        static_cast<std::size_t>(extent_.width) * 3
    );
    for (int y = 0; y < extent_.height; ++y)
    {
        std::size_t offset = 0;
        for (const Colour colour : row(y))
        {
            bytes[offset++] = static_cast<char>(colour.r);
            bytes[offset++] = static_cast<char>(colour.g);
            bytes[offset++] = static_cast<char>(colour.b);
        }
        file.write(
            bytes.data(),
            static_cast<std::streamsize>(bytes.size())
        );
    }
    file.close();
}
} // namespace aviator
