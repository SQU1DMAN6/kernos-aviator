#include "aviator/font.hpp"

#include <algorithm>
#include <cstdint>

extern "C"
{
    extern const std::uint8_t kernos_font8x16[256][16];
    extern const std::uint8_t kernos_font16x32[256][64];
}

namespace aviator
{
Extent glyph_size (
    BitmapFont font
)
{
    return font == BitmapFont::kernos_8x16 ? Extent{8, 16}
                                           : Extent{16, 32};
}

void draw_glyph (
    Framebuffer &frame,
    int x,
    int y,
    unsigned char glyph,
    const TextStyle &style
)
{
    const auto [width, height] = glyph_size(style.font);
    const auto extent = frame.extent();
    if (x <= -width || y <= -height || x >= extent.width ||
        y >= extent.height)
        return;

    const auto *bits = width == 8 ? kernos_font8x16[glyph]
                                  : kernos_font16x32[glyph];
    const int stride = width / 8;
    const int first_column = std::max(0, -x);
    const int last_column =
        std::min(width, extent.width - x);
    const int first_row = std::max(0, -y);
    const int last_row =
        std::min(height, extent.height - y);
    for (int row = first_row; row < last_row; ++row)
    {
        auto pixels = frame.row(y + row);
        for (int col = first_column; col < last_column;
             ++col)
        {
            if (bits[row * stride + col / 8] &
                (0x80U >> (col % 8)))
                pixels[x + col] = style.foreground;
            else if (style.background)
                pixels[x + col] = *style.background;
        }
    }
}

void draw_text (
    Framebuffer &frame,
    int x,
    int y,
    std::string_view text,
    const TextStyle &style
)
{
    const auto [width, height] = glyph_size(style.font);
    const auto extent = frame.extent();
    const std::int64_t advance =
        width +
        std::int64_t{std::max(0, style.character_spacing)};
    const std::int64_t line =
        height +
        std::int64_t{std::max(0, style.line_spacing)};
    std::int64_t column = x;
    std::int64_t row = y;
    for (const unsigned char character : text)
    {
        if (row >= extent.height)
            break;
        if (character == '\n')
        {
            column = x;
            row += line;
        }
        else if (column < extent.width)
        {
            if (column > -width && row > -height)
                draw_glyph(frame,
                           static_cast<int>(column),
                           static_cast<int>(row),
                           character >= 32 &&
                                   character <= 126
                               ? character
                               : '?',
                           style);
            column += advance;
        }
    }
}
} // namespace aviator
