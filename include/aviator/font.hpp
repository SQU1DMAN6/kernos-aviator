#pragma once

#include "aviator/framebuffer.hpp"

#include <optional>
#include <string_view>

namespace aviator
{
enum class BitmapFont
{
    kernos_8x16,
    kernos_16x32
};

struct TextStyle
{
    BitmapFont font = BitmapFont::kernos_8x16;
    Colour foreground{255, 255, 255};
    std::optional<Colour> background;
    int character_spacing = 0;
    int line_spacing = 0;
};

Extent glyph_size (BitmapFont font);
void draw_glyph (Framebuffer &frame,
                 int x,
                 int y,
                 unsigned char glyph,
                 const TextStyle &style);
void draw_text (Framebuffer &frame,
                int x,
                int y,
                std::string_view text,
                const TextStyle &style);
} // namespace aviator
