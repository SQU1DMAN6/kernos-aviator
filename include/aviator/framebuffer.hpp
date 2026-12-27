#pragma once

#include "aviator/configuration.hpp"

#include <cstdint>
#include <filesystem>
#include <span>
#include <vector>

namespace aviator
{
struct Colour
{
    std::uint8_t r, g, b, a = 255;
    bool operator== (const Colour &) const = default;
};

class Framebuffer
{
  public:
    static constexpr auto pixel_format =
        "RGBA8888 (R,G,B,A bytes)";
    explicit Framebuffer (Extent extent,
                          std::size_t stride = 0);
    void resize (Extent extent, std::size_t stride = 0);
    Extent extent () const
    {
        return extent_;
    }
    std::size_t stride () const
    {
        return stride_ * sizeof(Colour);
    }
    std::size_t allocation_size () const
    {
        return pixels_.size() * sizeof(Colour);
    }
    std::span<const Colour> pixels () const
    {
        return pixels_;
    }
    std::span<Colour> row (int y);
    std::span<const Colour> row (int y) const;
    void clear (Colour colour);
    void plot (int x, int y, Colour colour);
    void horizontal (int x0, int x1, int y, Colour colour);
    void vertical (int y0, int y1, int x, Colour colour);
    void
    line (int x0, int y0, int x1, int y1, Colour colour);
    void
    rectangle (Rect bounds, Colour colour, bool filled);
    void circle (int cx,
                 int cy,
                 int radius,
                 Colour colour,
                 bool filled);
    void save_ppm (const std::filesystem::path &path) const;

  private:
    Extent extent_{};
    std::size_t stride_{};
    std::vector<Colour> pixels_;
};
} // namespace aviator
