#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <string_view>

namespace pmt {

enum class Connectivity { C4, C8, C6, C26 };

struct Offset {
    int dx, dy, dz;
};

// Neighbour offsets of each connectivity. C4 and C8 are 2D (dz = 0), C6 and C26 are 3D.
inline constexpr std::array<Offset, 4> kOffsetsC4{{{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}}};
// C8 lists W and E first: the order in which the
// flooding in compute_maxtree tries neighbours affects its speed.
inline constexpr std::array<Offset, 8> kOffsetsC8{
    {{-1, 0, 0}, {1, 0, 0}, {-1, -1, 0}, {0, -1, 0}, {1, -1, 0}, {-1, 1, 0}, {0, 1, 0}, {1, 1, 0}}};
inline constexpr std::array<Offset, 6> kOffsetsC6{
    {{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}}};
inline constexpr std::array<Offset, 26> kOffsetsC26 = [] {
    std::array<Offset, 26> a{};
    int k = 0;
    for (int dz = -1; dz <= 1; ++dz)
        for (int dy = -1; dy <= 1; ++dy)
            for (int dx = -1; dx <= 1; ++dx)
                if (dx != 0 || dy != 0 || dz != 0) a[static_cast<std::size_t>(k++)] = {dx, dy, dz};
    return a;
}();

// Compile-time offsets of a connectivity.
template <Connectivity C>
constexpr const auto& neighbor_offsets() {
    if constexpr (C == Connectivity::C4) return kOffsetsC4;
    else if constexpr (C == Connectivity::C8) return kOffsetsC8;
    else if constexpr (C == Connectivity::C6) return kOffsetsC6;
    else return kOffsetsC26;
}

inline std::span<const Offset> neighbor_offsets(Connectivity c) {
    switch (c) {
        case Connectivity::C4: return kOffsetsC4;
        case Connectivity::C8: return kOffsetsC8;
        case Connectivity::C6: return kOffsetsC6;
        case Connectivity::C26: return kOffsetsC26;
    }
    throw std::invalid_argument("unknown connectivity");
}

constexpr bool is_3d(Connectivity c) { return c == Connectivity::C6 || c == Connectivity::C26; }

inline std::string_view name(Connectivity c) {
    switch (c) {
        case Connectivity::C4: return "2d4";
        case Connectivity::C8: return "2d8";
        case Connectivity::C6: return "3d6";
        case Connectivity::C26: return "3d26";
    }
    return "?";
}

}  // namespace pmt
