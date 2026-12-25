#pragma once

#include <cstdint>

#include "pmt/common/image.hpp"

namespace pmt {

// Power-law (1/f^beta) noise: white Gaussian noise filtered in the Fourier
// domain so that its power spectrum falls off as |f|^-beta (amplitude
// |f|^(-beta/2)), with frequencies in cycles per sample on each axis. The DC
// component is removed. Every extent must be a power of two.
Image<float> power_law_noise(const Shape& shape, double beta, std::uint64_t seed);

// Linearly maps [min, max] of the image to [0, 65535].
Image<std::uint16_t> quantize_u16(const Image<float>& image);

}  // namespace pmt
