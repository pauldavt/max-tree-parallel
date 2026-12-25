#pragma once

// Order-preserving map of values (unsigned, signed, floating-point) to
// unsigned integers, used to sort and compare values by their bits.

#include <bit>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace pmt {

namespace detail {

// Sort key of a value: an unsigned integer of the same width, in the same
// order. Unsigned integers are their own key; signed ones flip the sign bit.
// IEEE floats flip the sign bit of positive values and every bit of negative
// ones (the bits of negative floats grow with the magnitude); -0 is mapped
// like +0, since the two compare equal. NaN has no place in the order.
template <class T>
auto sort_key(T v) {
    static_assert(std::is_arithmetic_v<T>, "sort_key: integer or floating-point values");
    if constexpr (std::is_floating_point_v<T>) {
        static_assert(std::numeric_limits<T>::is_iec559 && (sizeof(T) == 4 || sizeof(T) == 8),
                      "sort_key: IEEE float or double");
        using U = std::conditional_t<sizeof(T) == 4, std::uint32_t, std::uint64_t>;
        constexpr int kTop = std::numeric_limits<U>::digits - 1;
        const U b = std::bit_cast<U>(v == T(0) ? T(0) : v);
        const U negative = static_cast<U>(U{0} - (b >> kTop));  // all ones if the sign bit is set
        return static_cast<U>(b ^ (negative | U{1} << kTop));
    } else if constexpr (std::is_signed_v<T>) {
        using U = std::make_unsigned_t<T>;
        return static_cast<U>(static_cast<U>(v) ^ U{1} << (std::numeric_limits<U>::digits - 1));
    } else {
        return v;
    }
}

}  // namespace detail

}  // namespace pmt
