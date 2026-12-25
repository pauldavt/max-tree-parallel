#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

namespace pmt {

// Extent of a 2D or 3D image along x, y and z. A 2D image has z = 1.
// Linear index: x + w * (y + h * z).
struct Shape {
    std::array<int, 3> size{1, 1, 1};

    [[nodiscard]] std::size_t count() const {
        return static_cast<std::size_t>(size[0]) * static_cast<std::size_t>(size[1]) *
               static_cast<std::size_t>(size[2]);
    }
    [[nodiscard]] bool is_3d() const { return size[2] > 1; }
    friend bool operator==(const Shape&, const Shape&) = default;
};

// Linear index of pixel (x, y, z) in an image of shape s.
[[nodiscard]] inline std::size_t pixel_index(const Shape& s, int x, int y, int z) {
    return static_cast<std::size_t>(x) +
           static_cast<std::size_t>(s.size[0]) *
               (static_cast<std::size_t>(y) + static_cast<std::size_t>(s.size[1]) * static_cast<std::size_t>(z));
}

// Read-only view of pixels owned elsewhere (an Image, a NumPy array, ...):
// shape.count() values of type T at `pixels`, x fastest. What the max-tree
// code takes, so the pixels are never copied.
template <class T>
struct ImageView {
    Shape shape;
    const T* pixels = nullptr;

    [[nodiscard]] const T* data() const { return pixels; }
    [[nodiscard]] std::size_t size() const { return shape.count(); }
    [[nodiscard]] std::size_t index(int x, int y, int z = 0) const { return pixel_index(shape, x, y, z); }
    const T& at(int x, int y, int z = 0) const { return pixels[index(x, y, z)]; }
};

// The type the max-tree code computes in for pixels of type T: for a signed
// integer the unsigned type of its width (the pixels' sign bit flipped as
// they are read, which keeps their order), else T. So a signed image runs the
// code of the unsigned type, without a copy.
template <class T>
using pixel_code_t =
    typename std::conditional_t<std::is_integral_v<T> && std::is_signed_v<T>, std::make_unsigned<T>,
                                std::type_identity<T>>::type;

namespace detail {

// The pixels as the max-tree code reads them: values of type U (pixel_code_t
// of the image's type), bits[i] ^ flip for an integer U.
template <class U>
struct PixelView {
    Shape shape;
    const U* bits = nullptr;
    U flip{};  // the sign bit for a signed image, else 0 (unused for floating point)

    [[nodiscard]] std::size_t size() const { return shape.count(); }
    [[nodiscard]] std::size_t index(int x, int y, int z = 0) const { return pixel_index(shape, x, y, z); }
    U operator[](std::size_t i) const {
        if constexpr (std::is_integral_v<U>) return static_cast<U>(bits[i] ^ flip);
        else return bits[i];
    }
};

// The view of an image's pixels in pixel_code_t of its type. A signed integer
// and its unsigned type may alias, so the pixels are read in place.
template <class T>
PixelView<pixel_code_t<T>> pixel_view(ImageView<T> image) {
    using U = pixel_code_t<T>;
    if constexpr (std::is_same_v<U, T>) {
        return {image.shape, image.pixels, U{}};
    } else {
        return {image.shape, reinterpret_cast<const U*>(image.pixels),
                static_cast<U>(U{1} << (std::numeric_limits<U>::digits - 1))};
    }
}

}  // namespace detail

// An image that owns its pixels: shape.count() values, x fastest.
template <class T>
struct Image {
    Shape shape;
    std::vector<T> data;

    Image() = default;
    explicit Image(Shape s) : shape(s), data(s.count()) {}

    [[nodiscard]] ImageView<T> view() const { return {shape, data.data()}; }

    T& at(int x, int y, int z = 0) { return data[index(x, y, z)]; }
    const T& at(int x, int y, int z = 0) const { return data[index(x, y, z)]; }

    [[nodiscard]] std::size_t index(int x, int y, int z = 0) const { return pixel_index(shape, x, y, z); }
};

}  // namespace pmt
