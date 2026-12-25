#pragma once

// Max-tree of a tile by union-find (Berger et al., "Effective component tree
// computation with application to pattern recognition in astronomical
// imaging", ICIP 2007): the reference for compute_maxtree.

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "pmt/common/connectivity.hpp"
#include "pmt/common/image.hpp"
#include "pmt/tile/maxtree_types.hpp"
#include "pmt/tile/sort.hpp"

namespace pmt {

namespace detail {

template <class Index>
Index find_root(std::span<Index> zpar, Index p) {
    while (zpar[p] != p) {  // path halving
        zpar[p] = zpar[zpar[p]];
        p = zpar[p];
    }
    return p;
}

}  // namespace detail

// Reference implementation: union-find in decreasing value order (Berger et
// al.). The injective max-tree of the pixels ordered by (value, index): the
// same tree as compute_maxtree's.
// `scratch` must have size f.size(); it is used for sorting and union-find.
// Slower than compute_maxtree (flooding): every pixel needs about two finds,
// each a chain of dependent loads and stores with unpredictable branches.
template <class T, class Index>
void compute_maxtree_union_find(std::span<const T> f, const Shape& shape, Connectivity conn,
                                std::span<Index> parent, std::span<Index> order, std::span<Index> scratch) {
    static_assert(std::is_unsigned_v<Index>);
    const std::size_t n = f.size();
    constexpr Index kUnset = std::numeric_limits<Index>::max();
    if (n != shape.count() || parent.size() != n || order.size() != n || scratch.size() != n)
        throw std::invalid_argument("compute_maxtree_union_find: size mismatch");
    if (n == 0) throw std::invalid_argument("compute_maxtree_union_find: empty image");
    if (n > static_cast<std::size_t>(kUnset))  // need indices 0..n-1 < kUnset
        throw std::invalid_argument("compute_maxtree_union_find: image too large for index type");

    detail::sort_by_value<T, Index>(f, order, scratch);

    const int w = shape.size[0], h = shape.size[1], d = shape.size[2];
    const auto offsets = neighbor_offsets(conn);
    struct Nb {
        int dx, dy, dz;
        std::ptrdiff_t delta;
    };
    std::array<Nb, 26> nbs{};
    std::size_t nnb = 0;
    for (const Offset& o : offsets)
        nbs[nnb++] = {o.dx, o.dy, o.dz,
                      o.dx + static_cast<std::ptrdiff_t>(w) * (o.dy + static_cast<std::ptrdiff_t>(h) * o.dz)};

    // Union-find in decreasing value order. scratch is zpar (union-find parent).
    std::span<Index> zpar = scratch;
    std::fill(zpar.begin(), zpar.end(), kUnset);
    const int wh = w * h;
    for (std::size_t i = n; i-- > 0;) {
        const Index p = order[i];
        parent[p] = p;
        zpar[p] = p;
        const int z = static_cast<int>(p / static_cast<std::size_t>(wh));
        const int rem = static_cast<int>(p - static_cast<std::size_t>(z) * static_cast<std::size_t>(wh));
        const int y = rem / w;
        const int x = rem - y * w;
        for (std::size_t k = 0; k < nnb; ++k) {
            const Nb& nb = nbs[k];
            const int nx = x + nb.dx, ny = y + nb.dy, nz = z + nb.dz;
            if (static_cast<unsigned>(nx) >= static_cast<unsigned>(w) ||
                static_cast<unsigned>(ny) >= static_cast<unsigned>(h) ||
                static_cast<unsigned>(nz) >= static_cast<unsigned>(d))
                continue;
            const Index q = static_cast<Index>(static_cast<std::ptrdiff_t>(p) + nb.delta);
            if (zpar[q] == kUnset) continue;  // not processed yet
            const Index r = detail::find_root(zpar, q);
            if (r != p) {
                parent[r] = p;
                zpar[r] = p;
            }
        }
    }
}

template <class T, class Index>
MaxTree<Index> compute_maxtree_union_find(std::span<const T> f, const Shape& shape, Connectivity conn) {
    MaxTree<Index> t;
    t.parent.resize(f.size());
    t.order.resize(f.size());
    std::vector<Index> scratch(f.size());
    compute_maxtree_union_find<T, Index>(f, shape, conn, t.parent, t.order, scratch);
    return t;
}

}  // namespace pmt
