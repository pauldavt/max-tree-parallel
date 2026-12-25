#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>

#include "pmt/common/connectivity.hpp"
#include "pmt/common/image.hpp"
#include "pmt/tile/tile_maxtree.hpp"
#include "pmt/parallel/numa.hpp"
#include "pmt/tile/tiling.hpp"

namespace pmt {

// Max-tree of one tile, with the tile's pixel values (in pixel_code_t of the
// image's type) copied out of the image so that indices refer to the tile's
// own linear layout.
template <class T>
struct TileMaxTree {
    Box box;
    std::vector<T> values;
    MaxTree<std::uint16_t> tree;  // injective
};

namespace detail {

// The tile's pixels, read as the max-tree code reads them (PixelView).
template <class U>
void extract_tile(PixelView<U> image, const Box& box, std::vector<U>& out) {
    out.resize(box.shape.count());
    std::size_t k = 0;
    for (int z = 0; z < box.shape.size[2]; ++z)
        for (int y = 0; y < box.shape.size[1]; ++y) {
            const std::size_t row = image.index(box.origin[0], box.origin[1] + y, box.origin[2] + z);
            for (int x = 0; x < box.shape.size[0]; ++x) out[k++] = image[row + static_cast<std::size_t>(x)];
        }
}

template <class U>
std::vector<TileMaxTree<U>> tile_maxtrees(PixelView<U> image, const std::vector<Box>& tiles, Connectivity conn,
                                          const numa::Topology& topology) {
    if (is_3d(conn) != image.shape.is_3d() && image.shape.is_3d())
        throw std::invalid_argument("2D connectivity on a 3D image");
    std::vector<TileMaxTree<U>> result(tiles.size());
    const std::vector<std::size_t> tile_split = topology.split(tiles.size());
    // NUMA: each tile runs on its node's threads; the image's pages are left
    // where they are.
    topology.parallel_for(std::span<const std::size_t>(tile_split), [&](std::size_t i) {
        TileMaxTree<U>& r = result[i];
        r.box = tiles[i];
        extract_tile(image, r.box, r.values);
        const std::size_t n = r.values.size();
        r.tree.parent.resize(n);
        r.tree.order.resize(n);
        thread_local MaxTreeWorkspace<std::uint16_t> ws;
        compute_maxtree<U, std::uint16_t>(r.values, r.box.shape, conn, r.tree.parent, r.tree.order, ws);
    });
    return result;
}

}  // namespace detail

// Computes the max-tree of every tile independently, in parallel over tiles,
// with 16-bit indices. Tiles must hold fewer than 2^16 pixels. The tiles are
// split into one contiguous range per NUMA node of `topology`
// (Topology::split), each computed by that node's threads, which also
// allocate (and first touch) the results. The tiles' values are in
// pixel_code_t<T> (common/image.hpp).
template <class T>
std::vector<TileMaxTree<pixel_code_t<T>>> compute_tile_maxtrees(
    ImageView<T> image, const std::vector<Box>& tiles, Connectivity conn,
    const numa::Topology& topology = *numa::Topology::system()) {
    return detail::tile_maxtrees(detail::pixel_view(image), tiles, conn, topology);
}

}  // namespace pmt
