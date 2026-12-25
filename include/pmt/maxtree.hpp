#pragma once

// The max-tree of a whole image in one call: tile max-trees, partition,
// part max-trees. For control over the steps (workspaces kept between calls,
// the partition), see tile/tile_maxtrees.hpp and part_trees/part_maxtrees.hpp.

#include <algorithm>
#include <cstdint>
#include <utility>

#include "pmt/common/buffer.hpp"
#include "pmt/image.hpp"
#include "pmt/parallel/numa.hpp"
#include "pmt/part_trees/part_maxtrees.hpp"
#include "pmt/partition/graph.hpp"
#include "pmt/tile/tile_maxtrees.hpp"
#include "pmt/tile/tiling.hpp"

namespace pmt {

// The parent of every pixel (pixel indices in x-fastest order; a root is its
// own parent): an injective max-tree, one node per pixel, of an order that
// sorts the pixels by value (equal values in any order); no pixel has more
// children than neighbours in `conn`. The image has fewer pixels than Index
// can count. `parts`: the parts of the partition (0: one per thread of
// `topology`). The pixels are read in place, never copied.
template <class Index = std::uint32_t, class T>
Buffer<Index> maxtree(ImageView<T> image, Connectivity conn, unsigned parts = 0,
                      const numa::Topology& topology = *numa::Topology::system()) {
    if (parts == 0) parts = static_cast<unsigned>(std::max(topology.concurrency(), 1));
    parts = std::min(parts, 65536u);
    const auto tiles = make_tiles(image.shape);
    const auto trees = compute_tile_maxtrees(image, tiles, conn, topology);
    PartitionedGraph<pixel_code_t<T>, Index> pg;
    PartWorkspace<Index> ws;
    image_maxtree(image, trees, conn, parts, pg, ws, topology);
    return std::move(pg.parent);
}

// The same for an image that owns its pixels (no copy).
template <class Index = std::uint32_t, class T>
Buffer<Index> maxtree(const Image<T>& image, Connectivity conn, unsigned parts = 0,
                      const numa::Topology& topology = *numa::Topology::system()) {
    return maxtree<Index>(image.view(), conn, parts, topology);
}

}  // namespace pmt
