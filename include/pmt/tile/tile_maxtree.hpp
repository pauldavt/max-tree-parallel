#pragma once

// Max-tree of a single small image (one tile).
//  - compute_maxtree: flooding with a bitset priority queue of pixel ranks.
//
// The index type is a template parameter. With std::uint16_t, compute_maxtree
// takes tiles of up to 2^16 pixels.
//
// Files: maxtree_types.hpp (MaxTree), sort.hpp (pixels by value),
// rank_queue.hpp and flood.hpp (compute_maxtree). The reference
// (compute_maxtree_union_find, after Berger et al., ICIP 2007) and the checks
// (check_maxtree, node_tree) are in tests/support.

#include "pmt/tile/flood.hpp"
#include "pmt/tile/maxtree_types.hpp"
