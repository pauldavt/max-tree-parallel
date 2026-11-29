#pragma once

#include "../common.h"
#include "../misc/edge.h"
#include "rank_set.h"

NAMESPACE_PMT
 
template <typename index_t>
void maxtree_union_by_rank(
  Edge<index_t>* sorted_edges,
  size_t idx_begin,
  size_t idx_end,
  RankSet<index_t>* sets,
  index_t* parents)
{
  Edge<index_t>* edges_end = sorted_edges + idx_end;
  Edge<index_t>* edges_begin = sorted_edges + idx_begin;

  while (edges_end-- > edges_begin)
  {
    Edge<index_t>& e = *edges_end;

    if (e.a_ == e.b_) continue;

    index_t set_a = compress_path(sets, e.a_);
    index_t set_b = compress_path(sets, e.b_);

    if (set_a == set_b) continue;

    index_t cc_root_b = sets[set_b].load();
    index_t cc_root_a = sets[set_a].load();
    index_t cc_root;

    // Every child is attached to e.a_ (the pixel owning the edge) rather than
    // to the component root of its set. Both have the same value, so the
    // max-tree is unchanged, but each pixel now gets at most one child per
    // edge with a_ == pixel, which bounds the in-degree by 4 in 2-d (4-conn.).
    if (parents[cc_root_b] != cc_root_b)
    { 
      // Parent of cc_root_b was set earlier (it lies in a lower partition).
      // This can happen if there are nodes in the connected component 
      // with the same image value (and higher index) as the connected
      // component root, but are processed earlier.
      // Let cc_root_a take over that parent, and hang cc_root_b below e.a_.
      cc_root = cc_root_a;
      parents[cc_root_a] = parents[cc_root_b];
      parents[cc_root_b] = e.a_;
    }
    else
    {
      cc_root = cc_root_a;
      parents[cc_root_b] = e.a_;
    }

    merge_sets(sets, set_a, set_b, cc_root);
  }
} 

NAMESPACE_PMT_END