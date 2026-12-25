#pragma once

// Attributes on a max-tree: sort_edges (the tree as edges sorted by parent),
// leaffix (from the leaves up), rootfix (from the roots down) and
// rootfix_direct (the direct filter as a specialized rootfix).

#include "pmt/attribute/edges.hpp"
#include "pmt/attribute/leaffix.hpp"
#include "pmt/attribute/rootfix.hpp"
#include "pmt/attribute/rootfix_direct.hpp"
