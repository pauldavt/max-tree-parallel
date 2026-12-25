#pragma once

// Checks of max-trees, and their comparison up to the choice of pixels.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "pmt/tile/maxtree_types.hpp"

namespace pmt {

// Checks the structural invariants of an injective max-tree, whose order is
// the pixels sorted by (value, index); returns an empty string if they hold,
// otherwise a description of the first violation.
template <class T, class Index>
std::string check_maxtree(std::span<const T> f, const MaxTree<Index>& t) {
    const std::size_t n = f.size();
    if (t.parent.size() != n || t.order.size() != n) return "size mismatch";
    std::vector<char> seen(n, 0);
    for (Index p : t.order) {
        if (p >= n || seen[p]) return "order is not a permutation";
        seen[p] = 1;
    }
    const Index root = t.root();
    if (t.parent[root] != root) return "root is not its own parent";
    // Every pixel comes after its parent in order, so following parents ends at the root.
    std::fill(seen.begin(), seen.end(), char{0});
    seen[root] = 1;
    for (std::size_t i = 1; i < n; ++i) {
        const Index p = t.order[i];
        const Index q = t.parent[p];
        if (q == p) return "second root";
        if (!seen[q]) return "parent after child in order";
        if (f[q] > f[p]) return "parent value above child value";
        if (f[t.order[i - 1]] > f[p] || (f[t.order[i - 1]] == f[p] && t.order[i - 1] > p))
            return "order is not sorted by (value, index)";
        seen[p] = 1;
    }
    return {};
}

// A max-tree up to the choice of pixels among equal values: for every pixel,
// its node (the lowest-index pixel joined to it by parent links between equal
// values) and that node's parent node. Two trees with equal node_tree are the
// same max-tree. Empty if `parent` is not a tree (a cycle, more than one root,
// or a parent with a higher value). Linear time.
template <class T, class Index = std::uint32_t>
std::vector<std::pair<Index, Index>> node_tree(std::span<const T> v, std::span<const std::type_identity_t<Index>> parent) {
    const std::size_t n = v.size();
    if (parent.size() != n) return {};
    std::size_t roots = 0;
    std::vector<std::uint8_t> state(n, 0);  // 0 new, 1 on the current path, 2 done
    std::vector<Index> path;
    for (Index x = 0; x < n; ++x) {
        if (parent[x] >= n) return {};
        if (parent[x] == x)
            ++roots;
        else if (v[parent[x]] > v[x])
            return {};
        path.clear();
        Index y = x;
        while (state[y] == 0 && parent[y] != y) {
            state[y] = 1;
            path.push_back(y);
            y = parent[y];
        }
        if (state[y] == 1) return {};
        for (const Index z : path) state[z] = 2;
        state[y] = 2;
    }
    if (roots != 1) return {};
    std::vector<Index> uf(n);
    std::iota(uf.begin(), uf.end(), Index{0});
    auto find = [&](Index x) {
        while (uf[x] != x) x = uf[x] = uf[uf[x]];
        return x;
    };
    for (Index x = 0; x < n; ++x)
        if (v[parent[x]] == v[x]) {
            const Index a = find(x), b = find(parent[x]);
            if (a != b) uf[std::max(a, b)] = std::min(a, b);
        }
    std::vector<Index> node_parent(n);
    for (Index x = 0; x < n; ++x) node_parent[find(x)] = find(x);
    for (Index x = 0; x < n; ++x)
        if (v[parent[x]] != v[x]) node_parent[find(x)] = find(parent[x]);
    std::vector<std::pair<Index, Index>> out(n);
    for (Index x = 0; x < n; ++x) out[x] = {find(x), node_parent[find(x)]};
    return out;
}

}  // namespace pmt
