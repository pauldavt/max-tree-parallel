#pragma once

// Lock-free union-find over pixels, linking towards lower keys (value, index).

#include <atomic>
#include <utility>

namespace pmt {

namespace detail {

// key(x) < key(y): by value, then by index.
template <class Values>
struct KeyLess {
    Values v;  // v[x]: the value of node x (a pointer or a PixelView)
    template <class Index>
    bool operator()(Index x, Index y) const { return v[x] < v[y] || (v[x] == v[y] && x < y); }
};

template <class Index>
Index load(Index& x) { return std::atomic_ref(x).load(std::memory_order_relaxed); }
template <class Index>
void store(Index& x, Index v) { std::atomic_ref(x).store(v, std::memory_order_relaxed); }

// Root of x in a union-find forest whose links point to lower keys; safe to run
// concurrently with unite(). Path halving: x's new parent is still an ancestor.
template <class Index>
Index find(Index* root, Index x) {
    for (;;) {
        const Index p = load(root[x]);
        if (p == x) return x;
        const Index gp = load(root[p]);
        if (gp == p) return p;
        store(root[x], gp);
        x = gp;
    }
}

// Joins the sets of x and y; the root with the higher key is linked below the
// other, so a set's root is its lowest node. Lock-free.
template <class T, class Index>
void unite(Index* root, KeyLess<T> less, Index x, Index y) {
    for (;;) {
        x = find(root, x);
        y = find(root, y);
        if (x == y) return;
        if (less(x, y)) std::swap(x, y);  // now y < x: link x below y
        Index expected = x;
        if (std::atomic_ref(root[x]).compare_exchange_weak(expected, y, std::memory_order_relaxed)) return;
    }
}

}  // namespace detail

}  // namespace pmt
