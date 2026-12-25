#pragma once

// prefetch(p): hint that *p will be read soon (no effect on compilers without
// a prefetch intrinsic). Used ahead of random accesses whose addresses are
// known early, such as union-find over a sorted edge list.

#if defined(_MSC_VER) && !defined(__clang__) && (defined(_M_X64) || defined(_M_IX86))
#include <xmmintrin.h>
#endif

namespace pmt::detail {

inline void prefetch(const void* p) {
#if defined(__GNUC__) || defined(__clang__)
    __builtin_prefetch(p);
#elif defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
    _mm_prefetch(static_cast<const char*>(p), _MM_HINT_T0);
#else
    (void)p;
#endif
}

}  // namespace pmt::detail
