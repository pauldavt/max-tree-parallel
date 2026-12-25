#pragma once

// Buffer<T>: a std::vector whose resize does not value-initialize new
// elements (for trivial T they stay uninitialized), for large buffers that are
// written before they are read. This skips zero-filling, and pages of a buffer
// that are never written are never touched. On Linux, allocations of at least
// 2 MiB are aligned to 2 MiB and marked for transparent huge pages
// (madvise), which cuts page faults and TLB misses.

#include <cstddef>
#include <cstdlib>
#include <memory>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(__linux__)
#include <sys/mman.h>
#endif

namespace pmt {

template <class T, class A = std::allocator<T>>
struct DefaultInitAllocator : A {
    using A::A;
    template <class U>
    struct rebind {
        using other = DefaultInitAllocator<U, typename std::allocator_traits<A>::template rebind_alloc<U>>;
    };
#if defined(__linux__)
    static constexpr std::size_t kHugePage = std::size_t{2} << 20;
    T* allocate(std::size_t n) {
        const std::size_t bytes = n * sizeof(T);
        if (bytes < kHugePage || alignof(T) > kHugePage) return A::allocate(n);
        const std::size_t size = (bytes + kHugePage - 1) / kHugePage * kHugePage;
        void* p = std::aligned_alloc(kHugePage, size);
        if (!p) throw std::bad_alloc();
        madvise(p, size, MADV_HUGEPAGE);  // a hint: failure is harmless
        return static_cast<T*>(p);
    }
    void deallocate(T* p, std::size_t n) {
        if (n * sizeof(T) < kHugePage || alignof(T) > kHugePage) return A::deallocate(p, n);
        std::free(p);
    }
#endif
    template <class U>
    void construct(U* p) noexcept(std::is_nothrow_default_constructible_v<U>) {
        ::new (static_cast<void*>(p)) U;
    }
    template <class U, class... Args>
    void construct(U* p, Args&&... args) {
        std::allocator_traits<A>::construct(static_cast<A&>(*this), p, std::forward<Args>(args)...);
    }
};

template <class T>
using Buffer = std::vector<T, DefaultInitAllocator<T>>;

}  // namespace pmt
