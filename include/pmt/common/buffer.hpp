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
#include <utility>
#include <vector>

#if defined(__linux__)
#include <sys/mman.h>
#endif

namespace pmt {

// The allocator of Buffer: std::vector constructs new elements through
// construct(p), with no arguments, and this one default-initializes them (a
// no-op for trivial types). Any other construction is the usual one.
template <class T>
class UninitializedAllocator {
public:
    using value_type = T;

    UninitializedAllocator() noexcept = default;
    template <class U>
    UninitializedAllocator(const UninitializedAllocator<U>&) noexcept {}

    T* allocate(std::size_t n) {
#if defined(__linux__)
        const std::size_t bytes = n * sizeof(T);
        if (huge(bytes)) {
            const std::size_t size = (bytes + kHugePage - 1) / kHugePage * kHugePage;
            void* p = std::aligned_alloc(kHugePage, size);
            if (!p) throw std::bad_alloc();
            madvise(p, size, MADV_HUGEPAGE);  // a hint: failure is harmless
            return static_cast<T*>(p);
        }
#endif
        return std::allocator<T>().allocate(n);
    }

    void deallocate(T* p, std::size_t n) noexcept {
#if defined(__linux__)
        if (huge(n * sizeof(T))) {
            std::free(p);
            return;
        }
#endif
        std::allocator<T>().deallocate(p, n);
    }

    template <class U, class... Args>
    void construct(U* p, Args&&... args) {
        if constexpr (sizeof...(Args) == 0)
            ::new (static_cast<void*>(p)) U;
        else
            ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...);
    }

    friend bool operator==(const UninitializedAllocator&, const UninitializedAllocator&) noexcept { return true; }

private:
#if defined(__linux__)
    static constexpr std::size_t kHugePage = std::size_t{2} << 20;
    static constexpr bool huge(std::size_t bytes) { return bytes >= kHugePage && alignof(T) <= kHugePage; }
#endif
};

template <class T>
using Buffer = std::vector<T, UninitializedAllocator<T>>;

}  // namespace pmt
