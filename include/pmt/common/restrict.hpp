#pragma once

// PMT_RESTRICT: the C99 `restrict` qualifier, which standard C++ lacks, as
// the compiler's extension (GCC, Clang, MSVC), or nothing elsewhere (the code
// stays valid C++). A restrict pointer promises that the memory it accesses
// is accessed through no other pointer in its scope, so the compiler need not
// reload other memory after a store through it. GCC and Clang honour it
// reliably on function parameters (also once the function is inlined), much
// less on local variables and class members: put it on parameters.

#if defined(__GNUC__) || defined(__clang__)
#define PMT_RESTRICT __restrict__
#elif defined(_MSC_VER)
#define PMT_RESTRICT __restrict
#else
#define PMT_RESTRICT
#endif
