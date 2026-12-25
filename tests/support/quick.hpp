#pragma once

// The quick test set: a test run with the argument "quick" checks fewer
// cases, types and node counts on small images, to find bugs fast; without
// it, the full set (ctest -L quick / ctest -L full).

#include <string_view>

namespace pmt::testing {

inline bool quick = false;

inline void parse_args(int argc, char** argv) { quick = argc > 1 && std::string_view(argv[1]) == "quick"; }

}  // namespace pmt::testing
