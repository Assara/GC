#pragma once
#include <cstdio>
#include <cstdlib>
#include <string_view>

namespace gc_io {
// Fatal input/invariant failures terminate the command. Recoverable operations
// keep their explicit bool/optional results; no stack unwinding is required.
[[noreturn]] inline void fail(std::string_view message) noexcept {
    std::fwrite(message.data(), 1, message.size(), stderr);
    std::fputc('\n', stderr);
    std::fflush(stderr);
    std::exit(EXIT_FAILURE);
}
} // namespace gc_io
