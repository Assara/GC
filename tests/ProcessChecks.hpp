#pragma once
#include <cassert>
#include <cerrno>
#include <cstdio>
#include <string>
#include <string_view>
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "IO/Error.hpp"
namespace test_support {
// Release OpenMP workers before fork; the child may create its own worker pool.
// Match diagnostics as well as exit status so crashes do not count as rejection.
template <class Function> bool fails(Function function, std::string_view expected = {}) {
#ifdef _OPENMP
    if (omp_pause_resource_all(omp_pause_hard))
        gc_io::fail("cannot pause OpenMP workers for process test");
#endif
    std::fflush(nullptr);
    int pipefd[2];
    if (::pipe(pipefd))
        gc_io::fail("test pipe failed");
    const auto pid = ::fork();
    if (pid < 0)
        gc_io::fail("test fork failed");
    if (!pid) {
        ::close(pipefd[0]);
        if (::dup2(pipefd[1], STDERR_FILENO) < 0)
            ::_exit(2);
        ::close(pipefd[1]);
        function();
        ::_exit(0);
    }
    ::close(pipefd[1]);
    std::string diagnostic;
    char buffer[1024];
    for (;;) {
        auto n = ::read(pipefd[0], buffer, sizeof(buffer));
        if (n < 0) {
            if (errno == EINTR)
                continue;
            gc_io::fail("test diagnostic read failed");
        }
        if (!n)
            break;
        diagnostic.append(buffer, n);
    }
    ::close(pipefd[0]);
    int status = 0;
    while (::waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR)
            gc_io::fail("test wait failed");
    }
    return WIFEXITED(status) && WEXITSTATUS(status) == 1 && !diagnostic.empty() &&
           diagnostic.find(expected) != std::string::npos;
}
class shared_counter {
    std::size_t *value_;

  public:
    shared_counter() {
        auto *p = ::mmap(nullptr, sizeof(std::size_t), PROT_READ | PROT_WRITE,
                         MAP_SHARED | MAP_ANONYMOUS, -1, 0);
        if (p == MAP_FAILED)
            gc_io::fail("shared test counter failed");
        value_ = static_cast<std::size_t *>(p);
        *value_ = 0;
    }
    ~shared_counter() { ::munmap(value_, sizeof(*value_)); }
    shared_counter(const shared_counter &) = delete;
    operator std::size_t &() { return *value_; }
};
} // namespace test_support
