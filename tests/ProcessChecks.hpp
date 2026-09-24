#pragma once
#include <cassert>
#include <cerrno>
#include <cstdio>
#include <sys/mman.h>
#include <sys/wait.h>
#include <sys/resource.h>
#include <csignal>
#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <cstdlib>
namespace test_support {
// Child processes isolate deliberate aborts from the test runner.
template <class Function> bool fails(Function function) {
#ifdef _OPENMP
    if (omp_pause_resource_all(omp_pause_hard)) std::abort();
#endif
    std::fflush(nullptr);
    const auto pid = ::fork();
    if (pid < 0) std::abort();
    if (!pid) {
        const rlimit limit{0,0};
        if (::setrlimit(RLIMIT_CORE,&limit)) ::_exit(2);
        function();
        ::_exit(0);
    }
    int status = 0;
    while (::waitpid(pid,&status,0) < 0)
        if (errno != EINTR) std::abort();
    return WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT;
}
class shared_counter {
    std::size_t *value_;

  public:
    shared_counter() {
        auto *p = ::mmap(nullptr, sizeof(std::size_t), PROT_READ | PROT_WRITE,
                         MAP_SHARED | MAP_ANONYMOUS, -1, 0);
        if (p == MAP_FAILED)
            std::abort();
        value_ = static_cast<std::size_t *>(p);
        *value_ = 0;
    }
    ~shared_counter() { ::munmap(value_, sizeof(*value_)); }
    shared_counter(const shared_counter &) = delete;
    operator std::size_t &() { return *value_; }
};
} // namespace test_support
