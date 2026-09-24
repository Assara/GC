#pragma once
#include "IO/Text.hpp"

#include <algorithm>
#include <bit>
#include <charconv>
#include <cstdlib>
#include "IO/Filesystem.hpp"
#include <limits>
#include "IO/Error.hpp"
#include <string>
#include <string_view>
#include "LinearProbeSet.hpp"

namespace GraphGeneration {

// MemAvailable already excludes the resident parents. Leave half the remaining
// headroom for the OS, worker scratch space and later growth. Also honour finite
// cgroup-v2 limits at every ancestor of the current process's group.
inline std::size_t split_reservation_budget() {
    std::string text;
    std::size_t available = 0;
    if (gc_io::read_text("/proc/meminfo", text)) {
        gc_io::tokens fields(text);
        for (auto key = fields.next(); !key.empty(); key = fields.next())
            if (key == "MemAvailable:") { fields.read(available); break; }
    }
    available *= 1024;
    if (gc_io::read_text("/proc/self/cgroup", text)) {
        gc_io::tokens lines(text);
        for (auto line = lines.next(); !line.empty(); line = lines.next()) {
            if (!line.starts_with("0::/")) continue;
            const std::string root = "/sys/fs/cgroup";
            auto group = root;
            // Normalize the kernel path without allowing traversal above root.
            std::vector<std::string> components;
            auto relative = line.substr(4);
            while (!relative.empty()) {
                auto slash = relative.find('/');
                auto part = relative.substr(0, slash);
                if (part == "..") { if (!components.empty()) components.pop_back(); }
                else if (!part.empty() && part != ".") components.emplace_back(part);
                if (slash == std::string_view::npos) break;
                relative.remove_prefix(slash + 1);
            }
            for (const auto& part : components) group = gc_io::join(group, part);
            for (;;) {
                std::string limit_text, used_text;
                std::size_t limit, used;
                if (gc_io::read_text(gc_io::join(group, "memory.max"), limit_text)
                    && gc_io::read_text(gc_io::join(group, "memory.current"), used_text)
                    && gc_io::tokens(limit_text).read(limit) && gc_io::tokens(used_text).read(used))
                    available = std::min(available, limit > used ? limit - used : 0);
                if (group == root) break;
                group = gc_io::parent_path(group);
            }
            break;
        }
    }
    auto budget = available / 2;
    // Optional reservation cap, not a process-wide memory limit. Useful when
    // sharing the machine and for exercising the step-down on small runs.
    if (const char* value = std::getenv("GC_TRIANGLE_RESERVE_MIB")) {
        std::string_view input(value);
        std::size_t mib = 0;
        const auto [end, error] = std::from_chars(input.data(), input.data() + input.size(), mib);
        constexpr std::size_t unit = 1024 * 1024;
        if (error != std::errc{} || end != input.data() + input.size()
            || mib > std::numeric_limits<std::size_t>::max() / unit)
            gc_io::fail("GC_TRIANGLE_RESERVE_MIB must be a nonnegative integer");
        budget = std::min(budget, mib * unit);
    }
    return budget;
}

// Account for actual power-of-two table allocations, not just graph payload.
// Work from the byte budget first, so even an enormous estimate cannot overflow.
template <linear_probe_value Entry>
std::size_t step_down_split_reservation(std::size_t estimate, std::size_t buckets,
                                      std::size_t budget) {
    if (!buckets) return 0;
    using Set = linear_probe_set<Entry>;
    const auto slots = std::bit_floor(budget / buckets / sizeof(Entry));
    if (slots < Set::MINIMUM_CAPACITY) return 0;
    const auto supported = (slots / Set::LOAD_DENOMINATOR) * Set::LOAD_NUMERATOR * buckets;
    while (estimate > supported) estimate /= 2;
    return estimate;
}

} // namespace GraphGeneration
