#pragma once
#include "IO/Text.hpp"
#include "IO/File.hpp"
#include <array>
#include <cstdint>
#include <limits>
#include <string>

namespace VectorSpace {
// MT19937-64 with explicit state access. Its transition and textual checkpoint
// representation match std::mt19937_64, without using serialization streams.
class random_state {
    std::array<std::uint64_t, 312> state_{};
    std::size_t position_ = 312;

  public:
    using result_type = std::uint64_t;
    explicit random_state(std::uint64_t seed = 5489) {
        state_[0] = seed;
        for (std::size_t i = 1; i < state_.size(); ++i)
            state_[i] = 6364136223846793005ULL * (state_[i - 1] ^ (state_[i - 1] >> 62)) + i;
    }
    static constexpr result_type min() { return 0; }
    static constexpr result_type max() { return std::numeric_limits<result_type>::max(); }
    result_type operator()() {
        if (position_ == 312) {
            for (std::size_t i = 0; i < 312; ++i) {
                const auto x =
                    (state_[i] & 0xffffffff80000000ULL) | (state_[(i + 1) % 312] & 0x7fffffffULL);
                state_[i] =
                    state_[(i + 156) % 312] ^ (x >> 1) ^ ((x & 1) ? 0xb5026f5aa96619e9ULL : 0);
            }
            position_ = 0;
        }
        auto x = state_[position_++];
        x ^= (x >> 29) & 0x5555555555555555ULL;
        x ^= (x << 17) & 0x71d67fffeda60000ULL;
        x ^= (x << 37) & 0xfff7eee000000000ULL;
        return x ^ (x >> 43);
    }
    std::string save() const {
        gc_io::text text;
        for (auto word : state_)
            text.append(word, ' ');
        text.append(position_);
        return text.str();
    }
    bool load(std::string_view text) {
        gc_io::tokens input(text);
        auto state = state_;
        std::size_t position;
        for (auto &word : state)
            if (!input.read(word))
                return false;
        if (!input.read(position) || position > 312 || !input.next().empty())
            return false;
        state_ = state;
        position_ = position;
        return true;
    }
};
} // namespace VectorSpace
