#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <numeric>
#include <vector>
#include "types.hpp"

// standardize4-style refinement/individualization for directed graphs.
// Optionally quotient by independent, unsigned input/output hair relabelings.
template<class Graph, bool PermuteHairs = false>
class hqpGraphStandardizer {
    static constexpr std::size_t V = Graph::N_VERTICES_;
    using Color = std::uint64_t;
    using Signature = std::array<Color, 2>; // Incoming, outgoing; compared lexicographically.
    using Basis = typename Graph::Basis;
    using Field = typename Graph::Field;

    static Color hash(Color x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    static constexpr std::size_t direction(std::size_t i) {
        if constexpr (requires { Graph::half_edge_direction(i); }) return Graph::half_edge_direction(i);
        else return i % 2;
    }

    struct Attempt {
        std::array<Signature, V> colors{};
        std::array<Int, V> order{};
        std::array<std::size_t, V + 1> ends{};
        std::size_t cells = V == 0 ? 0 : 1;

        Attempt() {
            std::iota(order.begin(), order.end(), Int{0});
            ends[cells] = V;
        }

        void partition() {
            std::array<std::size_t, V + 1> next{};
            std::size_t count = 0;
            for (std::size_t cell = 0; cell < cells; ++cell) {
                const auto begin = ends[cell], end = ends[cell + 1];
                std::sort(order.begin() + begin, order.begin() + end,
                          [&](Int a, Int b) { return colors[a] > colors[b]; });
                for (auto i = begin + 1; i < end; ++i)
                    if (colors[order[i]] != colors[order[i - 1]]) next[++count] = i;
                next[++count] = end;
            }
            cells = count;
            ends = next;
        }

        void refine(const Graph& graph) {
            std::array<Signature, V> next{};
            std::array<Color, V> neighbor{};
            for (std::size_t v = 0; v < V; ++v) {
                next[v] = {hash(colors[v][0]), hash(colors[v][1])};
                // Both halves propagate to neighbors, but incoming and outgoing
                // contributions remain separate in the receiving signature.
                neighbor[v] = next[v][0] ^ std::rotl(next[v][1], 1);
            }
            for (std::size_t i = Graph::N_HAIR; i < Graph::SIZE; i += 2) {
                const auto target = graph.half_edges[i], source = graph.half_edges[i + 1];
                next[target][0] += neighbor[source];
                next[source][1] += neighbor[target];
            }
            colors = next;
            partition();
        }

        int compare(const Attempt& other) const {
            if (cells != other.cells) return cells > other.cells ? 1 : -1;
            for (std::size_t i = 1; i <= cells; ++i)
                if (ends[i] != other.ends[i]) return ends[i] > other.ends[i] ? 1 : -1;
            for (std::size_t i = 0; i < cells; ++i) {
                const auto a = colors[order[ends[i]]], b = other.colors[other.order[other.ends[i]]];
                if (a != b) return a > b ? 1 : -1;
            }
            return 0;
        }

        void branch(std::vector<Attempt>& output) const {
            std::size_t cell = 0;
            while (ends[cell + 1] - ends[cell] == 1) ++cell;
            const auto begin = ends[cell], end = ends[cell + 1];
            for (auto chosen = begin; chosen < end; ++chosen) {
                auto& child = output.emplace_back(*this);
                std::swap(child.order[begin], child.order[chosen]);
                ++child.colors[child.order[begin]][0];
                // Explicitly isolate the chosen vertex: progress does not depend on hashes.
                for (auto i = cells; i > cell; --i) child.ends[i + 1] = child.ends[i];
                child.ends[cell + 1] = begin + 1;
                ++child.cells;
            }
        }
    };

    template<bool WithSigns>
    static Basis finish(const Basis& input, const Attempt& attempt) {
        std::array<Int, V> permutation{};
        for (std::size_t i = 0; i < V; ++i) permutation[attempt.order[i]] = static_cast<Int>(i);
        Graph graph;
        for (std::size_t i = 0; i < Graph::SIZE; ++i)
            graph.half_edges[i] = permutation[input.getValue().half_edges[i]];
        if constexpr (PermuteHairs) {
            // The two label sets are independent; no factorial hair search.
            if constexpr (requires { graph.sort_hairs(); }) graph.sort_hairs();
            else for (std::size_t direction = 0; direction < 2; ++direction) {
                std::array<Int, Graph::N_IO_> hairs{};
                for (std::size_t i = 0; i < hairs.size(); ++i)
                    hairs[i] = graph.half_edges[2 * i + direction];
                std::sort(hairs.begin(), hairs.end());
                for (std::size_t i = 0; i < hairs.size(); ++i)
                    graph.half_edges[2 * i + direction] = hairs[i];
            }
        }
        int sign = graph.sortEdges();
        if constexpr (WithSigns && Graph::SWAP_VERTICES_SIGN == -1)
            for (std::size_t i = 0; i < V; ++i)
                for (std::size_t j = 0; j < i; ++j)
                    if (permutation[j] > permutation[i]) sign = -sign;
        return Basis(graph, !WithSigns || sign == 1 ? input.getCoefficient() : -input.getCoefficient());
    }

public:
    Graph standardize_no_sign(const Graph& graph) const {
        return standardize4<false>(Basis(graph, Field{1})).getValue();
    }

    template<bool WithSigns = true>
    Basis standardize4(const Basis& input) const {
        if constexpr (V == 0) return input;
        if (input.getCoefficient() == Field{}) return input;
        const auto& graph = input.getValue();
        if constexpr (WithSigns && Graph::SWAP_EDGE_SIGN == -1) {
            Graph sorted = graph;
            sorted.sortEdges();
            for (std::size_t i = Graph::N_HAIR + 2; i < Graph::SIZE; i += 2)
                if (sorted.half_edges[i] == sorted.half_edges[i - 2] &&
                    sorted.half_edges[i + 1] == sorted.half_edges[i - 1])
                    return Basis(sorted, Field{});
        }

        std::vector<Attempt> attempts(1), next;
        auto& initial = attempts.front();
        for (std::size_t i = 0; i < Graph::SIZE; ++i)
            ++initial.colors[graph.half_edges[i]][direction(i)];
        for (std::size_t i = 0; i < Graph::N_HAIR; ++i)
            initial.colors[graph.half_edges[i]][direction(i)] +=
                PermuteHairs ? hash(1) : hash(i + 1);
        for (auto& color : initial.colors)
            for (auto& direction : color) direction = hash(direction);
        initial.partition();

        while (true) {
            // Compare refinement certificates at the same depth, as in standardize4.
            constexpr auto rounds = V > 2 ? V / 3 : 1;
            for (std::size_t round = 0; round < rounds; ++round) {
                for (auto& attempt : attempts) attempt.refine(graph);
                std::size_t best = 0;
                for (std::size_t i = 1; i < attempts.size(); ++i)
                    if (attempts[i].compare(attempts[best]) > 0) best = i;
                const Attempt certificate = attempts[best];
                std::size_t write = 0;
                for (std::size_t i = 0; i < attempts.size(); ++i)
                    if (attempts[i].compare(certificate) == 0) attempts[write++] = attempts[i];
                attempts.resize(write);
            }
            if (attempts.front().cells == V) break;
            next.clear();
            for (const auto& attempt : attempts) attempt.branch(next);
            attempts.swap(next);
        }

        Basis best = finish<WithSigns>(input, attempts.front());
        bool zero = false;
        for (std::size_t i = 1; i < attempts.size(); ++i) {
            auto candidate = finish<WithSigns>(input, attempts[i]);
            const auto comparison = candidate.compare(best);
            if (comparison > 0) {
                best = candidate;
                zero = false;
            } else if (comparison == 0 && candidate.getCoefficient() != best.getCoefficient()) {
                zero = true;
            }
        }
        if (zero) best.set_coefficient(Field{});
        return best;
    }
};
