#pragma once

#include "hqpGraph.hpp"
#include <random>

namespace hqp_samples {
// A directed cycle makes the graph connected; matching the remaining stubs
// keeps it balanced. At least two inputs and outputs per vertex (E >= 2V).
template<class Graph>
Graph balanced(std::mt19937_64& rng, bool symmetric = false) {
    constexpr std::size_t V = Graph::N_VERTICES_, E = Graph::N_EDGES_;
    Graph graph;
    for (std::size_t i = 0; i < Graph::N_HAIR; i += 2)
        graph.half_edges[i] = graph.half_edges[i + 1] = static_cast<Int>(rng() % V);
    std::array<Int, E - V> stubs{}, shuffled{};
    for (std::size_t i = 0; i < E - V; ++i)
        stubs[i] = static_cast<Int>(i < V ? i : rng() % V);
    shuffled = stubs;
    std::shuffle(shuffled.begin(), shuffled.end(), rng);
    for (std::size_t i = 0; i < E; ++i) {
        const auto base = Graph::N_HAIR + 2 * i;
        if (symmetric || i < V) {
            graph.half_edges[base] = static_cast<Int>((i % V + 1 + i / V) % V);
            graph.half_edges[base + 1] = static_cast<Int>(i % V);
        } else {
            graph.half_edges[base] = stubs[i - V];
            graph.half_edges[base + 1] = shuffled[i - V];
        }
    }
    return graph;
}

// Return a random presentation, including the sign of the relabeling.
template<class Graph>
typename Graph::Basis relabel(const Graph& source, std::mt19937_64& rng) {
    std::array<Int, Graph::N_VERTICES_> vertices{};
    std::array<std::size_t, Graph::N_EDGES_> edges{};
    std::iota(vertices.begin(), vertices.end(), Int{0});
    std::iota(edges.begin(), edges.end(), std::size_t{0});
    std::shuffle(vertices.begin(), vertices.end(), rng);
    std::shuffle(edges.begin(), edges.end(), rng);
    int sign = 1;
    if constexpr (Graph::SWAP_VERTICES_SIGN == -1)
        for (std::size_t i = 0; i < vertices.size(); ++i)
            for (std::size_t j = 0; j < i; ++j)
                if (vertices[j] > vertices[i]) sign = -sign;
    if constexpr (Graph::SWAP_EDGE_SIGN == -1)
        for (std::size_t i = 0; i < edges.size(); ++i)
            for (std::size_t j = 0; j < i; ++j)
                if (edges[j] > edges[i]) sign = -sign;
    Graph graph;
    for (std::size_t i = 0; i < Graph::N_HAIR; ++i) graph.half_edges[i] = vertices[source.half_edges[i]];
    for (std::size_t i = 0; i < edges.size(); ++i)
        for (std::size_t end = 0; end < 2; ++end)
            graph.half_edges[Graph::N_HAIR + 2*i + end] =
                vertices[source.half_edges[Graph::N_HAIR + 2*edges[i] + end]];
    return typename Graph::Basis(graph, typename Graph::Field{sign});
}
}
