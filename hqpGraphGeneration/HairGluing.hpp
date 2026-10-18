#pragma once

#include "TreeGenerator.hpp"

namespace hqp_generation {

// The last hair pair becomes the first internal edge. No bytes move.
template<class Graph>
auto glue_hairs(const Graph& graph) {
    using Child = hqpGraph<Graph::N_IO_-1, Graph::N_EDGES_+1, Graph::N_VERTICES_,
                          Graph::C_, Graph::D_, typename Graph::Field>;
    return Child(graph.half_edges);
}

template<class Graph, class Visit>
void gluing_layers(std::vector<Graph> graphs, std::size_t raw_count, Visit& visit) {
    visit(graphs, raw_count);
    if constexpr (Graph::N_IO_ > 0) {
        using Child = decltype(glue_hairs(Graph{}));
        hqpGraphStandardizer<Child> standardizer;
        std::vector<Child> children;
        children.reserve(graphs.size());
        for (const auto& graph : graphs)
            children.push_back(standardizer.standardize_no_sign(glue_hairs(graph)));
        const auto generated = children.size();
        std::sort(children.begin(), children.end());
        children.erase(std::unique(children.begin(), children.end()), children.end());
        gluing_layers(std::move(children), generated, visit);
    }
}

// Fixed vertices and total IO+E. Trees first, then successive hair gluings.
template<Int V, Int Total, class Visit>
void generate_fixed_size(Visit&& visit) {
    if constexpr (V > 0 && Total >= 2*V) {
        constexpr Int IO = Total - V + 1;
        generate_trees<IO,0,1,fieldType,V>([&](const auto& trees, std::size_t raw_count) {
            using Graph = typename std::remove_cvref_t<decltype(trees)>::value_type;
            if constexpr (Graph::N_VERTICES_ == V)
                gluing_layers(std::vector<Graph>(trees), raw_count, visit);
        });
    }
}

}
