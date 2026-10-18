#pragma once

#include "hqpGraph.hpp"
#include <vector>

namespace hqp_generation {

// Each callback receives a complete, sorted vertex layer and its raw split count.
// Hairs remain labeled. All graphs are retained irrespective of orientation signs.
template<Int StopVertices, class Graph, class Visit>
void tree_layers(std::vector<Graph> graphs, std::size_t raw_count, Visit& visit) {
    visit(graphs, raw_count);
    if constexpr (Graph::N_VERTICES_ < Graph::N_IO_ - 1 && Graph::N_VERTICES_ < StopVertices) {
        using Child = typename Graph::SplitGraph;
        hqpGraphStandardizer<Child> standardizer;
        std::vector<Child> children;
        for (const auto& graph : graphs) {
            const auto splits = graph.unsorted_splits();
            for (const auto& term : splits.raw_elements())
                children.push_back(standardizer.standardize_no_sign(term.getValue()));
        }
        const auto generated = children.size();
        std::sort(children.begin(), children.end());
        children.erase(std::unique(children.begin(), children.end()), children.end());
        tree_layers<StopVertices>(std::move(children), generated, visit);
    }
}

// For trees E=V-1, so balance and minimum valence four imply V <= IO-1.
template<Int IO, signedInt c = 0, signedInt d = 1, class Field = fieldType,
         Int StopVertices = (IO >= 2 ? IO-1 : 0), class Visit>
void generate_trees(Visit&& visit) {
    if constexpr (IO >= 2) {
        using Seed = hqpGraph<IO,0,1,c,d,Field>;
        tree_layers<StopVertices>(std::vector<Seed>{Seed{}}, 0, visit);
    }
}

}
