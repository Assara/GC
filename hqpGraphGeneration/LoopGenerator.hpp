#pragma once

#include "hqpGraph.hpp"
#include "LinearProbeSet.hpp"

namespace hqp_generation {

template<class Graph>
struct UnsignedGraphKey {
    Graph graph;
    bool operator==(const UnsignedGraphKey&) const noexcept = default;
    // Only used for children with >=2 vertices: an all-zero array cannot
    // represent a connected graph on all those vertices.
    bool empty() const noexcept { return graph.half_edges == typename Graph::Array{}; }
    std::size_t hash() const noexcept {
        std::size_t h=14695981039346656037ull;
        for (auto x : graph.half_edges) h=(h^x)*1099511628211ull;
        return h;
    }
};

// Contract a spanning tree to obtain the seed. Reversing those contractions
// proves completeness, including tadpoles and parallel edges.
template<Int StopVertices, class Graph, class Visit, class Progress>
void loop_layers(std::vector<Graph> graphs, Visit& visit, Progress& progress) {
    visit(graphs);
    if constexpr (Graph::N_VERTICES_ < StopVertices) {
        using Child = typename Graph::SplitGraph;
        hqpGraphStandardizer<Child> standardizer;
        linear_probe_set<UnsignedGraphKey<Child>> unique;
        std::size_t processed=0;
        for (const auto& graph : graphs) {
            const auto splits = graph.unsorted_splits();
            for (const auto& term : splits.raw_elements())
                unique.insert({standardizer.standardize_no_sign(term.getValue())});
            ++processed;
            if (processed%1024==0 || processed==graphs.size())
                progress(Graph::N_VERTICES_,processed,graphs.size(),unique.size());
        }
        std::vector<Graph>().swap(graphs);
        std::vector<Child> children;
        children.reserve(unique.size());
        for (std::size_t i=0;i<unique.capacity();++i)
            if (!unique.data()[i].empty()) children.push_back(unique.data()[i].graph);
        unique={};
        std::sort(children.begin(),children.end());
        loop_layers<StopVertices>(std::move(children),visit,progress);
    }
}

struct NoProgress {
    void operator()(Int,std::size_t,std::size_t,std::size_t) const {}
};

template<Int IO, Int Loop, Int StopVertices, class Visit, class Progress = NoProgress>
void generate_loop(Visit&& visit, Progress progress = {}) {
    using Seed = hqpGraph<IO,Loop,1,0,1,int>;
    loop_layers<StopVertices>(std::vector<Seed>{Seed{}},visit,progress);
}

}
