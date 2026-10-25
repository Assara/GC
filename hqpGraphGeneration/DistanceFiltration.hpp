#pragma once

#include "hqpGraph.hpp"

namespace hqp_cohomology {

template<class Graph>
bool has_tadpole(const Graph& graph) {
    for (std::size_t i=Graph::N_HAIR;i<Graph::SIZE;i+=2)
        if (graph.half_edges[i]==graph.half_edges[i+1]) return true;
    return false;
}

// Output 1 is distinguished. Distances ignore the actual edge directions.
// The additive vertex weight is (valence-2)/2, including external legs.
template<class Graph>
struct OutputDistance {
    std::array<unsigned,Graph::N_VERTICES_> height{},weight{};
    unsigned filtration=0;

    explicit OutputDistance(const Graph& graph) {
        height.fill(Graph::N_VERTICES_);
        std::array<Int,Graph::N_VERTICES_> queue{};
        queue[0]=graph.half_edges[1];
        height[queue[0]]=0;
        std::size_t count=1;
        if constexpr (Graph::N_VERTICES_>1) for (std::size_t head=0;head<count;++head) {
            const auto v=queue[head];
            for (std::size_t e=Graph::N_HAIR;e<Graph::SIZE;e+=2) {
                const auto a=graph.half_edges[e],b=graph.half_edges[e+1];
                if (a!=v && b!=v) continue;
                const auto u=a==v ? b : a;
                if (height[u]!=Graph::N_VERTICES_) continue;
                height[u]=height[v]+1;
                queue[count++]=u;
            }
        }
        if (count!=Graph::N_VERTICES_) std::abort();
        for (std::size_t i=0;i<Graph::SIZE;i+=2) ++weight[graph.half_edges[i]];
        for (std::size_t v=0;v<weight.size();++v) {
            --weight[v];
            filtration+=weight[v]*height[v];
        }
    }
};

template<class Graph>
auto lateral_differential(const Graph& graph) {
    typename Graph::SplitLinComb result;
    const auto level=OutputDistance(graph).filtration;
    const auto splits=graph.unsorted_splits();
    for (const auto& term:splits.raw_elements()) {
        const auto next=OutputDistance(term.getValue()).filtration;
        if (next<level) std::abort();
        if (next==level)
            result.append_in_basis_order(term.getValue(),term.getCoefficient());
    }
    result.standardize_and_sort();
    return result;
}

}
