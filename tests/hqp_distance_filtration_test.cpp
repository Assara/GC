#include "hqpGraphGeneration/DistanceFiltration.hpp"
#include "hqpGraphGeneration/LoopGenerator.hpp"
#include "hqpGraphGeneration/Cohomology.hpp"
#include <cstdio>

using namespace hqp_cohomology;

int main() {
    std::size_t graphs_checked=0,splits_checked=0;
    hqp_generation::generate_loop<1,5,5>([&](const auto& graphs) {
        using Graph=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        for (const auto& graph:graphs) {
            if (has_tadpole(graph)) continue;
            ++graphs_checked;
            const OutputDistance before(graph);
            const auto raw=graph.unsorted_splits();
            for (const auto& term:raw.raw_elements()) {
                ++splits_checked;
                const auto& child=term.getValue();
                const OutputDistance after(child);
                const auto u=child.half_edges[Graph::SIZE],v=child.half_edges[Graph::SIZE+1];
                if (has_tadpole(child) || after.filtration<before.filtration ||
                    (after.filtration==before.filtration)!=(after.height[u]==after.height[v])) std::abort();
                unsigned increment=after.weight[v]*after.height[v]+after.weight[u]*after.height[u]
                    -before.weight[u]*before.height[u];
                bool other_distances_unchanged=true;
                for (unsigned w=0;w<Graph::N_VERTICES_;++w) if (w!=u) {
                    if (after.height[w]<before.height[w]) std::abort();
                    increment+=before.weight[w]*(after.height[w]-before.height[w]);
                    other_distances_unchanged&=after.height[w]==before.height[w];
                }
                if (increment!=after.filtration-before.filtration) std::abort();
                const auto far=after.height[u]>after.height[v]?u:v;
                const bool jump_one=after.height[u]!=after.height[v] && after.weight[far]==1 && other_distances_unchanged;
                if ((increment==1)!=jump_one) std::abort();
                if (increment==0) {
                    for (unsigned w=0;w<Graph::N_VERTICES_;++w)
                        if (before.height[w]!=after.height[w]) std::abort();
                    if ((graph.half_edges[0]==graph.half_edges[1])!=(child.half_edges[0]==child.half_edges[1])) std::abort();
                }
            }
            const auto d=lateral_differential(graph);
            using Twice=typename Graph::SplitGraph::SplitGraph;
            VectorSpace::LinComb<Twice,int> dd;
            for (const auto& term:d.raw_elements()) {
                const auto next=lateral_differential(term.getValue());
                for (const auto& t:next.raw_elements())
                    dd.append_in_basis_order(t.getValue(),term.getCoefficient()*t.getCoefficient());
            }
            dd.standardize_and_sort();
            if (dd.size()) std::abort();
            const auto canonical=Graph::canonized(typename Graph::Basis(graph,1));
            if (!canonical.getCoefficient() && d.size()) std::abort();
        }
    });
    // These are genuine degree -1 cycles in the same-vertex quotient, but
    // their full differentials separate the legs. No three-vertex, seven-edge
    // tadpole-free signed parent exists (only six distinct directed edges).
    using G=hqpGraph<1,8,4,0,1,int>;
    for (const G graph:{G({0,0,0,2,0,3,1,2,1,3,2,0,2,1,3,0,3,1}),
                       G({0,0,0,2,0,3,1,0,1,3,2,0,2,1,3,1,3,2})}) {
        if (!graph.is_balanced() || has_tadpole(graph) || !G::canonized(G::Basis(graph,1)).getCoefficient()) std::abort();
        const auto d=graph.split_vertex_differential();
        if (d.size()==0) std::abort();
        for (const auto& term:d.raw_elements())
            if (term.getValue().half_edges[0]==term.getValue().half_edges[1]) std::abort();
    }
    std::printf("distance filtration: %zu graphs, %zu splits; integer d0^2, filtration jumps, orientation descent and same-vertex examples passed\n",graphs_checked,splits_checked);
}
