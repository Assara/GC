#pragma once

#include "hqpGraph.hpp"
#include "LinearProbeSet.hpp"
#include <omp.h>
#include <vector>

namespace hqp_generation {
// An explicit occupied bit also permits the all-zero one-vertex graph.
template<class Graph>
struct HairOrbitKey {
    Graph graph{};
    bool occupied = false;
    bool operator==(const HairOrbitKey&) const noexcept = default;
    bool empty() const noexcept { return !occupied; }
    std::size_t hash() const noexcept {
        std::size_t h = 14695981039346656037ull;
        for (auto x : graph.half_edges) h = (h ^ x) * 1099511628211ull;
        return h;
    }
};

template<class Graph, class Visit>
void invariant_gluing_layers(std::vector<Graph> graphs, Visit& visit, int threads) {
    visit(graphs);
    if constexpr (Graph::N_IO_ > 0) {
        using Child = hqpGraph<Graph::N_IO_-1, Graph::N_EDGES_+1,
                              Graph::N_VERTICES_, Graph::C_, Graph::D_, typename Graph::Field>;
        constexpr std::size_t V = Graph::N_VERTICES_;
        using Set = linear_probe_set<HairOrbitKey<Child>>;
        Set merged;
        // Bound duplicate storage: merge worker sets after each parent batch.
        constexpr std::size_t batch_size = 65536;
        for (std::size_t begin=0; begin<graphs.size(); begin+=batch_size) {
            const auto end=std::min(graphs.size(),begin+batch_size);
            std::vector<Set> local(threads);
            // Flatten parent and endpoint pairs so even a single seed uses the team.
            #pragma omp parallel num_threads(threads)
            {
                auto& set = local[omp_get_thread_num()];
                hqpGraphStandardizer<Child, true> standardizer;
                #pragma omp for schedule(dynamic, 1)
                for (std::size_t task = begin*V*V; task < end*V*V; ++task) {
                    const auto& parent = graphs[task/(V*V)];
                    const auto target = (task/V)%V, source = task%V;
                    std::size_t input = Graph::N_HAIR, output = Graph::N_HAIR;
                    for (std::size_t i = 0; i < Graph::N_HAIR; i += 2) {
                        if (parent.half_edges[i] == target) input = i;
                        if (parent.half_edges[i+1] == source) output = i+1;
                    }
                    if (input == Graph::N_HAIR || output == Graph::N_HAIR) continue;
                    Child child;
                    std::size_t in = 0, out = 1;
                    for (std::size_t i = 0; i < Graph::N_HAIR; i += 2) {
                        if (i != input) { child.half_edges[in] = parent.half_edges[i]; in += 2; }
                        if (i+1 != output) { child.half_edges[out] = parent.half_edges[i+1]; out += 2; }
                    }
                    child.half_edges[Child::N_HAIR] = target;
                    child.half_edges[Child::N_HAIR+1] = source;
                    std::copy(parent.half_edges.begin()+Graph::N_HAIR,
                              parent.half_edges.end(), child.half_edges.begin()+Graph::N_HAIR);
                    set.insert({standardizer.standardize_no_sign(child), true});
                }
            }
            // No synchronization on insertion: each worker owns its set.
            for (std::size_t i = 0; i < local.size(); ++i) {
                for (std::size_t j = 0; j < local[i].capacity(); ++j)
                    if (!local[i].data()[j].empty()) merged.insert(local[i].data()[j]);
                local[i] = Set{};
            }
        }
        std::vector<Graph>().swap(graphs);
        std::vector<Child> children;
        children.reserve(merged.size());
        for (std::size_t i = 0; i < merged.capacity(); ++i)
            if (!merged.data()[i].empty()) children.push_back(merged.data()[i].graph);
        merged = Set{};
        std::sort(children.begin(), children.end());
        invariant_gluing_layers(std::move(children), visit, threads);
    }
}

}
