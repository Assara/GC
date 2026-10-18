#include "hqpGraph.hpp"
#include <chrono>
#include <iostream>
#include <vector>

#ifndef HQP_IO
#define HQP_IO 2
#endif
#ifndef HQP_TADPOLES
#define HQP_TADPOLES 2
#endif

int main() {
    using Seed = hqpGraph<HQP_IO,HQP_TADPOLES,1,0,1,Z32783>;
    using Graph = Seed::SplitGraph;
    const Seed seed{}; // All hairs and tadpole ends meet vertex zero.
    const auto start = std::chrono::steady_clock::now();
    const auto splits = seed.unsorted_splits();
    const auto split_end = std::chrono::steady_clock::now();
    hqpGraphStandardizer<Graph> standardizer;
    std::vector<Graph> graphs;
    graphs.reserve(splits.size());
    for (const auto& term : splits.raw_elements())
        graphs.push_back(standardizer.standardize_no_sign(term.getValue()));
    std::sort(graphs.begin(), graphs.end());
    graphs.erase(std::unique(graphs.begin(), graphs.end()), graphs.end());
    const auto end = std::chrono::steady_clock::now();

    std::cout << "incoming_hairs=" << HQP_IO << " outgoing_hairs=" << HQP_IO
              << " tadpoles=" << HQP_TADPOLES << "\nraw_splits=" << splits.size()
              << " unique_graphs=" << graphs.size()
              << "\nsplit_seconds=" << std::chrono::duration<double>(split_end-start).count()
              << " standardize_deduplicate_seconds=" << std::chrono::duration<double>(end-split_end).count()
              << '\n';
    for (std::size_t i = 0; i < graphs.size(); ++i) {
        std::cout << i << " hairs:";
        for (std::size_t h = 0; h < Graph::N_HAIR; h += 2)
            std::cout << " (in=" << +graphs[i].half_edges[h] << ",out=" << +graphs[i].half_edges[h+1] << ')';
        std::cout << " edges:";
        for (std::size_t e = Graph::N_HAIR; e < Graph::SIZE; e += 2)
            std::cout << ' ' << +graphs[i].half_edges[e+1] << "->" << +graphs[i].half_edges[e];
        std::cout << '\n';
    }
}
