#include "TreeGenerator.hpp"
#include <chrono>
#include <iostream>
#include <string_view>

#ifndef HQP_IO
#define HQP_IO 4
#endif

int main(int argc, char** argv) {
    const bool list = argc == 2 && std::string_view(argv[1]) == "--list";
    if (argc > 1 && !list) {
        std::cerr << "usage: " << argv[0] << " [--list]\n";
        return 1;
    }
    auto previous = std::chrono::steady_clock::now();
    std::cout << "trees: incoming_hairs=" << HQP_IO << " outgoing_hairs=" << HQP_IO
              << " labeled_hairs=1\n";
    hqp_generation::generate_trees<HQP_IO>([&](const auto& graphs, std::size_t raw_count) {
        using Graph = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        const auto now = std::chrono::steady_clock::now();
        std::cout << "V=" << +Graph::N_VERTICES_ << " E=" << +Graph::N_EDGES_
                  << " raw_splits=" << raw_count << " unique_trees=" << graphs.size()
                  << " seconds=" << std::chrono::duration<double>(now-previous).count() << std::endl;
        if (list) {
            for (std::size_t i = 0; i < graphs.size(); ++i) {
                const auto& edges = graphs[i].half_edges;
                std::cout << "  tree=" << i << " hairs:";
                for (std::size_t h = 0; h < Graph::N_HAIR; h += 2)
                    std::cout << " (in=" << +edges[h] << ",out=" << +edges[h+1] << ')';
                std::cout << " edges:";
                for (std::size_t e = Graph::N_HAIR; e < Graph::SIZE; e += 2)
                    std::cout << ' ' << +edges[e+1] << "->" << +edges[e];
                std::cout << '\n';
            }
        }
        previous = std::chrono::steady_clock::now();
    });
}
