#include "HairGluing.hpp"
#include <chrono>
#include <iostream>

#ifndef HQP_VERTICES
#define HQP_VERTICES 3
#endif
#ifndef HQP_TOTAL
#define HQP_TOTAL 6
#endif

int main() {
    std::cout << "# labeled hairs; fixed V=" << HQP_VERTICES << " IO+E=" << HQP_TOTAL
              << " half_edges=" << 2*HQP_TOTAL << " field=" << fieldType::characteristic() << '\n';
    std::cout << "V\tIO\tE\tloops\tgraphs\tdim_c0d0\tdim_c0d1\traw\tseconds\n";
    auto previous = std::chrono::steady_clock::now();
    hqp_generation::generate_fixed_size<HQP_VERTICES,HQP_TOTAL>([&](const auto& graphs, std::size_t raw_count) {
        using Graph = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        using Even = hqpGraph<Graph::N_IO_,Graph::N_EDGES_,Graph::N_VERTICES_,0,0,fieldType>;
        using Odd = hqpGraph<Graph::N_IO_,Graph::N_EDGES_,Graph::N_VERTICES_,0,1,fieldType>;
        std::size_t even = 0, odd = 0;
        for (const auto& graph : graphs) {
            even += Even::canonized(typename Even::Basis(Even(graph.half_edges),fieldType{1})).getCoefficient() != fieldType{};
            odd += Odd::canonized(typename Odd::Basis(Odd(graph.half_edges),fieldType{1})).getCoefficient() != fieldType{};
        }
        const auto now = std::chrono::steady_clock::now();
        std::cout << +Graph::N_VERTICES_ << '\t' << +Graph::N_IO_ << '\t' << +Graph::N_EDGES_ << '\t'
                  << Graph::N_EDGES_-Graph::N_VERTICES_+1 << '\t' << graphs.size() << '\t'
                  << even << '\t' << odd << '\t' << raw_count << '\t'
                  << std::chrono::duration<double>(now-previous).count() << std::endl;
        previous = std::chrono::steady_clock::now();
    });
}
