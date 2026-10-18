#include "ConnectedGenerator.hpp"
#include "DisconnectedGenerator.hpp"
#include <cassert>
#include <cstdio>

template<class Graph>
bool connected(const Graph& graph) {
    std::array<bool,Graph::N_VERTICES_> reached{};
    reached[0]=true;
    for (unsigned pass=0;pass<Graph::N_VERTICES_;++pass)
        for (std::size_t i=Graph::N_HAIR;i<Graph::SIZE;i+=2) {
            const auto a=graph.half_edges[i],b=graph.half_edges[i+1];
            if(reached[a] || reached[b]) reached[a]=reached[b]=true;
        }
    return std::ranges::all_of(reached,[](bool x){return x;});
}

template<Int V,Int Total>
void check() {
    using Array=std::array<Int,2*Total>;
    std::array<std::vector<Array>,Total+1> expected;
    // The disconnected generator was separately checked against exhaustive
    // array enumeration. Filter its complete layers by graph connectivity.
    hqp_generation::generate_disconnected<V,Total>([&](const auto& graphs) {
        using G=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        for(const auto& graph:graphs)
            if(connected(graph)) expected[G::N_IO_].push_back(graph.half_edges);
    });
    for(int threads:{1,8}) {
        unsigned layers=0;
        hqp_generation::generate_connected<V,Total>([&](const auto& graphs) {
            using G=typename std::remove_cvref_t<decltype(graphs)>::value_type;
            std::vector<Array> actual;
            for(const auto& graph:graphs) {
                assert(connected(graph));
                assert(graph.is_balanced());
                actual.push_back(graph.half_edges);
            }
            assert(actual==expected[G::N_IO_]);
            ++layers;
        },threads);
        assert(layers==Total-V+2);
    }
    std::printf("V=%u Total=%u connected layers verified on 1 and 8 threads\n",V,Total);
}
void check_batch_boundary() {
    using Graph=hqpGraph<1,3,2,0,1,int>;
    const Graph graph({0,0, 0,1, 1,0, 1,1});
    std::vector<Graph::Array> expected;
    auto reference=[&](const auto& graphs) {
        using G=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        if constexpr(G::N_IO_==0)
            for(const auto& g:graphs) expected.push_back(g.half_edges);
    };
    hqp_generation::invariant_gluing_layers(std::vector<Graph>{graph},reference,1);
    auto check=[&](const auto& graphs) {
        using G=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        if constexpr(G::N_IO_==0) {
            std::vector<Graph::Array> actual;
            for(const auto& g:graphs) actual.push_back(g.half_edges);
            assert(actual==expected);
        }
    };
    hqp_generation::invariant_gluing_layers(std::vector<Graph>(65537,graph),check,8);
    std::puts("Cross-batch deduplication verified");
}
int main() { check_batch_boundary(); check<1,3>(); check<2,4>(); check<2,5>(); check<3,6>(); check<3,7>(); }
