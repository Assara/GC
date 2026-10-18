#include "DisconnectedGenerator.hpp"
#include <cassert>
#include <set>
#include <cstdio>

// Independent brute force: all array assignments, then balance/minimum valence.
// No connectedness restriction, and diagonal/parallel edges are included.
template<class Graph>
auto enumerate() {
    std::set<typename Graph::Array> expected;
    Graph graph;
    const auto next = [&](auto&& self, std::size_t slot) -> void {
        if (slot != Graph::SIZE) {
            for (Int v = 0; v < Graph::N_VERTICES_; ++v) {
                graph.half_edges[slot] = v;
                self(self, slot+1);
            }
            return;
        }
        if (!graph.is_balanced()) return;
        std::array<unsigned,Graph::N_VERTICES_> incoming{};
        for (std::size_t i = 0; i < Graph::SIZE; i += 2) ++incoming[graph.half_edges[i]];
        if (std::ranges::min(incoming) < 2) return;
        expected.insert(hqpGraphStandardizer<Graph,true>{}.standardize_no_sign(graph).half_edges);
    };
    next(next,0);
    return expected;
}

template<Int V, Int Total>
void check() {
    using Array = std::array<Int,2*Total>;
    std::vector<std::vector<Array>> serial;
    hqp_generation::generate_disconnected<V,Total>([&](const auto& graphs) {
        using Graph = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        std::set<Array> actual;
        for (const auto& graph : graphs) actual.insert(graph.half_edges);
        assert(actual.size() == graphs.size());
        assert(actual == enumerate<Graph>());
        serial.emplace_back(actual.begin(),actual.end());
    },1);
    unsigned layer = 0;
    hqp_generation::generate_disconnected<V,Total>([&](const auto& graphs) {
        std::vector<Array> actual;
        for (const auto& graph : graphs) actual.push_back(graph.half_edges);
        assert(actual == serial[layer++]);
    },8);
    assert(layer == Total+1);
    std::printf("V=%u Total=%u: every layer matches exhaustive enumeration and 1/8 threads\n",V,Total);
}

int main() {
    check<1,3>(); // All-zero graph key and repeated tadpoles.
    check<2,4>();
    check<2,5>(); // More than one seed arity.
    check<2,6>(); // Seeds (2,4) and (3,3), including sign-zero parents.
    check<3,6>();
}
