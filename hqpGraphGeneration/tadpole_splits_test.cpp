#include "hqpGraph.hpp"
#include <cassert>
#include <iostream>
#include <set>

// Independent canonical key for two vertices: try both vertex labelings.
template<class Graph>
auto key(Graph graph) {
    graph.sortEdges();
    Graph flipped = graph;
    for (auto& vertex : flipped.half_edges) vertex = 1 - vertex;
    flipped.sortEdges();
    return std::min(graph.half_edges, flipped.half_edges);
}

template<Int IO, Int L>
void check() {
    using Seed = hqpGraph<IO,L,1,0,1,Z32783>;
    using Graph = Seed::SplitGraph;
    hqpGraphStandardizer<Graph> standardizer;
    std::set<typename Graph::Array> actual, expected, canonical;
    const auto splits = Seed{}.unsorted_splits();
    for (const auto& term : splits.raw_elements()) {
        const auto& graph = term.getValue();
        assert(graph.is_balanced());
        for (Int vertex = 0; vertex < 2; ++vertex)
            assert(std::count(graph.half_edges.begin(), graph.half_edges.end(), vertex) >= 4);
        actual.insert(key(graph));
        const auto normal = standardizer.standardize_no_sign(graph);
        assert(key(normal) == key(graph));
        assert(standardizer.standardize_no_sign(normal) == normal);
        canonical.insert(normal.half_edges);
    }
    assert(canonical.size() == actual.size());

    // Enumerate all two-vertex directed multigraphs directly by multiplicities,
    // independently of the splitting method. Retain connected balanced graphs.
    constexpr unsigned E = L + 1;
    for (unsigned hairs = 0; hairs < (1u << Graph::N_HAIR); ++hairs)
        for (unsigned a = 0; a <= E; ++a)
            for (unsigned b = 0; b <= E-a; ++b)
                for (unsigned c = 0; c <= E-a-b; ++c) {
                    if (b+c == 0) continue;
                    Graph graph;
                    for (std::size_t i = 0; i < Graph::N_HAIR; ++i) graph.half_edges[i] = (hairs >> i) & 1;
                    for (unsigned edge = 0; edge < E; ++edge) {
                        const unsigned type = edge < a ? 0 : edge < a+b ? 1 : edge < a+b+c ? 2 : 3;
                        graph.half_edges[Graph::N_HAIR + 2*edge] = type / 2;
                        graph.half_edges[Graph::N_HAIR + 2*edge + 1] = type % 2;
                    }
                    if (!graph.is_balanced()) continue;
                    const auto degree0 = std::count(graph.half_edges.begin(), graph.half_edges.end(), 0);
                    if (degree0 < 4 || Graph::SIZE - degree0 < 4) continue;
                    expected.insert(key(graph));
                }
    assert(actual == expected);
    std::cout << "IO=" << +IO << " L=" << +L << " raw=" << splits.size()
              << " unique=" << actual.size() << " verified\n";
}

int main() {
    check<2,0>();
    check<1,1>();
    check<2,1>();
    check<0,3>();
    check<1,2>();
    check<2,2>();
    check<3,2>();
    check<2,3>();
}
