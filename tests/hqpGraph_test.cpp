#include "hqpGraph.hpp"

#include <bit>
#include <cassert>
#include <set>
#include <type_traits>

template<class Graph>
void check_splits(const Graph& source, std::size_t expected_count) {
    using Split = typename Graph::SplitGraph;
    using Array = typename Split::Array;
    using Field = typename Graph::Field;
    const Field coefficient{-3};
    const auto splits = source.unsorted_splits(coefficient);
    assert(splits.size() == expected_count);
    std::set<Array> actual, expected;
    for (const auto& term : splits.raw_elements()) {
        const auto& graph = term.getValue();
        assert(graph.is_balanced());
        assert(term.getCoefficient() == coefficient);
        assert(actual.insert(graph.half_edges).second);
        const Int old_vertex = graph.half_edges[Graph::SIZE];
        assert(graph.half_edges[Graph::SIZE + 1] == Graph::N_VERTICES_);
        for (std::size_t i = 0; i < Graph::SIZE; ++i)
            assert(graph.half_edges[i] == source.half_edges[i] ||
                   (source.half_edges[i] == old_vertex &&
                    graph.half_edges[i] == Graph::N_VERTICES_));
        for (Int vertex = 0; vertex < Split::N_VERTICES_; ++vertex)
            assert(std::count(graph.half_edges.begin(), graph.half_edges.end(), vertex) >= 4);
    }

    // Independent exhaustive assignment oracle for these small graphs.
    static_assert(Graph::SIZE < 32);
    for (Int vertex = 0; vertex < Graph::N_VERTICES_; ++vertex) {
        for (unsigned mask = 0; mask < (1u << Graph::SIZE); ++mask) {
            if (std::popcount(mask) < 3) continue;
            Split graph;
            std::copy(source.half_edges.begin(), source.half_edges.end(), graph.half_edges.begin());
            bool valid = true;
            for (std::size_t i = 0; i < Graph::SIZE; ++i) {
                if (!(mask & (1u << i))) continue;
                if (source.half_edges[i] != vertex) { valid = false; break; }
                graph.half_edges[i] = Graph::N_VERTICES_;
            }
            if (!valid) continue;
            graph.half_edges[Graph::SIZE] = vertex;
            graph.half_edges[Graph::SIZE + 1] = Graph::N_VERTICES_;
            if (graph.is_balanced() &&
                std::count(graph.half_edges.begin(), graph.half_edges.end(), vertex) >= 4)
                expected.insert(graph.half_edges);
        }
    }
    assert(actual == expected);
    assert(source.unsorted_splits(Field{}).size() == 0);

    auto normalized = splits;
    normalized.sort_elements();
    assert(normalized.size() == expected_count);
    assert((normalized + normalized).size() == expected_count);
}

template<signedInt c, signedInt d>
void check_edge_sort() {
    using G = hqpGraph<1, 4, 3, c, d, Z4294967291>;
    const typename G::Array sorted{2,0, 0,1, 1,0, 1,2, 2,1};
    std::array<unsigned, 4> order{0,1,2,3};
    do {
        G graph(sorted);
        unsigned inversions = 0;
        for (unsigned i = 0; i < 4; ++i) {
            graph.half_edges[2 + 2*i] = sorted[2 + 2*order[i]];
            graph.half_edges[3 + 2*i] = sorted[3 + 2*order[i]];
            for (unsigned j = 0; j < i; ++j)
                inversions += order[j] > order[i];
        }
        const int expected = ((c + d) % 2 != 0 && inversions % 2 != 0) ? -1 : 1;
        assert(graph.sortEdges() == expected);
        assert(graph.half_edges == sorted);
        assert(graph.sortEdges() == 1);
    } while (std::next_permutation(order.begin(), order.end()));
}

template<class Graph>
void check_differential(const Graph& graph) {
    const auto differential = graph.split_vertex_differential();
    typename Graph::SplitGraph::SplitLinComb twice;
    for (const auto& term : differential.raw_elements())
        twice += term.getValue().split_vertex_differential(term.getCoefficient());
    twice.standardize_and_sort();
    assert(twice.size() == 0);

    // Relabeling vertices and exchanging edges must respect orientation signs.
    for (unsigned v=1; v<Graph::N_VERTICES_; ++v) {
        auto renamed = graph;
        for (auto& x : renamed.half_edges) {
            if (x == 0) x = v;
            else if (x == v) x = 0;
        }
        assert(renamed.split_vertex_differential(Graph::SWAP_VERTICES_SIGN) == differential);
    }
    for (unsigned e=1; e<Graph::N_EDGES_; ++e) {
        auto reordered = graph;
        for (unsigned side=0; side<2; ++side)
            std::swap(reordered.half_edges[Graph::N_HAIR+side],
                      reordered.half_edges[Graph::N_HAIR+2*e+side]);
        assert(reordered.split_vertex_differential(Graph::SWAP_EDGE_SIGN) == differential);
    }
}

template<int D>
void check_signed_differentials() {
    check_differential(hqpGraph<4,0,1,0,D,int>{});
    check_differential(hqpGraph<0,4,1,0,D,int>{});
    check_differential(hqpGraph<3,2,2,0,D,int>({0,0, 0,0, 1,1, 0,1, 1,0}));
    check_differential(hqpGraph<2,3,2,0,D,int>({0,0, 1,1, 0,0, 0,1, 1,0}));
}

int main() {
    check_signed_differentials<0>();
    check_signed_differentials<1>();
    check_edge_sort<0,0>();
    check_edge_sort<0,1>();
    check_edge_sort<1,0>();
    check_edge_sort<1,1>();
    using Directed = hqpGraph<0, 3, 2, 0, 1, fieldType>;
    constexpr bool duplicates_sorted = [] {
        Directed graph({1,0, 1,0, 0,0});
        return graph.sortEdges() == 1 &&
               graph.half_edges == Directed::Array{0,0, 1,0, 1,0};
    }();
    static_assert(duplicates_sorted);
    static_assert(hqpGraph<0,0,1,0,1,fieldType>{}.sortEdges() == 1);
    static_assert(hqpGraph<0,1,1,0,1,fieldType>{}.sortEdges() == 1);
    using OtherField = hqpGraph<3,0,1,1,0,Z4294967291>;
    static_assert(std::is_same_v<OtherField::SplitGraph, hqpGraph<3,1,2,1,0,Z4294967291>>);
    check_splits(OtherField{}, 9);
    using G = hqpGraph<3, 0, 1, 0, 1, fieldType>;
    static_assert(sizeof(G) == sizeof(G::Array));
    static_assert(std::is_trivially_copyable_v<G>);
    check_splits(hqpGraph<2, 0, 1, 0, 1, fieldType>{}, 0);
    check_splits(G{}, 9);
    check_splits(hqpGraph<4, 0, 1, 0, 1, fieldType>{}, 48);
    check_splits(hqpGraph<5, 0, 1, 0, 1, fieldType>{}, 200);
    check_splits(hqpGraph<0, 3, 1, 0, 1, fieldType>{}, 9); // Self-loops can become inter-vertex edges.
    check_splits(hqpGraph<3, 2, 2, 0, 1, fieldType>({0,0, 0,0, 1,1, 0,1, 1,0}), 9);
    check_splits(hqpGraph<0, 6, 2, 0, 1, fieldType>({0,1, 1,0, 0,1, 1,0, 0,1, 1,0}), 18);
}
