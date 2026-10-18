#include "HairGluing.hpp"
#include "LoopGenerator.hpp"
#include <cassert>
#include <bit>
#include <iostream>
#include <set>

template<class Graph>
auto key(const Graph& graph) {
    std::array<unsigned, Graph::N_VERTICES_> permutation{};
    std::iota(permutation.begin(), permutation.end(), 0u);
    auto best = graph.half_edges;
    bool first = true;
    do {
        Graph image;
        for (std::size_t i = 0; i < Graph::SIZE; ++i) image.half_edges[i] = permutation[graph.half_edges[i]];
        image.sortEdges();
        if (first || image.half_edges < best) best = image.half_edges;
        first = false;
    } while (std::next_permutation(permutation.begin(), permutation.end()));
    return best;
}

// Independent enumeration: all hair attachments and directed adjacency matrices
// with exactly two incoming/outgoing half-edges per vertex, including tadpoles.
template<class Graph>
auto enumerate_directly() {
    constexpr unsigned V = Graph::N_VERTICES_;
    std::set<typename Graph::Array> result;
    unsigned attachments = 1;
    for (std::size_t i = 0; i < Graph::N_HAIR; ++i) attachments *= V;
    for (unsigned assignment = 0; assignment < attachments; ++assignment) {
        Graph graph;
        std::array<int,V> incoming{}, outgoing{};
        incoming.fill(2); outgoing.fill(2);
        auto rest = assignment;
        bool valid = true;
        for (std::size_t i = 0; i < Graph::N_HAIR; ++i) {
            const auto vertex = rest % V;
            rest /= V;
            graph.half_edges[i] = vertex;
            valid &= --(i % 2 == 0 ? incoming[vertex] : outgoing[vertex]) >= 0;
        }
        if (!valid) continue;
        const auto edges = [&](auto&& self, unsigned cell, std::size_t slot) -> void {
            if (cell == V*V) {
                if (slot != Graph::SIZE) return;
                std::array<bool,V> reached{};
                reached[0] = true;
                for (unsigned pass = 0; pass < V; ++pass)
                    for (std::size_t e = Graph::N_HAIR; e < Graph::SIZE; e += 2) {
                        const auto a = graph.half_edges[e], b = graph.half_edges[e+1];
                        if (reached[a] || reached[b]) reached[a] = reached[b] = true;
                    }
                if (std::all_of(reached.begin(), reached.end(), [](bool x) { return x; })) result.insert(key(graph));
                return;
            }
            const auto target = cell / V, source = cell % V;
            const int limit = std::min(incoming[target], outgoing[source]);
            for (int count = 0; count <= limit; ++count) {
                if (slot + 2*count > Graph::SIZE) break;
                incoming[target] -= count; outgoing[source] -= count;
                for (int i = 0; i < count; ++i) {
                    graph.half_edges[slot + 2*i] = target;
                    graph.half_edges[slot + 2*i + 1] = source;
                }
                self(self, cell+1, slot+2*count);
                incoming[target] += count; outgoing[source] += count;
            }
        };
        edges(edges,0,Graph::N_HAIR);
    }
    return result;
}

template<Int V>
void check() {
    hqp_generation::generate_fixed_size<V,2*V>([](const auto& graphs, std::size_t) {
        using Graph = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        std::set<typename Graph::Array> actual;
        for (const auto& graph : graphs) {
            assert(graph.is_balanced());
            actual.insert(key(graph));
            if constexpr (Graph::N_IO_ > 0) {
                const auto glued = hqp_generation::glue_hairs(graph);
                assert(glued.half_edges == graph.half_edges && glued.is_balanced());
            }
        }
        assert(actual.size() == graphs.size());
        assert(actual == enumerate_directly<Graph>());
        std::cout << "V=" << +V << " IO=" << +Graph::N_IO_ << " E=" << +Graph::N_EDGES_
                  << " graphs=" << graphs.size() << " verified\n";
    });
}

void check_hairless_L8_V4() {
    using Graph = hqpGraph<0,11,4,0,1,int>;
    std::set<Graph::Array> expected, actual;
    // Odd edges kill repeated directed edges. Exhaust all 16 adjacency bits,
    // including all four diagonal entries (tadpoles).
    for (unsigned mask=0; mask<(1u<<16); ++mask) {
        if (std::popcount(mask) != 11) continue;
        Graph graph;
        std::array<unsigned,4> incoming{};
        unsigned slot=0;
        for (unsigned edge=0; edge<16; ++edge) if (mask & (1u<<edge)) {
            graph.half_edges[slot++]=edge/4;
            graph.half_edges[slot++]=edge%4;
            ++incoming[edge/4];
        }
        if (!graph.is_balanced() || std::ranges::min(incoming)<2) continue;
        // Eleven distinct edges on four vertices cannot be disconnected:
        // even the largest disconnected partition permits only 3^2+1=10.
        const auto canonical=Graph::canonized(Graph::Basis(graph,1));
        if (canonical.getCoefficient()) expected.insert(canonical.getValue().half_edges);
    }
    hqp_generation::generate_loop<0,8,4>([&](const auto& graphs) {
        using Raw = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        if constexpr (Raw::N_VERTICES_ == 4) {
            for (const auto& graph : graphs) {
                const auto canonical=Graph::canonized(Graph::Basis(Graph(graph.half_edges),1));
                if (canonical.getCoefficient()) actual.insert(canonical.getValue().half_edges);
            }
        }
    });
    assert(actual == expected);
    assert(actual.size() == 7);
    std::cout << "L=8 V=4 signed basis verified by exhaustive adjacency enumeration\n";
}

template<Int IO>
void check_loop_generation() {
    hqp_generation::generate_loop<IO,4-IO,3>([](const auto& graphs) {
        using Graph = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        std::set<typename Graph::Array> actual;
        for (const auto& graph : graphs) actual.insert(key(graph));
        assert(actual.size() == graphs.size());
        hqp_generation::generate_fixed_size<Graph::N_VERTICES_,Graph::N_EDGES_+IO>(
            [&](const auto& glued, std::size_t) {
                using Other = typename std::remove_cvref_t<decltype(glued)>::value_type;
                if constexpr (Other::N_IO_ == IO) {
                    std::set<typename Graph::Array> expected;
                    for (const auto& graph : glued) expected.insert(key(graph));
                    assert(actual == expected);
                }
            });
        if constexpr (Graph::N_VERTICES_ == 3)
            assert(actual == enumerate_directly<Graph>());
    });
}

int main() {
    check_hairless_L8_V4();
    check<2>(); check<3>();
    check_loop_generation<0>();
    check_loop_generation<1>();
    check_loop_generation<2>();
    check_loop_generation<3>();
    check_loop_generation<4>();
}
