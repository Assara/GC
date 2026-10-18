#include "TreeGenerator.hpp"
#include <bit>
#include <cassert>
#include <iostream>
#include <set>

template<class Graph>
bool is_tree(const Graph& graph) {
    std::array<bool, Graph::N_VERTICES_> reached{};
    reached[0] = true;
    for (std::size_t pass = 0; pass < Graph::N_VERTICES_; ++pass)
        for (std::size_t e = Graph::N_HAIR; e < Graph::SIZE; e += 2) {
            const auto u = graph.half_edges[e], v = graph.half_edges[e+1];
            if (reached[u] || reached[v]) reached[u] = reached[v] = true;
        }
    return Graph::N_EDGES_ + 1 == Graph::N_VERTICES_ &&
           std::all_of(reached.begin(), reached.end(), [](bool value) { return value; });
}

// Exhaustively minimize over vertex labels, independently of color refinement.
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

template<class Graph>
auto enumerate_directly() {
    constexpr unsigned V = Graph::N_VERTICES_, E = Graph::N_EDGES_;
    std::array<std::array<Int,2>, V*(V-1)/2> pairs{};
    unsigned count = 0;
    for (Int u = 0; u < V; ++u)
        for (Int v = u+1; v < V; ++v) pairs[count++] = {u,v};
    unsigned hair_assignments = 1;
    for (std::size_t i = 0; i < Graph::N_HAIR; ++i) hair_assignments *= V;
    std::set<typename Graph::Array> result;
    for (unsigned mask = 0; mask < (1u << pairs.size()); ++mask) {
        if (std::popcount(mask) != E) continue;
        for (unsigned directions = 0; directions < (1u << E); ++directions) {
            Graph graph;
            unsigned edge = 0;
            for (unsigned i = 0; i < pairs.size(); ++i) {
                if (!(mask & (1u << i))) continue;
                const auto flip = (directions >> edge) & 1;
                graph.half_edges[Graph::N_HAIR + 2*edge] = pairs[i][flip];
                graph.half_edges[Graph::N_HAIR + 2*edge + 1] = pairs[i][1-flip];
                ++edge;
            }
            if (!is_tree(graph)) continue;
            for (unsigned assignment = 0; assignment < hair_assignments; ++assignment) {
                unsigned rest = assignment;
                for (std::size_t h = 0; h < Graph::N_HAIR; ++h) {
                    graph.half_edges[h] = rest % V;
                    rest /= V;
                }
                if (!graph.is_balanced()) continue;
                bool valid = true;
                for (Int v = 0; v < V; ++v)
                    valid &= std::count(graph.half_edges.begin(), graph.half_edges.end(), v) >= 4;
                if (valid) result.insert(key(graph));
            }
        }
    }
    return result;
}

template<Int IO>
void check() {
    unsigned layers = 0;
    hqp_generation::generate_trees<IO>([&](const auto& graphs, std::size_t) {
        using Graph = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        ++layers;
        std::set<typename Graph::Array> actual;
        for (const auto& graph : graphs) {
            assert(graph.is_balanced() && is_tree(graph));
            actual.insert(key(graph));
        }
        assert(actual.size() == graphs.size());
        assert(actual == enumerate_directly<Graph>());
        std::cout << "IO=" << +IO << " V=" << +Graph::N_VERTICES_ << " trees=" << graphs.size() << " verified\n";
    });
    assert(layers == (IO >= 2 ? IO-1 : 0));
}

int main() {
    check<0>();
    check<1>();
    check<2>();
    check<3>();
    check<4>();
}
