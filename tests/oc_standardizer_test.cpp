#include "graph.hpp"
#include "OCGraph_test.hpp"
#include "examplegraphs.hpp"
#include <bit>
#include <cassert>
#include <cstdio>
#include <map>
#include <random>
#include <set>
#include <tuple>

template<class Range>
int parity(const Range& permutation) {
    int sign = 1;
    for (std::size_t i = 0; i < permutation.size(); ++i)
        for (std::size_t j = 0; j < i; ++j)
            if (permutation[j] > permutation[i]) sign = -sign;
    return sign;
}

// Exhaust all vertex permutations, edge permutations and endpoint flips.
// This oracle does not use refinement, edge sorting or production sign code.
template<class G, class Callback>
void every_isomorphism(Callback callback) {
    typename OCGraph<G>::IsoType iso;
    auto& vertices = iso.vertex_permutation_data();
    auto& edges = iso.edge_permutation_data();
    do {
        std::iota(edges.begin(), edges.end(), Int{0});
        do {
            for (unsigned mask = 0; mask < (1u << G::N_EDGES_); ++mask) {
                for (unsigned e = 0; e < G::N_EDGES_; ++e)
                    iso.edge_flip_data()[e] = (mask >> e) & 1;
                callback(iso);
            }
        } while (std::next_permutation(edges.begin(), edges.end()));
    } while (std::next_permutation(vertices.begin(), vertices.end()));
}

template<class G>
auto half_edge_map(const typename OCGraph<G>::IsoType& iso) {
    std::array<Int, G::SIZE> map{};
    for (unsigned i = 0; i < G::N_HAIR; ++i) map[i] = i;
    for (unsigned e = 0; e < G::N_EDGES_; ++e)
        for (unsigned side = 0; side < 2; ++side)
            map[G::N_HAIR + 2*e + side] = G::N_HAIR + 2*iso.edge_permutation_data()[e]
                + (side ^ iso.edge_flip_data()[e]);
    return map;
}

template<class G>
G image_graph(const G& graph, const typename OCGraph<G>::IsoType& iso) {
    G result;
    const auto map = half_edge_map<G>(iso);
    for (unsigned i = 0; i < G::SIZE; ++i)
        result.half_edges[map[i]] = iso.vertex_permutation_data()[graph.half_edges[i]];
    return result;
}

template<class G>
auto image_decoration(const GraphDirections<G>& decoration, const typename OCGraph<G>::IsoType& iso) {
    GraphDirections<G> result;
    const auto map = half_edge_map<G>(iso);
    std::vector<Int> open_images;
    for (unsigned i = 0; i < G::SIZE; ++i) {
        result[map[i]] = decoration[i];
        if (decoration[i]) open_images.push_back(map[i]);
    }
    int sign = parity(iso.vertex_permutation_data()) * parity(open_images);
    if constexpr (G::SWAP_VERTICES_SIGN == -1) sign *= parity(iso.vertex_permutation_data());
    if constexpr (G::SWAP_EDGE_SIGN == -1) sign *= parity(iso.edge_permutation_data());
    if constexpr (G::FLIP_EDGE_SIGN == -1)
        for (bool flip : iso.edge_flip_data()) if (flip) sign = -sign;
    return std::pair{result, sign};
}

template<class Iso>
auto key(const Iso& iso) {
    return std::tuple{iso.vertex_permutation_data(), iso.edge_permutation_data(), iso.edge_flip_data()};
}

template<class G>
OCGraph<G> decorated(const G& graph, const GraphDirections<G>& decoration, int coefficient = 1) {
    typename OCGraph<G>::DirectionComb terms;
    terms.append_in_basis_order(decoration, fieldType{coefficient});
    OCGraph<G> result(graph, std::move(terms));
    result.standardize_and_sort();
    return result;
}

template<class G>
bool equal(const OCGraph<G>& a, const OCGraph<G>& b) {
    using Terms = typename OCGraph<G>::DirectionComb;
    return a.graph == b.graph && static_cast<const Terms&>(a) == static_cast<const Terms&>(b);
}

template<class G>
void check_graph(const G& graph) {
    using OC = OCGraph<G>;
    using Iso = typename OC::IsoType;
    typename OC::Standardizer standardizer;
    const auto canonical = standardizer.standardize_no_sign(graph);
    const auto actual = standardizer.canonical_isomorphisms(graph);
    std::set<decltype(key(Iso{}))> actual_keys, expected_keys;
    for (const auto& iso : actual) {
        assert(image_graph<G>(graph, iso) == canonical);
        assert(actual_keys.insert(key(iso)).second);
    }
    std::vector<Iso> expected;
    every_isomorphism<G>([&](const Iso& iso) {
        if (image_graph<G>(graph, iso) == canonical) {
            expected.push_back(iso);
            expected_keys.insert(key(iso));
        }
    });
    assert(actual_keys == expected_keys);
    assert(standardizer.automorphism_group_size(graph) == expected.size());

    std::mt19937 rng(17);
    for (unsigned mask = 0; mask < (1u << G::SIZE); ++mask) {
        GraphDirections<G> decoration;
        std::array<bool, G::N_VERTICES_> covered{};
        for (unsigned i = 0; i < G::SIZE; ++i) {
            decoration[i] = (mask >> i) & 1;
            if (decoration[i]) covered[graph.half_edges[i]] = true;
        }
        const auto result = decorated(graph, decoration);
        assert(result.graph == canonical);
        assert(result.automorphisms->size() == expected.size());
        for (const auto& iso : *result.automorphisms)
            assert(image_graph<G>(canonical, iso) == canonical);
        if (std::find(covered.begin(), covered.end(), false) != covered.end()) {
            assert(result.size() == 0);
            continue;
        }

        std::map<GraphDirections<G>, int> orbit;
        bool zero = false;
        for (const auto& iso : expected) {
            const auto [image, sign] = image_decoration<G>(decoration, iso);
            const auto [it, inserted] = orbit.emplace(image, sign);
            if (!inserted && it->second != sign) zero = true;
        }
        assert(result.size() == (zero ? 0u : 1u));
        if (!zero) {
            const auto& term = result.raw_elements().front();
            assert(term.getValue() == orbit.begin()->first);
            assert(term.getCoefficient() == fieldType{orbit.begin()->second});
        }
        auto again = result;
        again.standardize_and_sort();
        assert(equal(again, result));
        assert(again.automorphisms == result.automorphisms);
        const auto boundary = result.delta_e();
        assert(boundary.automorphisms == result.automorphisms);
        assert(boundary.delta_e().size() == 0);
        const auto primitive = boundary.delta_e_primitive();
        assert(equal(primitive.delta_e(), boundary));

        // Check the contraction identity on chains, not just on cycles.
        const auto homotopy = result.delta_e_homotopy();
        auto lhs = homotopy.delta_e();
        static_cast<typename OC::DirectionComb&>(lhs) +=
            static_cast<const typename OC::DirectionComb&>(boundary.delta_e_homotopy());
        if (std::popcount(mask) > G::N_VERTICES_) {
            assert(equal(lhs, result));
            if (boundary.size() == 0) assert(equal(result.delta_e_primitive().delta_e(), result));
        } else {
            // The remaining projection is precisely the ordinary GC
            // orientation line: order the open flags by their vertices.
            fieldType coefficient{0};
            for (const auto& term : result.raw_elements()) {
                std::vector<Int> vertices;
                for (unsigned i = 0; i < G::SIZE; ++i)
                    if (term.getValue()[i]) vertices.push_back(result.graph.half_edges[i]);
                coefficient += term.getCoefficient() * fieldType{parity(vertices)};
            }
            auto projection = OC::OCG_F0(result.graph);
            projection *= coefficient;
            static_cast<typename OC::DirectionComb&>(lhs) +=
                static_cast<const typename OC::DirectionComb&>(projection);
            assert(equal(lhs, result));
        }

        // Relabel edges, vertices and endpoints, carrying the combined sign.
        Iso change;
        std::shuffle(change.vertex_permutation_data().begin(), change.vertex_permutation_data().end(), rng);
        std::shuffle(change.edge_permutation_data().begin(), change.edge_permutation_data().end(), rng);
        for (auto& flip : change.edge_flip_data()) flip = rng() & 1;
        const auto [image, sign] = image_decoration<G>(decoration, change);
        const auto relabeled = decorated(image_graph<G>(graph, change), image, sign);
        assert(equal(relabeled, result));

        // Canonicalization must commute with the edge differential.
        typename OC::DirectionComb raw;
        raw.append_in_basis_order(decoration, fieldType{1});
        auto raw_boundary = OC(graph, std::move(raw)).delta_e();
        raw_boundary.standardize_and_sort();
        assert(equal(raw_boundary, boundary));
    }
}

template<int c, int d>
void check_parity() {
    check_graph(Graph<3,3,0,0,c,d,fieldType>({0,1, 1,2, 2,0}));
    check_graph(Graph<2,3,0,0,c,d,fieldType>({0,1, 0,1, 0,1}));
    check_graph(Graph<1,2,0,0,c,d,fieldType>({0,0, 0,0}));
    check_graph(Graph<3,4,0,0,c,d,fieldType>({0,0, 0,1, 0,1, 1,2}));
    check_graph(Graph<2,2,1,1,c,d,fieldType>({0,1, 0,1, 0,1}));
    check_graph(Graph<1,1,1,1,c,d,fieldType>({0,0, 0,0}));
}

template<class G>
void check_differentials(const G& graph) {
    GraphDirections<G> directions;
    for (unsigned i = 0; i < G::SIZE; ++i) directions[i] = i % 2 == 0;
    OCGC<G> input(decorated(graph, directions));
    const auto split = input.delta_v();
    assert(split.delta_v().empty());
    auto anticommutator = split.delta_e() + input.delta_e().delta_v();
    anticommutator.standardize_and_sort();
    assert(anticommutator.empty());
}

template<class G>
void check_F0(const G& graph) {
    using OC = OCGraph<G>;
    const auto image = OC::OCG_F0(graph);
    assert(image.delta_e().size() == 0);
    for (const auto& term : image.raw_elements()) {
        std::array<unsigned, G::N_VERTICES_> opens{};
        for (unsigned i = 0; i < G::SIZE; ++i)
            if (term.getValue()[i]) ++opens[image.graph.half_edges[i]];
        for (unsigned n : opens) assert(n == 1);
    }

    // Include odd edge and vertex permutations, not only automorphisms.
    std::vector<typename OC::IsoType> changes;
    std::mt19937 rng(83);
    for (unsigned trial = 0; trial < 12; ++trial) {
        typename OC::IsoType change;
        std::shuffle(change.vertex_permutation_data().begin(), change.vertex_permutation_data().end(), rng);
        std::shuffle(change.edge_permutation_data().begin(), change.edge_permutation_data().end(), rng);
        for (auto& flip : change.edge_flip_data()) flip = rng() & 1;
        change.template compute_signs<G::N_OUT_HAIR_, G::N_IN_HAIR_, G::C_, G::D_, fieldType>();
        changes.push_back(change);
    }
    assert(check_OCG_F0_exact_equivariance_on_graph("F0 orientation", graph, changes));
    assert(check_OCG_F0_unique_direction_on_graph("F0 decoration", graph, changes));
}

template<Int N, class G>
void check_chain_map(const G& graph) {
    using Complex = GC<G::N_VERTICES_,G::N_EDGES_,G::N_OUT_HAIR_,G::N_IN_HAIR_,G::C_,G::D_>;
    const auto image = OCG_Fn<N>(graph);
    const auto previous = OCG_Fn<N-1>(graph);
    const auto source_boundary = OCG_Fn_on_GC<N-1>(Complex(graph).delta());
    auto defect = source_boundary + previous.delta_v().scaled(fieldType{-1});
    assert(defect.delta_e().empty());
    auto residual = image.delta_e() + defect.scaled(fieldType{-1});
    residual.standardize_and_sort();
    assert(residual.empty());
    for (const auto& graph_term : image.data())
        for (const auto& decoration : graph_term.getValue().raw_elements())
            assert(std::count(decoration.getValue().raw().begin(), decoration.getValue().raw().end(), true)
                == G::N_VERTICES_ + 2*N);
}

int main() {
    check_parity<0,0>();
    check_parity<0,1>();
    check_parity<1,0>();
    check_parity<1,1>();

    // A plain sign-reversing edge swap survives when it also swaps two opens.
    using Parallel = Graph<2,2,1,1,0,1,fieldType>;
    const Parallel graph({0,1, 0,1, 0,1});
    const auto alive = decorated(graph, GraphDirections<Parallel>({true,true, true,false, true,false}));
    assert(alive.size() == 1);
    const auto zero = decorated(graph, GraphDirections<Parallel>({true,true, false,false, false,false}));
    assert(zero.size() == 0);

    using Loop = Graph<1,1,1,1,0,1,fieldType>;
    const auto nonexact = decorated(Loop({0,0, 0,0}), GraphDirections<Loop>({true,false, false,false}));
    assert(nonexact.size() == 1 && nonexact.delta_e().size() == 0);
    // H is a homotopy, not an inverse on the surviving edge cohomology.
    assert(nonexact.delta_e_homotopy().delta_e().size() == 0);
    OCGC<Parallel> chain(alive);
    const auto boundary = chain.delta_e();
    const auto primitive = boundary.delta_e_primitive();
    assert((primitive.delta_e() + boundary.scaled(fieldType{-1})).empty());

    assert(check_canonical_isomorphisms_match_standardization("W5", wheel_graph<5>(), 10));
    assert(check_canonical_isomorphisms_match_standardization("W11", wheel_graph<11>(), 22));
    assert(OCGraph_test<OddLoopGraphType<3>>::object());
    check_differentials(wheel_graph<5>());
    check_differentials(Graph<1,2,0,0,0,1,fieldType>({0,0, 0,0}));
    assert(check_OCG_F0_delta_homotopy_equivalence_on_graph("W5 homotopy", wheel_graph<5>()));
    check_F0(wheel_graph<5>());
    check_F0(wheel_graph<9>());
    using W5 = decltype(wheel_graph<5>());
    auto wheel = W5::Basis(wheel_graph<5>(), fieldType{1});
    wheel = W5::canonized(wheel);
    check_chain_map<1>(wheel.getValue());
    check_chain_map<2>(wheel.getValue());
    check_chain_map<1>(wheel_graph<5>()); // Noncanonical input has the opposite sign.

    W5 complement;
    Int edge = 0;
    for (Int u = 0; u < W5::N_VERTICES_; ++u)
        for (Int v = u+1; v < W5::N_VERTICES_; ++v)
            if (v != u+1) complement.setEdge(edge++, u, v);
    check_chain_map<1>(complement);
    check_chain_map<2>(complement);

    const Graph<2,3,1,1,1,1,fieldType> odd({0,1, 0,1, 0,1, 0,1});
    check_F0(odd);
    check_chain_map<1>(odd);
    check_chain_map<2>(odd);
    // A sign-zero ordinary graph must have zero F0, even when some of
    // its one-open-per-vertex decorations are nonzero edge boundaries.
    Graph<3,3,0,0,0,1,fieldType> triangle({0,1, 1,2, 2,0});
    assert(OCGraph<decltype(triangle)>::OCG_F0(triangle).size() == 0);
    assert(OCG_Fn<0>(triangle).empty());
    std::puts("OC: complete morphism lists, combined signs, edge homotopy and F0/F1/F2 chain identities passed");
}
