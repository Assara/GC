#include "tools/hqp_standardizer_samples.hpp"
#include <cassert>
#include <map>
#include <iostream>

// Exhaustive signed orbit oracle, independent of refinement and edge sorting.
template<bool PermuteHairs = false, class Graph>
void check_orbit(const Graph& graph, std::mt19937_64& rng) {
    using Field = typename Graph::Field;
    const auto canon = [](const typename Graph::Basis& term) {
        return hqpGraphStandardizer<Graph, PermuteHairs>{}.standardize4(term);
    };
    const auto actual = canon(typename Graph::Basis(graph, Field{1}));
    std::array<Int, Graph::N_VERTICES_> permutation{};
    std::iota(permutation.begin(), permutation.end(), Int{0});
    std::map<typename Graph::Array, int> orbit;
    bool zero = false;
    do {
        Graph image;
        for (std::size_t i = 0; i < Graph::SIZE; ++i) image.half_edges[i] = permutation[graph.half_edges[i]];
        int sign = 1;
        if constexpr (Graph::SWAP_VERTICES_SIGN == -1)
            for (std::size_t i = 0; i < permutation.size(); ++i)
                for (std::size_t j = 0; j < i; ++j)
                    if (permutation[j] > permutation[i]) sign = -sign;
        std::array<std::array<Int,2>, Graph::N_EDGES_> edges{};
        for (std::size_t i = 0; i < edges.size(); ++i)
            edges[i] = {image.half_edges[Graph::N_HAIR + 2*i], image.half_edges[Graph::N_HAIR + 2*i + 1]};
        if constexpr (Graph::SWAP_EDGE_SIGN == -1)
            for (std::size_t i = 0; i < edges.size(); ++i)
                for (std::size_t j = 0; j < i; ++j) {
                    if (edges[j] > edges[i]) sign = -sign;
                    if (edges[j] == edges[i]) zero = true;
                }
        std::sort(edges.begin(), edges.end());
        for (std::size_t i = 0; i < edges.size(); ++i) {
            image.half_edges[Graph::N_HAIR + 2*i] = edges[i][0];
            image.half_edges[Graph::N_HAIR + 2*i + 1] = edges[i][1];
        }
        // Enumerate both hair permutation groups explicitly (no production sort).
        std::array<std::size_t, Graph::N_IO_> inputs{}, outputs{};
        std::iota(inputs.begin(), inputs.end(), Int{0});
        do {
            std::iota(outputs.begin(), outputs.end(), Int{0});
            do {
                auto labeled = image;
                if constexpr (PermuteHairs)
                    for (std::size_t i = 0; i < inputs.size(); ++i) {
                        labeled.half_edges[2*i] = image.half_edges[2*inputs[i]];
                        labeled.half_edges[2*i+1] = image.half_edges[2*outputs[i]+1];
                    }
                auto [it, inserted] = orbit.emplace(labeled.half_edges, sign);
                if (!inserted && it->second != sign) zero = true;
            } while (PermuteHairs && std::next_permutation(outputs.begin(), outputs.end()));
        } while (PermuteHairs && std::next_permutation(inputs.begin(), inputs.end()));
    } while (std::next_permutation(permutation.begin(), permutation.end()));
    assert((actual.getCoefficient() == Field{}) == zero);
    if (!zero) {
        assert(orbit.contains(actual.getValue().half_edges));
        assert(actual.getCoefficient() == Field{orbit.at(actual.getValue().half_edges)});
        assert(canon(actual).total_equality(actual));
    }
    for (int i = 0; i < 8; ++i) {
        auto presentation = hqp_samples::relabel(graph, rng);
        if constexpr (PermuteHairs) {
            auto image = presentation.getValue();
            for (std::size_t direction = 0; direction < 2; ++direction) {
                std::array<Int, Graph::N_IO_> hairs{};
                for (std::size_t j = 0; j < hairs.size(); ++j)
                    hairs[j] = image.half_edges[2*j+direction];
                std::shuffle(hairs.begin(), hairs.end(), rng);
                for (std::size_t j = 0; j < hairs.size(); ++j)
                    image.half_edges[2*j+direction] = hairs[j];
            }
            presentation = typename Graph::Basis(image, presentation.getCoefficient());
        }
        const auto shuffled = canon(presentation);
        assert(shuffled.getCoefficient() == actual.getCoefficient());
        if (!zero) assert(shuffled.getValue() == actual.getValue());
    }
}

template<int c, int d>
void check_parity(std::mt19937_64& rng) {
    using G = hqpGraph<0,10,5,c,d,Z32783>;
    using H = hqpGraph<2,10,5,c,d,Z32783>;
    for (int i = 0; i < 50; ++i) {
        const auto graph = hqp_samples::balanced<G>(rng, i == 0);
        assert(graph.is_balanced());
        check_orbit(graph, rng);
        check_orbit(hqp_samples::balanced<H>(rng), rng);
    }
    for (int i = 0; i < 12; ++i) {
        check_orbit<true>(hqp_samples::balanced<hqpGraph<3,6,3,c,d,Z32783>>(rng), rng);
        check_orbit<true>(hqp_samples::balanced<H>(rng), rng);
    }
    // Identical disconnected corollas gain a vertex-swap symmetry in the quotient.
    check_orbit<true>(hqpGraph<4,0,2,c,d,Z32783>({0,0,0,0,1,1,1,1}), rng);
    check_orbit<true>(hqpGraph<0,0,0,c,d,Z32783>{}, rng);
    check_orbit(hqpGraph<0,4,2,c,d,Z32783>({0,0, 0,0, 1,1, 1,1}), rng);
    check_orbit(hqpGraph<0,0,0,c,d,Z32783>{}, rng);
    // Directed cycles catch sign-reversing automorphisms without parallel edges.
    check_orbit(hqp_samples::balanced<hqpGraph<0,8,4,c,d,Z32783>>(rng, true), rng);
    const auto parent = hqp_samples::balanced<hqpGraph<1,9,3,c,d,Z32783>>(rng);
    const auto splits = parent.unsorted_splits();
    for (const auto& term : splits.raw_elements()) {
        check_orbit(term.getValue(), rng);
    }
    VectorSpace::LinComb<G,Z32783> sum;
    const auto graph = hqp_samples::balanced<G>(rng, true);
    sum.append_in_basis_order(graph,Z32783{1});
    sum.append_in_basis_order(hqp_samples::relabel(graph,rng));
    sum.standardize_and_sort();
    const auto canonical = G::canonized(typename G::Basis(graph,Z32783{2}));
    assert(sum.size() == (canonical.getCoefficient() == Z32783{} ? 0u : 1u));
    if (sum.size()) assert(sum.raw_elements()[0].total_equality(canonical));
}

int main() {
    std::mt19937_64 rng(17);
    check_parity<0,0>(rng);
    check_parity<0,1>(rng);
    check_parity<1,0>(rng);
    check_parity<1,1>(rng);
    std::cout << "hqp standardizer: exhaustive signed-orbit and relabeling checks passed\n";
}
