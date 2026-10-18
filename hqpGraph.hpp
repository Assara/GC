#pragma once

#include <algorithm>
#include <array>
#include <cstddef>

#include "types.hpp"
#include "IO/Serialization.hpp"
#include "VectorSpace/LinComb.hpp"
#include "hqpGraphStandardizer.hpp"

template <Int N_IO, Int N_EDGES, Int N_VERTICES,
          signedInt c, signedInt d, typename fieldType>
class hqpGraph {
public:
    static constexpr Int N_IO_ = N_IO;
    static constexpr Int N_EDGES_ = N_EDGES;
    static constexpr Int N_VERTICES_ = N_VERTICES;
    static constexpr signedInt C_ = c;
    static constexpr signedInt D_ = d;
    static constexpr signedInt SWAP_EDGE_SIGN = ((c % 2 != 0) != (d % 2 != 0)) ? -1 : 1;
    static constexpr signedInt SWAP_VERTICES_SIGN = -SWAP_EDGE_SIGN;
    static constexpr std::size_t N_HAIR = std::size_t{N_IO} * 2;
    static constexpr std::size_t SIZE = (std::size_t{N_IO} + N_EDGES) * 2;
    using Field = fieldType;
    using Array = std::array<Int, SIZE>;
    using SplitGraph = hqpGraph<N_IO, N_EDGES + 1, N_VERTICES + 1, c, d, fieldType>;
    using Basis = BasisElement<hqpGraph, fieldType>;
    using SplitLinComb = VectorSpace::LinComb<SplitGraph, fieldType>;

    // Vertex labels are zero-based. Even slots are incoming, odd slots outgoing,
    // with the N_IO incoming/outgoing hair pairs first, then internal edges.
    Array half_edges{};

    constexpr hqpGraph() = default;
    constexpr explicit hqpGraph(const Array& edges) : half_edges(edges) {}

    static Basis canonized(const Basis& input) {
        return hqpGraphStandardizer<hqpGraph>{}.standardize4(input);
    }

    // Ordinary S_IO x S_IO coinvariants: hair relabelings carry no sign.
    static Basis canonized_hair_invariant(const Basis& input) {
        return hqpGraphStandardizer<hqpGraph, true>{}.standardize4(input);
    }

    template<class Stream>
    static void serialize_header(Stream& io) {
        gc_io::header(io,"hqpGraph",{1,N_IO,N_EDGES,N_VERTICES,
            static_cast<std::uint64_t>(c),static_cast<std::uint64_t>(d),sizeof(Int)});
    }
    void serialize_raw(gc_io::output& out) const {
        out.write(reinterpret_cast<const char*>(half_edges.data()),sizeof(half_edges));
    }
    static hqpGraph deserialize_raw(gc_io::input& in) {
        hqpGraph graph;
        gc_io::read_bytes(in,graph.half_edges.data(),sizeof(graph.half_edges));
        return graph;
    }

    constexpr bool operator==(const hqpGraph&) const = default;

    constexpr bool operator<(const hqpGraph& other) const {
        return half_edges < other.half_edges;
    }

    constexpr signedInt compare(const hqpGraph& other) const {
        for (std::size_t i = 0; i < SIZE; ++i)
            if (half_edges[i] != other.half_edges[i])
                return signedInt{half_edges[i]} - other.half_edges[i];
        return 0;
    }

    // Stable insertion sort of directed (incoming, outgoing) endpoint pairs.
    // Hairs stay fixed. Return the edge permutation sign, as Graph does;
    // detecting sign-reversing automorphisms is a separate standardizer step.
    constexpr signedInt sortEdges() {
        signedInt sign = 1;
        for (std::size_t edge = 1; edge < N_EDGES; ++edge) {
            const Int incoming = half_edges[N_HAIR + 2 * edge];
            const Int outgoing = half_edges[N_HAIR + 2 * edge + 1];
            std::size_t position = edge;
            while (position > 0) {
                const auto previous = N_HAIR + 2 * (position - 1);
                if (half_edges[previous] < incoming ||
                    (half_edges[previous] == incoming && half_edges[previous + 1] <= outgoing))
                    break;
                half_edges[previous + 2] = half_edges[previous];
                half_edges[previous + 3] = half_edges[previous + 1];
                if constexpr (SWAP_EDGE_SIGN == -1) sign = -sign;
                --position;
            }
            half_edges[N_HAIR + 2 * position] = incoming;
            half_edges[N_HAIR + 2 * position + 1] = outgoing;
        }
        return sign;
    }

    constexpr bool is_balanced() const {
        std::array<signedInt, N_VERTICES> balance{};
        for (std::size_t i = 0; i < SIZE; ++i) {
            const Int vertex = half_edges[i];
            if (vertex >= N_VERTICES) return false;
            balance[vertex] += (i % 2 == 0) ? 1 : -1;
        }
        for (const auto value : balance)
            if (value != 0) return false;
        return true;
    }

    // Raw splits, with the same appended edge/vertex convention as Graph.
    // No canonicalization or additional differential signs are applied here.
    void split_vertex(Int vertex, SplitLinComb& result, fieldType coef) const {
        if (coef == fieldType{}) return;

        std::array<std::size_t, SIZE / 2> incoming{}, outgoing{};
        std::size_t ni = 0, no = 0;
        for (std::size_t i = 0; i < SIZE; i += 2) {
            if (half_edges[i] == vertex) incoming[ni++] = i;
            if (half_edges[i + 1] == vertex) outgoing[no++] = i + 1;
        }

        if (ni < 3) return;

        SplitGraph graph;
        std::copy(half_edges.begin(), half_edges.end(), graph.half_edges.begin());
        graph.half_edges[SIZE] = vertex;
        graph.half_edges[SIZE + 1] = N_VERTICES;

        // The new vertex supplies the outgoing end of the new edge. Moving
        // k inputs and k-1 outputs gives arities k and ni-k+1, both >= 2.
        std::array<bool, SIZE / 2> move_in{}, move_out{};
        for (std::size_t k = 2; k < ni; ++k) {
            std::fill_n(move_in.begin(), ni, false);
            std::fill_n(move_in.begin(), k, true);
            do {
                for (std::size_t i = 0; i < ni; ++i)
                    graph.half_edges[incoming[i]] = move_in[i] ? N_VERTICES : vertex;
                std::fill_n(move_out.begin(), no, false);
                std::fill_n(move_out.begin(), k - 1, true);
                do {
                    for (std::size_t i = 0; i < no; ++i)
                        graph.half_edges[outgoing[i]] = move_out[i] ? N_VERTICES : vertex;
                    result.append_in_basis_order(graph, coef);
                } while (std::prev_permutation(move_out.begin(), move_out.begin() + no));
            } while (std::prev_permutation(move_in.begin(), move_in.begin() + ni));
        }
    }

    SplitLinComb unsorted_splits(fieldType coef = fieldType{1}) const {
        SplitLinComb result;
        for (Int vertex = 0; vertex < N_VERTICES; ++vertex)
            split_vertex(vertex, result, coef);
        return result;
    }

    // Appended-edge/vertex orientation, as in Graph. Canonicalization supplies
    // the permutation signs; balanced split terms have initial coefficient +1.
    SplitLinComb split_vertex_differential(fieldType coef = fieldType{1}) const {
        auto result = unsorted_splits(coef);
        result.standardize_and_sort();
        return result;
    }
};
