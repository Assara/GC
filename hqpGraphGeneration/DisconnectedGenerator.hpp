#pragma once

#include "InvariantHairGluing.hpp"

namespace hqp_generation {
// Every vertex starts as a balanced corolla of arity >=2. Nondecreasing
// arities enumerate each disconnected seed once, modulo vertex permutations.
template<Int V, Int Total, signedInt c = 0, signedInt d = 1,
         class Field = fieldType, class Visit>
void generate_disconnected(Visit&& visit, int threads = 8) {
    if constexpr (V > 0 && Total >= 2*V) {
        using Seed = hqpGraph<Total,0,V,c,d,Field>;
        std::vector<Seed> seeds;
        Seed seed;
        const auto partitions = [&](auto&& self, unsigned vertex, unsigned remaining,
                                    unsigned minimum, unsigned slot) -> void {
            if (vertex == V) {
                if (remaining == 0)
                    seeds.push_back(hqpGraphStandardizer<Seed,true>{}.standardize_no_sign(seed));
                return;
            }
            for (unsigned arity = minimum; arity*(V-vertex) <= remaining; ++arity) {
                for (unsigned i = 0; i < arity; ++i)
                    seed.half_edges[2*(slot+i)] = seed.half_edges[2*(slot+i)+1] = vertex;
                self(self, vertex+1, remaining-arity, arity, slot+arity);
            }
        };
        partitions(partitions, 0, Total, 2, 0);
        std::sort(seeds.begin(), seeds.end());
        invariant_gluing_layers(std::move(seeds), visit, threads);
    }
}
}
