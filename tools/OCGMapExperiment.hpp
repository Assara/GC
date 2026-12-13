#pragma once

#include "graph.hpp"
#include "OCGC.hpp"

namespace oc_experiment {

template<class Range> int parity(const Range& indices) {
    int sign=1;
    for(std::size_t i=0;i<indices.size();++i)
        for(std::size_t j=0;j<i;++j)
            if(indices[j]>indices[i]) sign=-sign;
    return sign;
}

// Independent uniform one-open choices, with the exterior vertex-order sign.
template<class G>
OCGC<G> uniform_F0(const G& graph) {
    typename OCGraph<G>::DirectionComb directions;
    std::array<std::vector<Int>,G::N_VERTICES_> adjacent;
    fieldType weight{1};
    for(Int v=0;v<G::N_VERTICES_;++v) {
        adjacent[v]=graph.adjacent(v);
        weight/=fieldType{adjacent[v].size()};
    }
    std::array<Int,G::N_VERTICES_> chosen{};
    auto enumerate=[&](auto&& self,Int v)->void {
        if(v<G::N_VERTICES_) {
            for(Int h:adjacent[v]) { chosen[v]=h; self(self,v+1); }
        } else {
            GraphDirections<G> flags;
            for(Int h:chosen) flags[h]=true;
            directions.append_in_basis_order(flags,weight*fieldType{parity(chosen)});
        }
    };
    enumerate(enumerate,0);
    std::vector<typename OCGC<G>::Base> terms;
    terms.emplace_back(OCGraph<G>(graph,std::move(directions)),fieldType{1});
    return OCGC<G>(std::move(terms));
}

template<class C>
auto uniform_F0(const C& chain) requires requires { typename C::GraphType; } {
    OCGC<typename C::GraphType> result;
    for(const auto& term:chain.data())
        result+=uniform_F0(term.getValue()).scaled(term.getCoefficient());
    return result;
}

template<class G>
using Complex=GC<G::N_VERTICES_,G::N_EDGES_,G::N_OUT_HAIR_,G::N_IN_HAIR_,G::C_,G::D_>;

template<class G> unsigned odd_vertices(const G& graph) {
    unsigned result=0;
    for(Int valence:graph.valence_array()) result+=valence%2;
    return result;
}

// At least trivalent graphs only. Each odd-pair-preserving split lowers this
// by one; it vanishes exactly on 3-4-regular graphs, including hairy graphs.
template<class G> unsigned excess(const G& graph) {
    unsigned result=0;
    for(Int valence:graph.valence_array()) result+=(valence-3)/2;
    return result;
}

template<class C> auto delta0(const C& chain) {
    using Target=typename C::SplitGC;
    std::vector<typename Target::Base> terms;
    for(const auto& term:chain.data()) {
        const auto& graph=term.getValue();
        const unsigned odd=odd_vertices(graph);
        const auto splits=graph.unsorted_splits(term.getCoefficient());
        for(const auto& split:splits.raw_elements())
            if(odd_vertices(split.getValue())==odd) terms.push_back(split);
    }
    Target result(std::move(terms));
    result.standardize_and_sort();
    return result;
}

template<class G> auto delta_v0(const OCGC<G>& chain) {
    using Target=typename OCGC<G>::SplitOCGC;
    std::vector<typename Target::Base> terms;
    for(const auto& term:chain.data()) {
        const unsigned odd=odd_vertices(term.getValue().graph);
        const auto splits=term.getValue().delta_v();
        for(const auto& split:splits.raw_elements())
            if(odd_vertices(split.getValue().graph)==odd)
                terms.emplace_back(split.getValue(),split.getCoefficient()*term.getCoefficient());
    }
    return Target(std::move(terms));
}

template<Int N,class G> auto F(const G& graph);

template<Int N,class C> auto on_chain(const C& chain) {
    using Target=OCGC<typename SplitGraphN<typename C::GraphType,N>::type>;
    Target result;
    for(const auto& term:chain.data())
        result+=F<N>(term.getValue()).scaled(term.getCoefficient());
    return result;
}

// d_e F_n + d_v0 F_(n-1) = F_(n-1) d_0, with symmetric F0.
template<Int N,class G> auto F(const G& graph) {
    if constexpr(N==0) return uniform_F0(graph);
    else {
        const auto defect=on_chain<N-1>(delta0(Complex<G>(graph)))
            +delta_v0(F<N-1>(graph)).scaled(fieldType{-1});
        return defect.delta_e_primitive();
    }
}

} // namespace oc_experiment
