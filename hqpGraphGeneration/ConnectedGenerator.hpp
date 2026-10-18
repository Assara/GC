#pragma once

#include "InvariantHairGluing.hpp"

namespace hqp_generation {

// Split a corolla until the requested tree size, retaining unsigned orbits.
// Every balanced tree contracts to the initial corolla along its edges.
template<Int Stop, class Graph, class Visit>
void invariant_tree_layers(std::vector<Graph> graphs, Visit& visit, int threads) {
    if constexpr (Graph::N_VERTICES_ == Stop) {
        invariant_gluing_layers(std::move(graphs), visit, threads);
    } else {
        using Child = typename Graph::SplitGraph;
        using Set = linear_probe_set<HairOrbitKey<Child>>;
        constexpr std::size_t V = Graph::N_VERTICES_;
        std::vector<Set> local(threads);
        #pragma omp parallel num_threads(threads)
        {
            auto& set=local[omp_get_thread_num()];
            hqpGraphStandardizer<Child,true> standardizer;
            #pragma omp for schedule(dynamic,1)
            for (std::size_t job=0;job<graphs.size()*V;++job) {
                typename Graph::SplitLinComb splits;
                graphs[job/V].split_vertex(job%V,splits,typename Graph::Field{1});
                for (const auto& term:splits.raw_elements())
                    set.insert({standardizer.standardize_no_sign(term.getValue()),true});
            }
        }
        std::vector<Graph>().swap(graphs);
        Set merged=std::move(local.front());
        for (std::size_t i=1;i<local.size();++i) {
            for (std::size_t j=0;j<local[i].capacity();++j)
                if (!local[i].data()[j].empty()) merged.insert(local[i].data()[j]);
            local[i]=Set{};
        }
        std::vector<Child> children;
        children.reserve(merged.size());
        for (std::size_t i=0;i<merged.capacity();++i)
            if (!merged.data()[i].empty()) children.push_back(merged.data()[i].graph);
        merged=Set{};
        std::sort(children.begin(),children.end());
        invariant_tree_layers<Stop>(std::move(children),visit,threads);
    }
}

// At the tree layer E=V-1 and IO=Total-V+1. Subsequent gluings preserve
// connectedness and visit every arity down to zero, including tadpoles.
template<Int V, Int Total, signedInt c=0, signedInt d=1,
         class Field=fieldType, class Visit>
void generate_connected(Visit&& visit,int threads=8) {
    if constexpr (V>0 && Total>=2*V) {
        using Seed=hqpGraph<Total-V+1,0,1,c,d,Field>;
        invariant_tree_layers<V>(std::vector<Seed>{Seed{}},visit,threads);
    }
}
}
