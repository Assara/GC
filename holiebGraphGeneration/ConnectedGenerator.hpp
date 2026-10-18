#pragma once
#include "hoLieBGraph.hpp"
#include "LinearProbeSet.hpp"
#include <omp.h>
#include <vector>

namespace holieb_generation {
template<class Graph> struct Key {
    Graph graph{};
    bool occupied=false;
    bool operator==(const Key&) const noexcept=default;
    bool empty() const noexcept { return !occupied; }
    std::size_t hash() const noexcept {
        std::size_t h=14695981039346656037ull;
        for(auto x:graph.half_edges) h=(h^x)*1099511628211ull;
        return h;
    }
};

// Keep unsigned orbits: an orientation-zero parent can have nonzero descendants.
template<class Child,class Parent,class Expand>
auto next_layer(std::vector<Parent> parents,Expand expand,int threads) {
    using Set=linear_probe_set<Key<Child>>;
    Set merged;
    constexpr std::size_t batch=65536;
    for(std::size_t begin=0;begin<parents.size();begin+=batch) {
        const auto end=std::min(begin+batch,parents.size());
        std::vector<Set> local(threads);
        #pragma omp parallel num_threads(threads)
        {
            auto& set=local[omp_get_thread_num()];
            hoLieBGraphStandardizer<Child> standardizer;
            #pragma omp for schedule(dynamic,1)
            for(std::size_t i=begin;i<end;++i)
                expand(parents[i],[&](const Child& graph) {
                    set.insert({standardizer.standardize_no_sign(graph),true});
                });
        }
        for(auto& set:local) {
            for(std::size_t i=0;i<set.capacity();++i)
                if(!set.data()[i].empty()) merged.insert(set.data()[i]);
            set=Set{};
        }
    }
    std::vector<Parent>().swap(parents);
    std::vector<Child> children;children.reserve(merged.size());
    for(std::size_t i=0;i<merged.capacity();++i)
        if(!merged.data()[i].empty()) children.push_back(merged.data()[i].graph);
    merged=Set{};
    std::sort(children.begin(),children.end());
    return children;
}

template<Int StopEdges,class Graph,class Visit>
void gluing_layers(std::vector<Graph> graphs,Visit& visit,int threads) {
    visit(graphs);
    if constexpr(Graph::N_EDGES_<StopEdges && Graph::N_IN_HAIR_>0 && Graph::N_OUT_HAIR_>0) {
        using Child=hoLieBGraph<Graph::N_VERTICES_,Graph::N_EDGES_+1,
            Graph::N_OUT_HAIR_-1,Graph::N_IN_HAIR_-1,Graph::C_,Graph::D_,typename Graph::Field>;
        auto next=next_layer<Child>(std::move(graphs),[](const Graph& g,auto emit) {
            for(std::size_t i=0;i<Graph::N_IN_HAIR_;++i)
                for(std::size_t o=0;o<Graph::N_OUT_HAIR_;++o) g.glue_hairs(i,o,emit);
        },threads);
        gluing_layers<StopEdges>(std::move(next),visit,threads);
    }
}

template<Int StopVertices,Int StopEdges,class Graph,class Visit>
void tree_layers(std::vector<Graph> graphs,Visit& visit,int threads) {
    if constexpr(Graph::N_VERTICES_==StopVertices)
        gluing_layers<StopEdges>(std::move(graphs),visit,threads);
    else {
        using Child=typename Graph::SplitGraph;
        auto next=next_layer<Child>(std::move(graphs),[](const Graph& g,auto emit) {
            const auto splits=g.unsorted_splits();
            for(const auto& term:splits.raw_elements()) emit(term.getValue());
        },threads);
        tree_layers<StopVertices,StopEdges>(std::move(next),visit,threads);
    }
}

// Visit trees, then all gluing layers through the requested final arity/edge count.
// All layers are connected and tadpole-free, with unsigned symmetric hair orbits.
template<Int V,Int E,Int Out,Int In,signedInt c=0,signedInt d=1,class Field=fieldType,class Visit>
void generate_connected(Visit&& visit,int threads=8) {
    if constexpr(V>0 && int(E)>=int(V)-1 && 2*int(E)+Out+In>=3*int(V)
                 && int(Out)+E>=V && int(In)+E>=V) {
        constexpr Int loops=E-V+1;
        using Seed=hoLieBGraph<1,0,Out+loops,In+loops,c,d,Field>;
        tree_layers<V,E>(std::vector<Seed>{Seed{}},visit,threads);
    }
}
}
