#include "hoLieBGraph.hpp"
#include "holiebGraphGeneration/ConnectedGenerator.hpp"
#include "holiebGraphGeneration/GraphFiles.hpp"
#include <cassert>
#include <map>
#include <numeric>
#include <cstdio>

template<bool Symmetric,class G> void orbit(const G& g) {
    using S=hoLieBGraphStandardizer<G,Symmetric>;
    const auto canon=S{}.standardize4(typename G::Basis(g,1));
    std::map<typename G::Array,int> images;
    std::array<Int,G::N_VERTICES_> p{};
    std::iota(p.begin(),p.end(),0);
    bool zero=false;
    do {
        G h=g;int sign=1;
        for(auto& x:h.half_edges) x=p[x];
        if constexpr(G::SWAP_VERTICES_SIGN==-1)
            for(std::size_t i=0;i<p.size();++i) for(std::size_t j=0;j<i;++j) if(p[j]>p[i]) sign=-sign;
        // Independent edge inversion count, then sort the endpoint pairs.
        std::array<std::pair<Int,Int>,G::N_EDGES_> edges{};
        for(std::size_t i=0;i<edges.size();++i) {
            edges[i]={h.half_edges[G::N_HAIR+2*i],h.half_edges[G::N_HAIR+2*i+1]};
            if constexpr(G::SWAP_EDGE_SIGN==-1) for(std::size_t j=0;j<i;++j) {
                if(edges[j]>edges[i]) sign=-sign;
                if(edges[j]==edges[i]) zero=true;
            }
        }
        std::sort(edges.begin(),edges.end());
        for(std::size_t i=0;i<edges.size();++i) {
            h.half_edges[G::N_HAIR+2*i]=edges[i].first;
            h.half_edges[G::N_HAIR+2*i+1]=edges[i].second;
        }
        std::array<Int,G::N_OUT_HAIR_> po{};std::iota(po.begin(),po.end(),0);
        do {
            std::array<Int,G::N_IN_HAIR_> pi{};std::iota(pi.begin(),pi.end(),0);
            do {
                G image=h;
                if constexpr(Symmetric) {
                    for(std::size_t i=0;i<po.size();++i) image.half_edges[i]=h.half_edges[po[i]];
                    for(std::size_t i=0;i<pi.size();++i) image.half_edges[G::N_OUT_HAIR_+i]=h.half_edges[G::N_OUT_HAIR_+pi[i]];
                }
                auto [it,inserted]=images.emplace(image.half_edges,sign);
                if(!inserted && it->second!=sign) zero=true;
                const auto c=S{}.standardize4(typename G::Basis(image,sign));
                if(canon.getCoefficient()) assert(c.total_equality(canon));
                else assert(c.getCoefficient()==0);
            } while(Symmetric && std::next_permutation(pi.begin(),pi.end()));
        } while(Symmetric && std::next_permutation(po.begin(),po.end()));
    } while(std::next_permutation(p.begin(),p.end()));
    assert((canon.getCoefficient()==0)==zero);
    if(!zero) {assert(images.contains(canon.getValue().half_edges));assert(images.at(canon.getValue().half_edges)==canon.getCoefficient());}
}

template<class G> void splits(const G& g) {
    using Child=typename G::SplitGraph;
    std::map<typename Child::Array,int> actual,expected;
    const auto raw=g.unsorted_splits();
    for(const auto& t:raw.raw_elements()) {assert(t.getValue().admissible());++actual[t.getValue().half_edges];}
    for(Int v=0;v<G::N_VERTICES_;++v) {
        std::vector<std::size_t> flags;
        for(std::size_t i=0;i<G::SIZE;++i) if(g.half_edges[i]==v) flags.push_back(i);
        for(std::size_t mask=0;mask<(std::size_t{1}<<flags.size());++mask) {
            Child h;std::copy(g.half_edges.begin(),g.half_edges.end(),h.half_edges.begin());
            h.half_edges[G::SIZE]=v;h.half_edges[G::SIZE+1]=G::N_VERTICES_;
            for(std::size_t i=0;i<flags.size();++i) if((mask>>i)&1) h.half_edges[flags[i]]=G::N_VERTICES_;
            if(h.admissible()) ++expected[h.half_edges];
        }
    }
    assert(actual==expected);
    const auto once=g.split_vertex_differential();
    typename Child::SplitLinComb twice;
    for(const auto& t:once.raw_elements()) twice+=t.getValue().split_vertex_differential(t.getCoefficient());
    twice.standardize_and_sort();
    for(const auto& t:twice.raw_elements()) assert(t.getCoefficient()==0);
}

template<class G> auto exhaustive() {
    std::vector<G> found;
    G g;
    const auto enumerate=[&](auto&& self,std::size_t i)->void {
        if(i==G::SIZE) {
            if(g.admissible() && g.connected() && !g.has_tadpole())
                found.push_back(hoLieBGraphStandardizer<G>{}.standardize_no_sign(g));
            return;
        }
        for(Int v=0;v<G::N_VERTICES_;++v) {g.half_edges[i]=v;self(self,i+1);}
    };
    enumerate(enumerate,0);std::sort(found.begin(),found.end());found.erase(std::unique(found.begin(),found.end()),found.end());return found;
}

int main() {
    using G=hoLieBGraph<3,3,2,1,0,1,int>;
    // Cycle with asymmetric hairs; includes a vertex with unequal in/out valence.
    G g({0,1,2, 1,0,2,1,0,2});
    assert(g.admissible() && g.connected() && !g.has_tadpole());
    orbit<false>(g);orbit<true>(g);splits(g);
    using Corolla=hoLieBGraph<1,0,3,2,0,1,int>;
    splits(Corolla{});
    using Tadpole=hoLieBGraph<1,1,2,2,0,1,int>;
    splits(Tadpole{});
    const auto td=Tadpole{}.split_vertex_differential();
    for(const auto& t:td.raw_elements()) if(t.getCoefficient()) assert(t.getValue().has_tadpole());
    hoLieBGraph<1,0,3,0,0,1,int> sink;
    assert(sink.has_source_or_sink() && !sink.admissible());
    hoLieBGraph<1,0,0,3,0,1,int> source;
    assert(source.has_source_or_sink() && !source.admissible());
    assert(source.unsorted_splits().size()==0 && sink.unsorted_splits().size()==0);
    using Parallel=hoLieBGraph<2,2,1,1,0,1,int>;
    Parallel parallel({0,1,0,1,0,1});orbit<true>(parallel);
    assert(Parallel::canonized(Parallel::Basis(parallel,1)).getCoefficient()==0);
    using OddVertices=hoLieBGraph<3,3,2,1,1,1,int>;
    orbit<true>(OddVertices(g.half_edges));splits(OddVertices(g.half_edges));
    // Gluing is generation-only: reject self-contractions before invoking callback.
    bool called=false;
    assert(!Corolla{}.glue_hairs(0,0,[&](const auto&){called=true;}));assert(!called);
    assert(g.glue_hairs(0,0,[&](const auto& child){assert(!child.has_tadpole() && child.admissible() && child.connected());called=true;}));assert(called);

    char directory[]="/tmp/holieb_graph_test_XXXXXX";
    const std::filesystem::path root=mkdtemp(directory);
    std::vector<G> single,multi;
    const auto visit=[&](const auto& layer) {
        using T=typename std::remove_cvref_t<decltype(layer)>::value_type;
        for(const auto& h:layer) assert(h.admissible() && h.connected() && !h.has_tadpole());
        assert(layer==exhaustive<T>());
        const auto path=root/(std::to_string(T::N_EDGES_)+".bin");
        holieb_generation::write_graph_set(path,layer);
        assert(holieb_generation::read_graph_set<T>(path)==layer);
        if constexpr(std::same_as<T,G>) single=layer;
    };
    holieb_generation::generate_connected<3,3,2,1,0,1,int>(visit,1);
    holieb_generation::generate_connected<3,3,2,1,0,1,int>([&](const auto& layer) {
        using T=typename std::remove_cvref_t<decltype(layer)>::value_type;
        if constexpr(std::same_as<T,G>) multi=layer;
    },8);
    assert(single==multi && !single.empty());
    // Graph, field, BasisElement and LinComb use the existing buffered stack.
    using F=hoLieBGraph<3,3,2,1,0,1,Z32783>;
    VectorSpace::LinComb<F,Z32783> combination;
    combination.append_in_basis_order(F(g.half_edges),Z32783{7});
    {gc_io::output out(root/"lincomb.bin");gc_io::serialize(out,combination);}
    {gc_io::input in(root/"lincomb.bin");auto loaded=gc_io::deserialize<decltype(combination)>(in);assert(loaded==combination);}
    std::printf("hoLieB: signed orbits, split oracle, d^2, tadpoles, sources/sinks, exhaustive connected generation, 1/8 threads and serialization passed; final graphs=%zu\n",single.size());
}
