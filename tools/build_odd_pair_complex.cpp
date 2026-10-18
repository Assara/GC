#include "GraphHomology/OddPairFiltration.hpp"
#include "IO/Text.hpp"
#include <chrono>
#include <iostream>
#ifndef GC_HOMOLOGY_LOOP
#define GC_HOMOLOGY_LOOP 6
#endif
using namespace GraphHomology;
constexpr int loop=GC_HOMOLOGY_LOOP;

template<Parity P,int V=4>
void build(const std::filesystem::path& graphs,const std::filesystem::path& output,
    gc_io::output& counts,EnumeratedBasis<loop,V-1,P> lower,
    std::vector<ContractionMatrix> previous={}) {
    const auto start=std::chrono::steady_clock::now();
    std::cout<<"building L="<<loop<<" V="<<V<<" parity="<<int(P)<<std::endl;
    auto middle=EnumeratedBasis<loop,V,P>::load(graphs);
    const auto labels=[](const auto& basis) {
        std::vector<unsigned> result;
        for(const auto& graph:basis.graphs)result.push_back(odd_vertex_pairs(graph));
        return result;
    };
    auto source=labels(middle),target=labels(lower);
    for(std::size_t i=0;i<middle.graphs.size();++i) {
        bool small=true;
        for(auto d:middle.graphs[i].valence_array())small &= d==3 || d==4;
        if(V>loop-1+int(source[i]) || small!=(V==loop-1+int(source[i])))std::abort();
    }
    auto blocks=odd_pair_blocks(contraction_matrix(middle,lower),source,target,loop);
    for(unsigned p=0;p<blocks.size();++p) {
        const auto& m=blocks[p];
        if(!previous.empty())check_chain(previous[p],m);
        const auto filename="d_V"+std::to_string(V)+"_p"+std::to_string(p)+".bin";
        gc_io::output out(output/filename);
        gc_io::header(out,"OddPairDifferential",{1,loop,V,std::uint64_t(P),p,fieldType::characteristic()});
        gc_io::serialize(out,m);out.close();
        counts.append(loop,'\t',V,'\t',p,'\t',m.columns(),'\t',m.rows,'\t',m.nonzeros(),'\n');
    }
    counts.flush();
    std::cout<<"built L="<<loop<<" V="<<V<<" basis="<<middle.size()<<" d0_squared=0 seconds="
        <<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
    if constexpr(V<2*loop-2) {
        lower.graphs.clear();lower.graphs.shrink_to_fit();previous.clear();
        build<P,V+1>(graphs,output,counts,std::move(middle),std::move(blocks));
    }
}
template<Parity P> void run(const char* graphs,const char* output) {
    gc_io::create_directories(output);
    gc_io::output counts(std::filesystem::path(output)/"dimensions.tsv");
    counts.append("loop\tvertices\todd_pairs\tdimension\ttarget_dimension\tnnz\n");
    build<P>(graphs,output,counts,EnumeratedBasis<loop,3,P>{});
}
int main(int argc,char** argv) {
    if(argc!=4)std::abort();
    if(std::string_view(argv[2])=="even")run<Parity::even>(argv[1],argv[3]);
    else if(std::string_view(argv[2])=="odd")run<Parity::odd>(argv[1],argv[3]);
    else std::abort();
}
