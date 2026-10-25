#include "DistanceFiltration.hpp"
#include "LoopGenerator.hpp"
#include "GraphFiles.hpp"
#include "BlockRank.hpp"
#include <chrono>
#include <map>
#include <tuple>
#include <omp.h>

using namespace hqp_cohomology;
constexpr int W=HQP_WEIGHT;
constexpr int Last=std::min(W,7); // V=7 supplies the outgoing map at V=6.
constexpr int First=std::max(1,W-3); // Include boundaries into degree -2.
using Group=std::pair<unsigned,bool>; // Filtration, both legs at the same vertex.
using Maps=std::map<Group,Matrix>;
using Ranks=std::map<Group,std::size_t>;
std::filesystem::path graph_directory,result_directory;

template<int V>
struct Layer {
    using Graph=hqpGraph<1,W+V-1,V,0,1,int>;
    std::vector<Graph> basis;
    std::vector<Group> group;
    std::vector<std::size_t> local;
    std::map<Group,std::size_t> dimensions;

    void ingest(const std::vector<Graph>& graphs) {
        std::vector<std::vector<Graph>> kept(8);
        #pragma omp parallel num_threads(8)
        {
            auto& own=kept[omp_get_thread_num()];
            #pragma omp for schedule(dynamic,32)
            for (std::size_t i=0;i<graphs.size();++i) {
                if (has_tadpole(graphs[i])) continue;
                const auto term=Graph::canonized(typename Graph::Basis(graphs[i],1));
                if (term.getCoefficient()) own.push_back(term.getValue());
            }
        }
        std::size_t size=0;
        for (const auto& own:kept) size+=own.size();
        basis.reserve(size);
        for (const auto& own:kept) basis.insert(basis.end(),own.begin(),own.end());
        std::sort(basis.begin(),basis.end());
        if (std::adjacent_find(basis.begin(),basis.end())!=basis.end()) std::abort();
        for (const auto& graph:basis) {
            const Group key{OutputDistance(graph).filtration,graph.half_edges[0]==graph.half_edges[1]};
            group.push_back(key);
            local.push_back(dimensions[key]++);
        }
        write_text(stderr,"basis W=",W," V=",V," unsigned=",graphs.size(),
                   " tadpole_free_dimension=",basis.size()," groups=",dimensions.size(),'\n');
    }
};

template<int V>
Maps build_maps(const Layer<V>& source,const Layer<V+1>& target) {
    Maps maps;
    for (const auto& [key,size]:target.dimensions) maps[key].rows=size;
    for (const auto& [key,size]:source.dimensions) maps[key].columns.resize(size);
    // Resolve the map nodes before entering the parallel region.
    std::vector<Matrix*> blocks;
    blocks.reserve(source.basis.size());
    for (const auto& key:source.group) blocks.push_back(&maps.at(key));
    #pragma omp parallel for num_threads(8) schedule(dynamic,16)
    for (std::size_t i=0;i<source.basis.size();++i) {
        auto& column=blocks[i]->columns[source.local[i]];
        const auto differential=lateral_differential(source.basis[i]);
        for (const auto& term:differential.raw_elements()) {
            const auto it=std::lower_bound(target.basis.begin(),target.basis.end(),term.getValue());
            if (it==target.basis.end() || *it!=term.getValue()) std::abort();
            const auto j=it-target.basis.begin();
            if (target.group[j]!=source.group[i]) std::abort();
            column.emplace_back(target.local[j],term.getCoefficient());
        }
    }
    return maps;
}

template<int V,class Layers>
void compute(Layers& layers,Maps previous={},Ranks rank_in={}) {
    auto& source=std::get<V-1>(layers);
    Maps maps;
    if constexpr (V<Last) maps=build_maps(source,std::get<V>(layers));
    else if constexpr (V==W)
        for (const auto& [key,size]:source.dimensions) maps[key].columns.resize(size);
    else return; // Only an adjacent basis, not a reported degree.

    const Matrix empty;
    for (const auto& [key,incoming]:previous) {
        const auto it=maps.find(key);
        if (!square_zero(incoming,it==maps.end()?empty:it->second)) std::abort();
    }
    previous={};
    write_text(stderr,"d_lateral_squared=0_over_Z W=",W," V=",V,'\n');
    Ranks rank_out;
    for (const auto& [key,matrix]:maps) {
        const auto name="w"+std::to_string(W)+"_V"+std::to_string(V)+"_f"
            +std::to_string(key.first)+(key.second?"_same":"_separate");
        std::size_t nnz=0;
        for (const auto& column:matrix.columns) nnz+=column.size();
        write_text(stderr,"rank_start ",name," rows=",matrix.rows," columns=",matrix.columns.size()," nnz=",nnz,'\n');
        const auto r=wiedemann_rank(matrix,result_directory/"block_ranks"/name);
        rank_out[key]=r;
        write_text(stderr,"rank_complete ",name," rank=",r,'\n');
    }
    if constexpr (V<=6 && V>=W-2)
        for (const auto& [key,size]:source.dimensions) {
            const auto ri=rank_in[key],ro=rank_out[key];
            if (ri+ro>size) std::abort();
            write_text(stdout,W,'\t',V,'\t',V-W,"\t1\t",W+V-1,'\t',key.first,'\t',
                       key.second?"same":"separate",'\t',size,'\t',ri,'\t',ro,'\t',size-ri-ro,'\n');
        }
    source={};
    if constexpr (V<Last) compute<V+1>(layers,std::move(maps),std::move(rank_out));
}

int main(int argc,char** argv) {
    if (argc!=3) {
        write_text(stderr,"usage: distance_cohomology GRAPH_DIRECTORY RESULT_DIRECTORY\n");
        return 1;
    }
    graph_directory=argv[1];result_directory=argv[2];
    const auto start=std::chrono::steady_clock::now();
    write_text(stdout,"weight\tV\tdegree\tIO\tE\tfiltration\tleg_placement\tdimension\trank_in\trank_out\tcohomology\n");
    auto layers=[]<std::size_t... I>(std::index_sequence<I...>) {
        return std::tuple<Layer<I+1>...>{};
    }(std::make_index_sequence<Last>{});
    // Small layers use the existing complete unsigned generator. Tadpole and
    // sign-zero parents must remain available until generation is finished.
    hqp_generation::generate_loop<1,W,std::min(5,Last)>([&](const auto& graphs) {
        using Graph=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        constexpr int V=Graph::N_VERTICES_;
        if constexpr (V>=First) std::get<V-1>(layers).ingest(graphs);
    },[&](Int v,std::size_t done,std::size_t total,std::size_t children) {
        if (done==total || done%4096==0)
            write_text(stderr,"generation W=",W," V=",+v," processed=",done,'/',total," children=",children,'\n');
    });
    const auto load=[&]<int V>() {
        if constexpr (V<=Last) {
            using Graph=typename Layer<V>::Graph;
            const auto path=graph_directory/("V"+std::to_string(V)+"_H"+std::to_string(2*(W+V)))
                /("IO1_E"+std::to_string(W+V-1)+".bin");
            write_text(stderr,"loading path=",path.string(),'\n');
            std::get<V-1>(layers).ingest(hqp_generation::read_graph_set<Graph>(path));
        }
    };
    load.template operator()<6>();load.template operator()<7>();
    compute<First>(layers);
    write_text(stderr,"complete W=",W," seconds=",std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(),'\n');
}
