#include "ConnectedGenerator.hpp"
#include "BlockRank.hpp"
#include "GraphFiles.hpp"
#include <chrono>

using namespace hqp_cohomology;
constexpr int W = HQP_WEIGHT;
constexpr int Arities = W+2;
std::filesystem::path rank_directory, reuse_results;
#ifdef HQP_FILE_IO
std::filesystem::path graph_directory;
#endif
std::filesystem::path rank_path(int vertex,int io) {
    return rank_directory/("w"+std::to_string(W)+"_V"+std::to_string(vertex)+"_IO"+std::to_string(io));
}

template<int V>
struct Layer {
    using Array = std::array<Int,2*(W+V)>;
    std::array<std::vector<Array>,Arities> basis;
};

template<class Graph>
auto differential(const Graph& graph) {
    auto raw = graph.unsorted_splits();
    using Child = typename Graph::SplitGraph;
    std::vector<typename Child::Basis> terms;
    for (const auto& term : raw.raw_elements()) {
        auto canonical = Child::canonized_hair_invariant(term);
        if (canonical.getCoefficient()) terms.push_back(canonical);
    }
    std::sort(terms.begin(), terms.end(), [](const auto& a, const auto& b) {
        return a.getValue() < b.getValue();
    });
    std::size_t count=0;
    for (std::size_t i=0; i<terms.size();) {
        auto term=terms[i++];
        int coefficient=term.getCoefficient();
        while (i<terms.size() && terms[i].getValue()==term.getValue())
            coefficient+=terms[i++].getCoefficient();
        if (coefficient) {
            term.set_coefficient(coefficient);
            terms[count++]=term;
        }
    }
    terms.resize(count);
    return terms;
}

template<int V>
auto make_layer() {
    Layer<V> layer;
    const auto ingest=[&](const auto& graphs) {
        using Graph=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        constexpr int IO=Graph::N_IO_;
        std::vector<unsigned char> keep(graphs.size());
        #pragma omp parallel for num_threads(8) schedule(dynamic,32)
        for (std::size_t i=0;i<graphs.size();++i) {
            const auto term=Graph::canonized_hair_invariant(typename Graph::Basis(graphs[i],1));
            keep[i]=term.getCoefficient()!=0;
            // Check descent through all discarded orientation relations.
            if (!keep[i] && !differential(graphs[i]).empty()) std::abort();
        }
        std::vector<std::size_t> index(graphs.size()+1);
        for(std::size_t i=0;i<graphs.size();++i) index[i+1]=index[i]+keep[i];
        layer.basis[IO].resize(index.back());
        #pragma omp parallel for num_threads(8) schedule(static)
        for(std::size_t i=0;i<graphs.size();++i)
            if(keep[i]) layer.basis[IO][index[i]]=graphs[i].half_edges;
        write_text(stderr,"basis W=",W," V=",V," IO=",IO,
                   " dimension=",layer.basis[IO].size(),'\n');
    };
#ifdef HQP_FILE_IO
    using Graph=hqpGraph<HQP_FILE_IO,W+V-HQP_FILE_IO,V,0,1,int>;
    const auto path=graph_directory/("V"+std::to_string(V)+"_H"+std::to_string(2*(W+V)))
        /("IO"+std::to_string(HQP_FILE_IO)+"_E"+std::to_string(W+V-HQP_FILE_IO)+".bin");
    write_text(stderr,"loading path=",path.string(),'\n');
    ingest(hqp_generation::read_graph_set<Graph>(path));
#else
    hqp_generation::generate_connected<V,W+V,0,1,int>(ingest);
#endif
    return layer;
}

template<int IO,int V>
void build_maps(const Layer<V>& source,const Layer<V+1>& target,
                std::array<Matrix,Arities>& maps) {
    using Graph=hqpGraph<IO,W+V-IO,V,0,1,int>;
    auto& matrix=maps[IO];
    const auto& basis=target.basis[IO];
    matrix.rows=basis.size();
    matrix.columns.resize(source.basis[IO].size());
    #pragma omp parallel for num_threads(8) schedule(dynamic,32)
    for (std::size_t i=0;i<matrix.columns.size();++i) {
        for (const auto& term:differential(Graph(source.basis[IO][i]))) {
            const auto& key=term.getValue().half_edges;
            const auto found=std::lower_bound(basis.begin(),basis.end(),key);
            if (found==basis.end() || *found!=key) std::abort();
            matrix.columns[i].emplace_back(found-basis.begin(),term.getCoefficient());
        }
    }
    #ifndef HQP_FILE_IO
    if constexpr(IO>0) build_maps<IO-1>(source,target,maps);
    #endif
}

template<int V>
void compute(Layer<V> current,std::array<Matrix,Arities> previous,
             std::array<std::size_t,Arities> rank_in) {
    Layer<V+1> next;
    std::array<Matrix,Arities> maps;
    std::array<std::size_t,Arities> rank_out{};
    if constexpr(V<W) {
        next=make_layer<V+1>();
        build_maps<W+1>(current,next,maps);
    } else {
        for(int io=0;io<Arities;++io) maps[io].columns.resize(current.basis[io].size());
    }
    for(int io=0;io<Arities;++io)
        if(!square_zero(previous[io],maps[io])) std::abort();
    previous={};
    write_text(stderr,"rank_start W=",W," V=",V," d_squared=0_over_Z\n");
    for(int io=0;io<Arities;++io)
        rank_out[io]=wiedemann_rank(maps[io],rank_path(V,io));
    for(int io=0;io<=W+1;++io) {
        const auto dim=current.basis[io].size();
        if(rank_in[io]+rank_out[io]>dim) std::abort();
        write_text(stdout,W,'\t',V,'\t',V-W,'\t',io,'\t',W+V-io,'\t',dim,'\t',
                   rank_in[io],'\t',rank_out[io],'\t',dim-rank_in[io]-rank_out[io],'\n');
    }
    write_text(stderr,"complete W=",W," V=",V,'\n');
    current={};
    if constexpr(V<W) compute<V+1>(std::move(next),std::move(maps),rank_out);
}

#ifdef HQP_TARGET_VERTEX
template<int V>
void compute_case() {
    const auto start=std::chrono::steady_clock::now();
    const auto seconds=[&] {
        return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    };
    auto lower=make_layer<V-1>();
    auto middle=make_layer<V>();
    auto upper=make_layer<V+1>();
    write_text(stderr,"bases_complete elapsed_seconds=",seconds(),'\n');
    std::array<Matrix,Arities> incoming,outgoing;
    #ifdef HQP_FILE_IO
    build_maps<HQP_FILE_IO>(lower,middle,incoming);
    #else
    build_maps<W+1>(lower,middle,incoming);
    #endif
    lower={};
    #ifdef HQP_FILE_IO
    build_maps<HQP_FILE_IO>(middle,upper,outgoing);
    #else
    build_maps<W+1>(middle,upper,outgoing);
    #endif
    upper={};
    write_text(stderr,"matrices_complete elapsed_seconds=",seconds(),'\n');
    for(int io=0;io<Arities;++io)
        if(!square_zero(incoming[io],outgoing[io])) std::abort();
    write_text(stderr,"d_squared=0_over_Z elapsed_seconds=",seconds(),'\n');
    std::array<std::optional<std::pair<std::size_t,std::size_t>>,Arities> known;
    if(!reuse_results.empty()) {
        gc_io::input saved(reuse_results);
        if(!saved) std::abort();
        std::string line;
        saved.line(line); // TSV header.
        while(saved.line(line)) {
            int w,v,degree,io,e;
            std::size_t dim,ri,ro,h;
            gc_io::tokens tokens(line);
            if(!tokens.read(w,v,degree,io,e,dim,ri,ro,h) || w!=W || v!=V || degree!=V-W
               || io<0 || io>=Arities || e!=W+V-io || dim!=middle.basis[io].size()
               || ri+ro>dim || h!=dim-ri-ro) std::abort();
            known[io]=std::pair{ri,ro};
        }
    }
    // One eight-thread block Wiedemann solve at a time, smallest arity first.
    std::array<int,Arities> order{};
    std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](int a,int b) {
        return middle.basis[a].size()<middle.basis[b].size();
    });
    for(int io:order) {
#ifdef HQP_FILE_IO
        if(io!=HQP_FILE_IO) continue;
#endif
        write_text(stderr,"arity_start IO=",io," incoming=",incoming[io].rows,'x',incoming[io].columns.size(),
                   " outgoing=",outgoing[io].rows,'x',outgoing[io].columns.size(),
                   " elapsed_seconds=",seconds(),'\n');
        const auto begin=std::chrono::steady_clock::now();
        const auto ri=wiedemann_rank(incoming[io],rank_path(V-1,io),
            known[io] ? std::optional<std::size_t>(known[io]->first) : std::nullopt);
        write_text(stderr,"rank_in IO=",io," rank=",ri," elapsed_seconds=",seconds(),'\n');
        incoming[io]={};
        const auto ro=wiedemann_rank(outgoing[io],rank_path(V,io),
            known[io] ? std::optional<std::size_t>(known[io]->second) : std::nullopt);
        outgoing[io]={};
        const auto dim=middle.basis[io].size();
        if(ri+ro>dim) std::abort();
        const auto duration=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        {
            write_text(stdout,W,'\t',V,'\t',V-W,'\t',io,'\t',W+V-io,'\t',dim,'\t',
                       ri,'\t',ro,'\t',dim-ri-ro,'\n');
            write_text(stderr,"arity_complete IO=",io," rank_seconds=",duration,
                       " elapsed_seconds=",seconds(),'\n');
        }
    }
    write_text(stderr,"complete elapsed_seconds=",seconds(),'\n');
}
#endif

int main(int argc,char** argv) {
    rank_directory=argc>1 ? argv[1] : "output/hqp_block_ranks";
    gc_io::create_directories(rank_directory);
    #ifdef HQP_FILE_IO
    graph_directory=argc>2 ? argv[2] : "results/hqp_connected_graph_files";
    #else
    if(argc>2) reuse_results=argv[2];
    #endif
    write_text(stdout,"weight\tV\tdegree\tIO\tE\tdimension\trank_in\trank_out\tcohomology\n");
#ifdef HQP_TARGET_VERTEX
    compute_case<HQP_TARGET_VERTEX>();
#else
    compute<1>(make_layer<1>(),{},{});
#endif
}
