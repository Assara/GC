#include "Cohomology.hpp"
#include "HairGluing.hpp"
#include "LoopGenerator.hpp"
#include "VectorSpace/sparse_rank.hpp"
#include <chrono>
#include "IO/Text.hpp"
#include <tuple>

#ifndef HQP_MAX_WEIGHT
#define HQP_MAX_WEIGHT 3
#endif

namespace {
using namespace hqp_cohomology;

template<int W, int V, int D>
struct Layer {
    using Array = std::array<Int,2*(W+V)>;
    std::array<std::vector<Array>,W+2> basis;
    std::array<std::size_t,W+2> unsigned_count{}, tadpoles{};
};

template<int W, int V, int D, class Graphs>
void fill_layer(Layer<W,V,D>& layer, const Graphs& graphs) {
        using Raw = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        using Graph = hqpGraph<Raw::N_IO_,Raw::N_EDGES_,V,0,D,int>;
        constexpr auto IO = Graph::N_IO_;
        layer.unsigned_count[IO] = graphs.size();
        for (const auto& raw : graphs) {
            const auto canonical = Graph::canonized(typename Graph::Basis(Graph(raw.half_edges),1));
            if (!canonical.getCoefficient()) {
                // A sign-zero presentation must also have zero differential.
                if (Graph(raw.half_edges).split_vertex_differential().size()) {
                    write_text(stderr, "d does not descend through sign-zero graphs\n");
                    std::exit(1);
                }
                continue;
            }
            const auto& graph = canonical.getValue();
            layer.basis[IO].push_back(graph.half_edges);
            bool has_tadpole = false;
            for (std::size_t e = Graph::N_HAIR; e < Graph::SIZE; e += 2)
                has_tadpole |= graph.half_edges[e] == graph.half_edges[e+1];
            layer.tadpoles[IO] += has_tadpole;
        }
        std::sort(layer.basis[IO].begin(),layer.basis[IO].end());
}

template<int W, int V, int D>
auto make_layer() {
    Layer<W,V,D> layer;
    hqp_generation::generate_fixed_size<V,W+V>([&](const auto& graphs, std::size_t) {
        fill_layer(layer,graphs);
        using Graph = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        write_text(stderr, "basis w=", W, " V=", V, " IO=", +Graph::N_IO_, " graphs=", graphs.size(), " dimension=", layer.basis[Graph::N_IO_].size(), '\n');
    });
    return layer;
}

template<int IO, bool All = true, int W, int V, int D>
void build_maps(const Layer<W,V,D>& source, const Layer<W,V+1,D>& target,
                std::array<Matrix,W+2>& matrices) {
    using Graph = hqpGraph<IO,W+V-IO,V,0,D,int>;
    auto& matrix = matrices[IO];
    matrix.rows = target.basis[IO].size();
    for (const auto& raw : source.basis[IO]) {
        std::vector<Term> column;
        const auto differential = Graph(raw).split_vertex_differential();
        for (const auto& term : differential.raw_elements()) {
            const auto& key = term.getValue().half_edges;
            const auto& basis = target.basis[IO];
            const auto found = std::lower_bound(basis.begin(),basis.end(),key);
            if (found == basis.end() || *found != key) {
                write_text(stderr, "differential target absent from generated basis\n");
                std::exit(1);
            }
            column.emplace_back(found-basis.begin(),term.getCoefficient());
        }
        matrix.columns.push_back(std::move(column));
    }
    if constexpr (All && IO > 0) build_maps<IO-1>(source,target,matrices);
}

template<int W, int V, int D>
void compute(Layer<W,V,D> current, const std::array<Matrix,W+2>& previous,
             const std::array<std::size_t,W+2>& rank_in) {
    const auto start = std::chrono::steady_clock::now();
    Layer<W,V+1,D> next;
    std::array<Matrix,W+2> maps;
    std::array<std::size_t,W+2> rank_out{};
    if constexpr (V < W) {
        next = make_layer<W,V+1,D>();
        build_maps<W+1>(current,next,maps);
    } else {
        for (int io=0;io<=W+1;++io) maps[io].columns.resize(current.basis[io].size());
    }
    for (int io=0;io<=W+1;++io) {
        if (!square_zero(previous[io],maps[io])) {
            write_text(stderr, "d^2 != 0: w=", W, " V=", V, " IO=", io, " d=", D, '\n');
            std::exit(1);
        }
        write_text(stderr, "rank w=", W, " V=", V, " IO=", io, " rows=", maps[io].rows, " columns=", maps[io].columns.size(), '\n');
        rank_out[io] = rank(maps[io]);
        write_text(stderr, "rank_complete w=", W, " V=", V, " IO=", io, " rank=", rank_out[io], '\n');
    }
    for (int io=0;io<=W+1;++io) {
        const auto dimension = current.basis[io].size();
        if (rank_in[io]+rank_out[io] > dimension) std::exit(1);
        std::size_t nnz=0;
        for (const auto& col : maps[io].columns) nnz += col.size();
        write_text(stdout, W, "\t0\t", D, '\t', Field::characteristic(), '\t', io, '\t', W+1-io, '\t', V, '\t', W+V-io, '\t', V-D*W, '\t', W-V, '\t', current.unsigned_count[io], '\t', dimension, '\t', current.tadpoles[io], '\t', rank_in[io], '\t', rank_out[io], '\t', dimension-rank_in[io]-rank_out[io], '\t', nnz, '\n');
    }
    write_text(stderr, "complete w=", W, " c=0 d=", D, " V=", V, " d_squared=0_over_Z seconds=", std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(), '\n');
    if constexpr (V < W) compute<W,V+1,D>(std::move(next),maps,rank_out);
}

template<int W>
void weights() {
    compute<W,1,0>(make_layer<W,1,0>(),{},{});
    compute<W,1,1>(make_layer<W,1,1>(),{},{});
    if constexpr (W < HQP_MAX_WEIGHT) weights<W+1>();
}
template<int IO, int W, int V>
void compute_case() {
    const auto start=std::chrono::steady_clock::now();
    constexpr int L=W+1-IO;
    constexpr int D = 1;
    Layer<W,V-1,D> lower;
    Layer<W,V,D> middle;
    Layer<W,V+1,D> upper;
    hqp_generation::generate_loop<IO,L,V+1>([&](const auto& graphs) {
        using Graph = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        write_text(stderr, "IO=", IO, " generated V=", +Graph::N_VERTICES_, " E=", +Graph::N_EDGES_, " graphs=", graphs.size(), '\n');
        if constexpr (Graph::N_VERTICES_ == V-1) fill_layer(lower,graphs);
        if constexpr (Graph::N_VERTICES_ == V) fill_layer(middle,graphs);
        if constexpr (Graph::N_VERTICES_ == V+1) fill_layer(upper,graphs);
    });
    std::array<Matrix,W+2> incoming, outgoing;
    write_text(stderr, "building incoming differential", '\n');
    build_maps<IO,false>(lower,middle,incoming);
    write_text(stderr, "building outgoing differential", '\n');
    build_maps<IO,false>(middle,upper,outgoing);
    if (!square_zero(incoming[IO],outgoing[IO])) {
        write_text(stderr, "d^2 != 0", '\n');
        std::exit(1);
    }
    write_text(stderr, "d_squared=0_over_Z; computing ranks", '\n');
    write_text(stderr, "IO=", IO, " incoming ", incoming[IO].rows, 'x', incoming[IO].columns.size(), '\n');
    const auto ri=rank(incoming[IO]);
    write_text(stderr, "IO=", IO, " incoming_rank=", ri, "; outgoing ", outgoing[IO].rows, 'x', outgoing[IO].columns.size(), '\n');
    const auto ro=rank(outgoing[IO]);
    const auto dim=middle.basis[IO].size();
    if (ri+ro > dim) std::exit(1);
    std::size_t nnz=0;
    for (const auto& col : outgoing[IO].columns) nnz+=col.size();
    write_text(stdout, W, "\t0\t", D, '\t', Field::characteristic(), '\t', IO, '\t', L, '\t', V, '\t', L+V-1, '\t', V-W, '\t', W-V, '\t', middle.unsigned_count[IO], '\t', dim, '\t', middle.tadpoles[IO], '\t', ri, '\t', ro, '\t', dim-ri-ro, '\t', nnz, '\n');
    write_text(stderr, "adjacent_dimensions=", lower.basis[IO].size(), ',', dim, ',', upper.basis[IO].size(), '\n');
    write_text(stderr, "IO=", IO, " complete seconds=", std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(), '\n');
}

template<int IO, int W, int V>
void compute_arities() {
    compute_case<IO,W,V>();
    if constexpr (IO < W+1) compute_arities<IO+1,W,V>();
}

// Generate a weight once, ranking each differential once. Drop completed
// bases and matrices as the next vertex layer becomes available.
template<int IO, int W, int Last>
void compute_fixed_arity() {
    constexpr int Stop=std::min(W,Last+1);
    auto layers=[]<std::size_t... I>(std::index_sequence<I...>) {
        return std::tuple<Layer<W,I+1,1>...>{};
    }(std::make_index_sequence<Stop>{});
    const auto start=std::chrono::steady_clock::now();
    auto last=start;
    Matrix previous;
    std::size_t previous_rank=0;
    auto report=[&]<int V>(const Layer<W,V,1>& layer, std::size_t ri, std::size_t ro, const Matrix& outgoing) {
        if (ri+ro>layer.basis[IO].size()) std::exit(1);
        std::size_t nnz=0;
        for (const auto& column:outgoing.columns) nnz+=column.size();
        write_text(stdout, W, "\t0\t1\t", Field::characteristic(), '\t', IO, '\t', W+1-IO, '\t', V, '\t', W+V-IO, '\t', V-W, '\t', W-V, '\t', layer.unsigned_count[IO], '\t', layer.basis[IO].size(), '\t', layer.tadpoles[IO], '\t', ri, '\t', ro, '\t', layer.basis[IO].size()-ri-ro, '\t', nnz, '\n');
    };
    hqp_generation::generate_loop<IO,W+1-IO,Stop>([&](const auto& graphs) {
        using Graph=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        constexpr int V=Graph::N_VERTICES_;
        auto& current=std::get<V-1>(layers);
        fill_layer(current,graphs);
        write_text(stderr, "basis w=", W, " IO=", IO, " V=", V, " graphs=", graphs.size(), " dimension=", current.basis[IO].size(), '\n');
        if constexpr (V>1) {
            auto& lower=std::get<V-2>(layers);
            std::array<Matrix,W+2> maps;
            build_maps<IO,false>(lower,current,maps);
            auto& matrix=maps[IO];
            if (!square_zero(previous,matrix)) { write_text(stderr, "d^2 != 0\n"); std::exit(1); }
            write_text(stderr, "rank w=", W, " V=", V-1, " rows=", matrix.rows, " columns=", matrix.columns.size(), " d_squared=0_over_Z", '\n');
            const auto r=rank(matrix);
            write_text(stderr, "rank_complete w=", W, " V=", V-1, " rank=", r, '\n');
            report(lower,previous_rank,r,matrix);
            lower={};
            previous=std::move(matrix);
            previous_rank=r;
        }
        if constexpr (V==W && V<=Last) report(current,previous_rank,0,{});
    },[&](Int vertex,std::size_t processed,std::size_t total,std::size_t children) {
        const auto now=std::chrono::steady_clock::now();
        if (now-last>=std::chrono::seconds(5) || processed==total) {
            write_text(stderr,"splitting V=",+vertex," processed=",processed,'/',total,
                       " children=",children," elapsed_seconds=",
                       std::chrono::duration<double>(now-start).count(),'\n');
            last=now;
        }
    });
}

}

int main() {
    write_text(stdout, "weight\tc\td\tprime\tIO\tloop\tV\tE\tdegree\texcess\tgraphs\tdimension\ttadpole_basis_graphs\trank_in\trank_out\tcohomology\tnnz_out\n");
#if defined(HQP_FIXED_IO)
    compute_fixed_arity<HQP_FIXED_IO,HQP_SURVEY_WEIGHT,HQP_LAST_VERTEX>();
#elif defined(HQP_ARITY_TOTAL)
    compute_arities<0,HQP_ARITY_TOTAL-HQP_TARGET_VERTICES,HQP_TARGET_VERTICES>();
#elif defined(HQP_TARGET_LOOP)
    compute_case<0,HQP_TARGET_LOOP-1,HQP_TARGET_VERTICES>();
#elif defined(HQP_SURVEY_WEIGHT)
    compute<HQP_SURVEY_WEIGHT,1,1>(make_layer<HQP_SURVEY_WEIGHT,1,1>(),{},{});
#else
    weights<1>();
#endif
}
