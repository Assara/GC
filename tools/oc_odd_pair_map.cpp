#include "OCGMapExperiment.hpp"
#include "VectorSpace/sparse_rank.hpp"
#include "examplegraphs.hpp"
#include <cassert>
#include <cstdio>
#include <filesystem>

using namespace oc_experiment;
template<Int H,Int V=1> using Tree=Graph<V,V-1,H,0,0,1,fieldType>;

template<class G> std::size_t terms(const OCGC<G>& chain) {
    std::size_t result=0;
    for(const auto& graph:chain.data()) result+=graph.getValue().size();
    return result;
}

template<class G> void check_grade(const G& source,const auto& image,unsigned n) {
    for(const auto& graph:image.data()) {
        assert(odd_vertices(graph.getValue().graph)==odd_vertices(source));
        assert(excess(graph.getValue().graph)+n==excess(source));
        for(const auto& decoration:graph.getValue().raw_elements()) {
            const auto& flags=decoration.getValue().raw();
            assert(std::count(flags.begin(),flags.end(),true)==G::N_VERTICES_+2*n);
        }
    }
}

template<Int N,class G> auto checked_F(const G& graph) {
    const auto previous=F<N-1>(graph);
    const auto defect=on_chain<N-1>(delta0(Complex<G>(graph)))
        +delta_v0(previous).scaled(fieldType{-1});
    assert(defect.delta_e().empty());
    const auto image=F<N>(graph);
    assert((image.delta_e()+defect.scaled(fieldType{-1})).empty());
    check_grade(graph,image,N);
    return image;
}

// Complete labeled tree spaces with the same odd count as the initial
// corolla (zero for even H, one for odd H). Any edge contraction in these
// blocks preserves that count, so splitting from the corolla reaches every
// basis graph. This is not an enumeration of every odd-count block.
template<Int H,Int V=1>
void tree_homology(const std::vector<Tree<H,V>>& basis,std::size_t rank_in,gc_io::output& out) {
    constexpr unsigned last_vertex=1+(H-3)/2;
    if constexpr(V<last_vertex) {
        using G=Tree<H,V>;
        using Target=Tree<H,V+1>;
        std::vector<typename Complex<G>::SplitGC> columns;
        std::vector<Target> target;
        for(const auto& graph:basis) {
            auto column=delta0(Complex<G>(graph));
            assert(delta0(column).data().empty());
            for(const auto& term:column.data()) {
                assert(odd_vertices(term.getValue())==H%2);
                assert(excess(term.getValue())+1==excess(graph));
                target.push_back(term.getValue());
            }
            columns.push_back(std::move(column));
        }
        std::sort(target.begin(),target.end());
        target.erase(std::unique(target.begin(),target.end()),target.end());
        compressed_sparse_matrix<fieldType> matrix(target.size());
        for(const auto& column:columns) {
            std::vector<decltype(matrix)::Basis> entries;
            for(const auto& term:column.data()) {
                const auto it=std::lower_bound(target.begin(),target.end(),term.getValue());
                assert(it!=target.end() && *it==term.getValue());
                entries.emplace_back(it-target.begin(),term.getCoefficient());
            }
            matrix.add_col(entries);
        }
        const auto rank_out=VectorSpace::sparse_rank<fieldType>::compute(matrix).rank;
        assert(rank_in+rank_out<=basis.size());
        const auto homology=basis.size()-rank_in-rank_out;
        out.append(unsigned(H),'\t',unsigned(V),'\t',H%2,'\t',last_vertex-V,'\t',
            basis.size(),'\t',rank_in,'\t',rank_out,'\t',homology,'\n');
        std::printf("tree hairs=%u V=%u excess=%u basis=%zu rank_in=%zu rank_out=%zu H=%zu\n",
            unsigned(H),unsigned(V),last_vertex-V,basis.size(),rank_in,rank_out,homology);
        std::fflush(stdout);
        tree_homology<H,V+1>(target,rank_out,out);
    } else {
        for(const auto& graph:basis) {
            assert(excess(graph)==0);
            assert(delta0(Complex<Tree<H,V>>(graph)).data().empty());
        }
        assert(rank_in<=basis.size());
        out.append(unsigned(H),'\t',unsigned(V),'\t',H%2,"\t0\t",basis.size(),'\t',rank_in,
            "\t0\t",basis.size()-rank_in,'\n');
        std::printf("tree hairs=%u V=%u excess=0 basis=%zu rank_in=%zu rank_out=0 H=%zu\n",
            unsigned(H),unsigned(V),basis.size(),rank_in,basis.size()-rank_in);
        std::fflush(stdout);
    }
}

template<Int H>
void corolla(const std::filesystem::path& directory,gc_io::output& summary,gc_io::output& homology) {
    Tree<H> graph;
    graph.half_edges.fill(0);
    const auto source=Complex<Tree<H>>(graph);
    const auto boundary=delta0(source);
    assert(delta0(boundary).data().empty());
    const auto image0=uniform_F0(graph);
    assert(image0.delta_e().empty());
    assert(delta_v0(delta_v0(image0)).empty());
    assert((delta_v0(image0).delta_e()+delta_v0(image0.delta_e())).empty());
    const auto image1=checked_F<1>(graph);
    if constexpr(H<=4) assert(image1.empty());
    if constexpr(H>=5) assert(!image1.empty());
    std::size_t f2_terms=0,boundary_f1_terms=0;
    if constexpr(H>=7) {
        const auto image2=checked_F<2>(graph);
        f2_terms=terms(image2);
        const auto boundary_image=on_chain<1>(boundary);
        boundary_f1_terms=terms(boundary_image);
        // Boundary images satisfy the full chain-map identity, not merely d_e=0.
        assert((boundary_image+image2.delta_e().scaled(fieldType{-1})
            +delta_v0(image1).scaled(fieldType{-1})).empty());
        assert(delta_v0(image2).empty());
        assert(delta_v0(boundary_image).empty());
        gc_io::output primitive(directory/("C"+std::to_string(H)+".lincomb.bin"));
        gc_io::serialize(primitive,source);
        gc_io::output cycle(directory/("d0_C"+std::to_string(H)+".lincomb.bin"));
        gc_io::serialize(cycle,boundary);
        gc_io::output correction(directory/("F1_d0_C"+std::to_string(H)+".lincomb.bin"));
        gc_io::serialize(correction,boundary_image);
    } else assert(delta_v0(image1).empty());
    summary.append(unsigned(H),'\t',excess(graph),'\t',boundary.data().size(),'\t',terms(image0),'\t',
        terms(image1),'\t',f2_terms,'\t',boundary_f1_terms,'\n');
    std::printf("corolla hairs=%u excess=%u d0=%zu F0=%zu F1=%zu F2=%zu F1(d0 C)=%zu\n",
        unsigned(H),excess(graph),boundary.data().size(),terms(image0),terms(image1),f2_terms,boundary_f1_terms);
    std::fflush(stdout);
    tree_homology<H>(std::vector{graph},0,homology);
}

int main(int argc,char** argv) {
    const std::filesystem::path directory=argc>1 ? argv[1] : "output/oc_odd_pair_map_F32783";
    std::filesystem::create_directories(directory);
    gc_io::output summary(directory/"corollas.tsv");
    summary.append("# symmetric F0; odd-pair-preserving splitting; field=",fieldType::characteristic(),
        "\n# F0,F1,F2 count decorated terms, not underlying graphs\n",
        "hairs\texcess\td0_graphs\tF0\tF1\tF2\tF1_on_boundary\n");
    gc_io::output homology(directory/"tree_homology.tsv");
    homology.append("# c=0,d=1; labeled even hairs; connected trees; odd_vertices=hairs%2; field=",
        fieldType::characteristic(),"; exact ranks\n",
        "hairs\tvertices\todd_vertices\texcess\tbasis\trank_in\trank_out\thomology\n");
    corolla<3>(directory,summary,homology);
    corolla<4>(directory,summary,homology);
    corolla<5>(directory,summary,homology);
    corolla<6>(directory,summary,homology);
    corolla<7>(directory,summary,homology);
    corolla<8>(directory,summary,homology);

    const auto wheel=wheel_graph<5>();
    auto companion=wheel;
    Int edge=0;
    for(Int u=0;u<6;++u) for(Int v=u+1;v<6;++v)
        if(v!=u+1) companion.setEdge(edge++,u,v);
    assert(edge==10);
    assert(!delta0(Complex<decltype(wheel)>(wheel)).data().empty());
    assert(delta0(Complex<decltype(companion)>(companion)).data().empty());
    assert(checked_F<1>(companion).empty());
    const auto wheel_image=checked_F<1>(wheel);
    std::printf("W5: wheel p=%u excess=%u d0_graphs=%zu F1_terms=%zu; companion p=%u excess=%u d0=0 F1=0\n",
        odd_vertices(wheel)/2,excess(wheel),delta0(Complex<decltype(wheel)>(wheel)).data().size(),terms(wheel_image),
        odd_vertices(companion)/2,excess(companion));
    std::puts("Passed: d0^2, decorated d_v0^2, mixed differential, grading, F1/F2 chain identities and boundary images.");
}
