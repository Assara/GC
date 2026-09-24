#include "IO/Text.hpp"
#include "coalgebra_utils.hpp"
#include "examplegraphs.hpp"
#include "GraphHomology/ContractionMatrices.hpp"
#include "IO/Filesystem.hpp"
#include <chrono>
#include <fstream>
#include <sstream>
#include <omp.h>

using F=fieldType;
using Source=GraphHomology::EnumeratedBasis<9,10,GraphHomology::Parity::even>;
using Target=GraphHomology::EnumeratedBasis<10,14,GraphHomology::Parity::even>;
using Clock=std::chrono::steady_clock;

template<class Basis>
Basis read_basis(const std::filesystem::path& path) {
    Basis basis;
    gc_io::input in(path);
    if(!in)gc_io::fail("cannot read basis: "+path.string());
    std::string line;gc_io::getline(in,line);
    if(line!="basis_id\tordered_directed_edges")gc_io::fail("unexpected basis header");
    while(gc_io::getline(in,line)) {
        gc_io::tokens tokens(line);
        if(gc_io::number<std::size_t>(tokens.next())!=basis.graphs.size())gc_io::fail("basis enumeration mismatch");
        typename Basis::G g;
        for(Int e=0;e<Basis::G::N_EDGES_;++e) {
            auto edge=tokens.next();auto comma=edge.find(',');
            if(comma==std::string_view::npos)gc_io::fail("invalid edge");
            auto u=gc_io::number<unsigned>(edge.substr(0,comma));
            auto v=gc_io::number<unsigned>(edge.substr(comma+1));
            if(u>=Basis::G::N_VERTICES_ || v>=Basis::G::N_VERTICES_ || u==v)gc_io::fail("invalid endpoint");
            g.setEdge(e,u,v);
        }
        if(!tokens.next().empty())gc_io::fail("extra basis fields");
        if(!basis.graphs.empty() && !(basis.graphs.back().half_edges<g.half_edges))gc_io::fail("unsorted basis");
        basis.graphs.push_back(g);
    }
    return basis;
}

std::vector<std::vector<F>> read_vectors(const std::filesystem::path& path,std::size_t n,std::size_t count) {
    std::vector<std::vector<F>> result(count,std::vector<F>(n));
    gc_io::input in(path);if(!in)gc_io::fail("cannot read vectors");
    std::string line;gc_io::getline(in,line);
    if(line!="vector_id\tbasis_id\tcoefficient_mod_p")gc_io::fail("unexpected vector header");
    while(gc_io::getline(in,line)) {
        gc_io::tokens t(line);auto j=gc_io::number<std::size_t>(t.next());
        auto i=gc_io::number<std::size_t>(t.next());auto c=gc_io::number<unsigned>(t.next());
        if(j>=count || i>=n || !c || c>=F::characteristic() || result[j][i]!=F{} || !t.next().empty())gc_io::fail("invalid vector entry");
        result[j][i]=F(c);
    }
    return result;
}

std::vector<F> read_aut(const std::filesystem::path& path,std::size_t n) {
    std::vector<F> result;result.reserve(n);
    gc_io::input in(path);if(!in)gc_io::fail("cannot read automorphisms");
    std::string line;gc_io::getline(in,line);
    if(line!="basis_id\tautomorphism_order")gc_io::fail("unexpected automorphism header");
    while(gc_io::getline(in,line)) {
        gc_io::tokens t(line);auto i=gc_io::number<std::size_t>(t.next());
        auto a=gc_io::number<std::uint64_t>(t.next());
        if(i!=result.size() || !a || a%F::characteristic()==0)gc_io::fail("invalid automorphism order");
        result.emplace_back(a%F::characteristic());
    }
    if(result.size()!=n)gc_io::fail("automorphism dimension mismatch");
    return result;
}

void write_vector(const std::filesystem::path& path,const std::vector<F>& x) {
    gc_io::output out(path);out.append("vector_id\tbasis_id\tcoefficient_mod_p\n");
    for(std::size_t i=0;i<x.size();++i)if(x[i]!=F{})out.append(0,'\t',i,'\t',x[i].value(),'\n');
    out.close();if(!out)gc_io::fail("vector write failed");
}

int main(int argc,char** argv) {
    if(argc!=5)gc_io::fail("Usage: bracket_l5_w9 W9_RESULT L10_RESULT L10_GRAPH_DIRECTORY OUTPUT_DIRECTORY");
    const std::filesystem::path source_path=argv[1],target_path=argv[2],graphs=argv[3],out=argv[4];
    if(!gc_io::create_directory(out))gc_io::fail("output directory already exists");
    const auto start=Clock::now();
    auto elapsed=[&]{return std::chrono::duration<double>(Clock::now()-start).count();};
    std::cout<<"phase=load prime="<<F::characteristic()<<" threads=8"<<std::endl;
    auto source=read_basis<Source>(source_path/"basis.tsv");
    auto target=read_basis<Target>(target_path/"basis.tsv");
    auto w=read_vectors(source_path/"vectors.tsv",source.size(),1)[0];
    auto h=read_vectors(target_path/"vectors.tsv",target.size(),2);
    auto aut=read_aut(target_path/"automorphisms.tsv",target.size());
    std::vector<std::size_t> active;
    for(std::size_t i=0;i<w.size();++i)if(w[i]!=F{})active.push_back(i);
    std::cout<<"phase=bracket graphs=0/"<<active.size()<<" target_dimension="<<target.size()<<" elapsed_seconds="<<elapsed()<<std::endl;
    constexpr int workers=8;
    std::vector<std::vector<F>> local(workers,std::vector<F>(target.size()));
    std::array<std::uint64_t,workers> insertions{},vertices{},zero{};
    const auto loop=loop_graph<5>();
    auto last=Clock::now();
    // Reverse insertion leaves four bivalent vertices. With outer edges first,
    // [L5,W9] = -(W9 insert L5): 5*18 is even in the edge-order sign.
    for(std::size_t first=0;first<active.size();first+=128) {
        const auto end=std::min(first+128,active.size());
#pragma omp parallel for schedule(dynamic,1) num_threads(workers)
        for(std::size_t pos=first;pos<end;++pos) {
            const auto id=active[pos];const auto& g=source.graphs[id];
            const auto tid=omp_get_thread_num();const auto degrees=g.valence_array();
            for(Int v=0;v<Source::G::N_VERTICES_;++v)if(degrees[v]>=5) {
                ++vertices[tid];
                coalgebra_utils::for_each_gra_insertion(g,v,loop,-w[id],3,[&](const auto& graph,F coefficient){
                    ++insertions[tid];
                    Target::G::Basis term(graph,coefficient);Target::G::std(term);
                    if(term.getCoefficient()==F{}) {++zero[tid];return;}
                    local[tid][target.index(term.getValue())]+=term.getCoefficient();
                });
            }
        }
        const auto now=Clock::now();
        if(now-last>=std::chrono::seconds(5) || end==active.size()) {
            std::cout<<"bracket graphs="<<end<<'/'<<active.size()
                <<" eligible_vertices="<<std::accumulate(vertices.begin(),vertices.end(),std::uint64_t{})
                <<" insertions="<<std::accumulate(insertions.begin(),insertions.end(),std::uint64_t{})
                <<" sign_zero="<<std::accumulate(zero.begin(),zero.end(),std::uint64_t{})
                <<" elapsed_seconds="<<elapsed()<<std::endl;last=now;
        }
    }
    std::vector<F> bracket(target.size());
    for(const auto& part:local)for(std::size_t i=0;i<bracket.size();++i)bracket[i]+=part[i];
    local.clear();local.shrink_to_fit();
    write_vector(out/"bracket_raw.tsv",bracket);
    std::cout<<"phase=validate_splitting raw_saved=true elapsed_seconds="<<elapsed()<<std::endl;
    auto upper=GraphHomology::EnumeratedBasis<10,15,GraphHomology::Parity::even>::load(graphs);
    std::cout<<"phase=build_up_matrix upper_dimension="<<upper.size()<<" elapsed_seconds="<<elapsed()<<std::endl;
    auto up=GraphHomology::contraction_matrix(upper,target);
    std::uint64_t residual=0;
#pragma omp parallel for schedule(static) num_threads(workers) reduction(+:residual)
    for(std::size_t c=0;c<up.columns();++c) {
        F sum{};
        for(auto j=up.offsets[c];j<up.offsets[c+1];++j) {
            const auto r=up.row_indices[j];sum+=up.coefficients[j]*aut[r]*bracket[r];
        }
        if(sum!=F{})++residual;
    }
    std::cout<<"splitting_residual_nonzeros="<<residual<<" elapsed_seconds="<<elapsed()<<std::endl;
    if(residual)gc_io::fail("bracket is not natural-splitting closed; raw result retained for convention diagnosis");
    F g00{},g01{},g11{},q0{},q1{};
    for(std::size_t i=0;i<target.size();++i) {
        g00+=aut[i]*h[0][i]*h[0][i];g01+=aut[i]*h[0][i]*h[1][i];g11+=aut[i]*h[1][i]*h[1][i];
        q0+=aut[i]*h[0][i]*bracket[i];q1+=aut[i]*h[1][i]*bracket[i];
    }
    const auto determinant=g00*g11-g01*g01;
    if(determinant==F{})gc_io::fail("singular harmonic Gram matrix");
    const auto a0=(g11*q0-g01*q1)/determinant,a1=(g00*q1-g01*q0)/determinant;
    const auto bracket_norm=a0*q0+a1*q1;
    // Orthogonal separation is possible only for a non-isotropic bracket line.
    // Otherwise retain an explicitly noncanonical coordinate complement.
    const F c0=bracket_norm!=F{} ? q1 : (a0!=F{} ? F{} : F{1});
    const F c1=bracket_norm!=F{} ? -q0 : (a0!=F{} ? F{1} : F{});
    std::vector<F> projected(target.size()),complement(target.size());
    for(std::size_t i=0;i<target.size();++i) {
        projected[i]=a0*h[0][i]+a1*h[1][i];
        complement[i]=c0*h[0][i]+c1*h[1][i];
    }
    write_vector(out/"bracket_harmonic.tsv",projected);
    if(a0!=F{} || a1!=F{})write_vector(out/"complement.tsv",complement);
    gc_io::output metadata(out/"metadata.txt");
    metadata.append("prime=",F::characteristic()," loop=10 vertices=14 edges=23 parity=even\n",
        "source=",source_path.string(),"\ntarget_basis=",(target_path/"basis.tsv").string(),
        "\nconvention=[L5,W9]=-(W9_insert_L5),outer_edges_first,minimum_valence=3\n",
        "splitting_residual_nonzeros=",residual,"\ngram=",g00.value(),",",g01.value(),",",g11.value(),
        "\npairings=",q0.value(),",",q1.value(),"\nbracket_coordinates=",a0.value(),",",a1.value(),
        "\nbracket_weighted_norm=",bracket_norm.value(),"\ncomplement_coordinates=",c0.value(),",",c1.value(),
        "\ncomplement_orthogonal=",bracket_norm!=F{}," (pairing choice, not an intrinsic class identification)\n",
        "projection_assumes_saved_harmonic_basis_complete=true\nelapsed_seconds=",elapsed(),'\n');
    metadata.close();if(!metadata)gc_io::fail("metadata write failed");
    std::cout<<"complete=true bracket_coordinates="<<a0.value()<<','<<a1.value()<<" elapsed_seconds="<<elapsed()<<std::endl;
}
