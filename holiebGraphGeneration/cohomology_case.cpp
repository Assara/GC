// Connected tadpole-free (0,1) hoLieB, with symmetric input/output hairs.
#include "ConnectedGenerator.hpp"
#include "GraphFiles.hpp"
#include "hqpGraphGeneration/BlockRank.hpp"
#include <chrono>

using namespace hqp_cohomology;
template<Int V,Int E,Int O,Int I>
auto basis(const std::filesystem::path& root) {
    using G=hoLieBGraph<V,E,O,I,0,1,int>;
    const auto directory=root/("V"+std::to_string(V)+"_E"+std::to_string(E)+"_O"+std::to_string(O)+"_I"+std::to_string(I));
    const auto name="O"+std::to_string(O)+"_I"+std::to_string(I)+"_E"+std::to_string(E);
    const auto path=directory/(name+"_basis.bin");
    if(gc_io::exists(path)) {
        auto result=holieb_generation::read_graph_set<G>(path);
        write_text(stdout,"basis_loaded V=",V," E=",E," dimension=",result.size(),'\n');
        return result;
    }
    gc_io::create_directories(directory);
    std::vector<G> result;
    holieb_generation::generate_connected<V,E,O,I,0,1,int>([&](const auto& graphs) {
        using T=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        write_text(stdout,"generation V=",T::N_VERTICES_," E=",T::N_EDGES_,
            " outputs=",T::N_OUT_HAIR_," inputs=",T::N_IN_HAIR_," graphs=",graphs.size(),'\n');
        if constexpr(std::same_as<T,G>) {
            holieb_generation::write_graph_set(directory/(name+".bin"),graphs);
            std::vector<typename G::Basis> canonical(graphs.size());
            #pragma omp parallel for num_threads(8) schedule(dynamic,64)
            for(std::size_t i=0;i<graphs.size();++i) canonical[i]=G::canonized(typename G::Basis(graphs[i],1));
            for(const auto& term:canonical) if(term.getCoefficient()) result.push_back(term.getValue());
        }
    },8);
    std::sort(result.begin(),result.end());result.erase(std::unique(result.begin(),result.end()),result.end());
    holieb_generation::write_graph_set(path,result);
    if(holieb_generation::read_graph_set<G>(path)!=result) std::abort();
    write_text(stdout,"basis_saved V=",V," E=",E," dimension=",result.size(),'\n');
    return result;
}

template<class G,class H>
Matrix differential(const std::vector<G>& from,const std::vector<H>& to) {
    Matrix matrix;matrix.rows=to.size();matrix.columns.resize(from.size());
    #pragma omp parallel for num_threads(8) schedule(dynamic,16)
    for(std::size_t col=0;col<from.size();++col) {
        const auto image=from[col].split_vertex_differential();
        for(const auto& term:image.raw_elements()) {
            const auto it=std::lower_bound(to.begin(),to.end(),term.getValue());
            if(it==to.end() || *it!=term.getValue()) std::abort();
            matrix.columns[col].emplace_back(it-to.begin(),term.getCoefficient());
        }
    }
    std::size_t nnz=0;for(const auto& col:matrix.columns) nnz+=col.size();
    write_text(stdout,"differential rows=",matrix.rows," columns=",matrix.columns.size()," nnz=",nnz,'\n');
    return matrix;
}

int main(int argc,char** argv) {
    const std::filesystem::path graphs=argc>1 ? argv[1]:"results/holieb_connected_graph_files";
    const std::filesystem::path output=argc>2 ? argv[2]:"results/holieb_cohomology_F32783/L3_O1_I1_V5";
    gc_io::create_directories(output);
    const auto start=std::chrono::steady_clock::now();
    const auto lower=basis<HOLIEB_V-1,HOLIEB_E-1,HOLIEB_OUT,HOLIEB_IN>(graphs);
    const auto middle=basis<HOLIEB_V,HOLIEB_E,HOLIEB_OUT,HOLIEB_IN>(graphs);
    const auto upper=basis<HOLIEB_V+1,HOLIEB_E+1,HOLIEB_OUT,HOLIEB_IN>(graphs);
    const auto incoming=differential(lower,middle),outgoing=differential(middle,upper);
    if(!square_zero(incoming,outgoing)) std::abort();
    write_text(stdout,"verified d_squared=0 over=Z\n");
    const auto ri=wiedemann_rank(incoming,output/"incoming");
    const auto ro=wiedemann_rank(outgoing,output/"outgoing");
    if(ri+ro>middle.size()) std::abort();
    gc_io::text report;
    report.append("V\tE\toutputs\tinputs\tfield\tlower_dimension\tdimension\tupper_dimension\trank_in\trank_out\tcohomology\n",
        HOLIEB_V,'\t',HOLIEB_E,'\t',HOLIEB_OUT,'\t',HOLIEB_IN,"\t32783\t",lower.size(),'\t',middle.size(),
        '\t',upper.size(),'\t',ri,'\t',ro,'\t',middle.size()-ri-ro,'\n');
    {gc_io::output out(output/"result.tsv");out.write(report.str().data(),report.str().size());}
    write_text(stdout,report.str(),"elapsed_seconds=",std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(),'\n');
}
