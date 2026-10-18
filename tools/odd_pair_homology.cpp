#include "GraphHomology/OddPairFiltration.hpp"
#include "VectorSpace/block_wiedemann.hpp"
#include "VectorSpace/sparse_rank.hpp"
#include "IO/Text.hpp"
#include <iostream>
using namespace GraphHomology;
using Solver=VectorSpace::block_wiedemann_solver<fieldType>;

std::size_t exact_rank(const ContractionMatrix& matrix) {
    compressed_sparse_matrix<fieldType> oracle(matrix.rows);
    for(std::size_t c=0;c<matrix.columns();++c) {
        std::vector<decltype(oracle)::Basis> column;
        for(auto i=matrix.offsets[c];i<matrix.offsets[c+1];++i)
            column.emplace_back(matrix.row_indices[i],fieldType(int(matrix.coefficients[i])));
        oracle.add_col(column);
    }
    return VectorSpace::sparse_rank<fieldType>::compute(oracle).rank;
}

struct Entry {std::size_t dimension=0,rank=0; bool done=false,exact=false;};
int main(int argc,char** argv) {
    if(argc!=4)std::abort();
    const std::filesystem::path directory(argv[1]);
    const unsigned loop=gc_io::number<unsigned>(argv[2]);
    const std::string parity(argv[3]);
    if(loop<3 || (parity!="even" && parity!="odd"))std::abort();
    std::vector<std::vector<Entry>> table(2*loop,std::vector<Entry>(loop));
    for(auto& x:table[2*loop-1])x.done=x.exact=true;
    const auto save_table=[&] {
        gc_io::output out(directory/"homology.tsv");
        out.append("loop\tparity\tprime\tvertices\todd_pairs\tdimension\trank_down\trank_up\te1_dimension\tall_3_4_valent\tranks_exact\n");
        for(unsigned v=4;v<=2*loop-2;++v)for(unsigned p=0;p<loop;++p) {
            const auto& a=table[v][p];const auto& b=table[v+1][p];
            if(!a.done || !b.done)continue;
            if(a.rank+b.rank>a.dimension)std::abort();
            out.append(loop,'\t',parity,'\t',fieldType::characteristic(),'\t',v,'\t',p,'\t',a.dimension,'\t',a.rank,'\t',b.rank,'\t',a.dimension-a.rank-b.rank,'\t',int(v==loop-1+p),'\t',int(a.exact && b.exact),'\n');
        }
    };
    for(unsigned v=4;v<=2*loop-2;++v)for(unsigned p=0;p<loop;++p) {
        const auto stem="d_V"+std::to_string(v)+"_p"+std::to_string(p);
        const auto path=directory/(stem+".bin");
        gc_io::input in(path);
        const auto checksum=gc_io::file_checksum(in,in.size());
        gc_io::header(in,"OddPairDifferential",{1,loop,v,parity=="odd",p,fieldType::characteristic()});
        auto matrix=gc_io::deserialize<ContractionMatrix>(in);
        if(in.tellg()!=in.size())std::abort();
        auto& entry=table[v][p];entry.dimension=matrix.columns();
        const auto result_path=directory/(stem+".rank-result");
        const auto header=[&](auto& io) {
            gc_io::header(io,"OddPairRank",{1,checksum,fieldType::characteristic(),matrix.rows,matrix.columns(),16,17});
        };
        if(gc_io::exists(result_path)) {
            gc_io::checkpoint_input saved(result_path);header(saved);
            entry.rank=gc_io::read_word(saved);entry.exact=gc_io::read_word(saved);saved.finish();
            entry.done=true;save_table();continue;
        }
        const auto start=std::chrono::steady_clock::now();
        auto peeled=peel_rank_matrix(matrix);
        const auto& core=peeled.core;
        std::cout<<"rank L="<<loop<<" parity="<<parity<<" V="<<v<<" p="<<p
            <<" rows="<<matrix.rows<<" columns="<<matrix.columns()<<" nnz="<<matrix.nonzeros()
            <<" peeled_pivots="<<peeled.pivots<<" core_rows="<<core.rows<<" core_columns="<<core.columns()
            <<" core_nnz="<<core.nonzeros()<<std::endl;
        entry.rank=peeled.pivots;entry.exact=!core.nonzeros();
        if(core.nonzeros()) {
            Solver::options options;
            options.block_size=16;options.trials=1;options.threads=8;options.seed=17;options.log=&std::cout;
            options.checkpoint_path=directory/(stem+"_"+std::to_string(checksum)+".recurrence");
            options.resume_checkpoint=true;
            // A checkpointed solver uses the domain: transpose explicitly to
            // put the smaller dimension there, without changing rank.
            if(core.columns()<=core.rows)entry.rank+=Solver(core,options).rank().rank;
            else {
                VectorSpace::signed_sparse_transpose transposed(core);
                ContractionMatrix smaller;
                smaller.rows=transposed.rows;
                smaller.offsets=std::move(transposed.offsets);
                smaller.row_indices=std::move(transposed.row_indices);
                smaller.coefficients=std::move(transposed.coefficients);
                entry.rank+=Solver(smaller,options).rank().rank;
            }
            if(std::max(core.columns(),std::size_t(core.rows))<=2000) {
                if(entry.rank!=peeled.pivots+exact_rank(core))std::abort();
                entry.exact=true;
            }
        }
        if(std::max(matrix.columns(),std::size_t(matrix.rows))<=2000)
            if(entry.rank!=exact_rank(matrix))std::abort();
        gc_io::checkpoint_output saved(result_path);header(saved);
        gc_io::write_word(saved,entry.rank);gc_io::write_word(saved,entry.exact);saved.finish();
        entry.done=true;save_table();
        std::cout<<"rank_complete V="<<v<<" p="<<p<<" rank="<<entry.rank<<" exact="<<entry.exact
            <<" seconds="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
    }
}
