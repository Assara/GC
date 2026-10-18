#pragma once

#include "Cohomology.hpp"
#include "VectorSpace/block_wiedemann.hpp"

namespace hqp_cohomology {
// Exact coefficients are reduced to the field here; no int8 narrowing.
inline auto packed_matrix(const Matrix& matrix) {
    compressed_sparse_matrix<Field> packed(matrix.rows);
    packed.col_ptr_.resize(matrix.columns.size()+1);
    for(std::size_t c=0;c<matrix.columns.size();++c)
        packed.col_ptr_[c+1]=packed.col_ptr_[c]+matrix.columns[c].size();
    packed.rows_and_coeffs_.resize(packed.col_ptr_.back());
    #pragma omp parallel for num_threads(8) schedule(static)
    for(std::size_t c=0;c<matrix.columns.size();++c)
        for(std::size_t j=0;j<matrix.columns[c].size();++j) {
            const auto& term=matrix.columns[c][j];
            packed.rows_and_coeffs_[packed.col_ptr_[c]+j]=decltype(packed)::Basis(term.getValue(),Field{term.getCoefficient()});
        }
    return packed;
}

inline std::uint64_t matrix_hash(const Matrix& matrix) {
    std::uint64_t h=14695981039346656037ull;
    const auto add=[&](std::uint64_t x) {
        for(unsigned byte=0;byte<8;++byte) { h=(h^(x&255))*1099511628211ull; x>>=8; }
    };
    add(matrix.rows); add(matrix.columns.size());
    for(const auto& column:matrix.columns) {
        add(column.size());
        for(const auto& term:column) { add(term.getValue()); add(term.getCoefficient()); }
    }
    return h;
}

inline std::size_t wiedemann_rank(const Matrix& matrix,const std::filesystem::path& prefix,
                                  std::optional<std::size_t> known_rank={}) {
    using Solver=VectorSpace::block_wiedemann_solver<Field>;
    const auto checksum=matrix_hash(matrix);
    const auto stem=prefix.string()+"_F"+std::to_string(Field::characteristic())+"_"+std::to_string(checksum);
    gc_io::create_directories(prefix.parent_path());
    const auto header=[&](auto& io) {
        gc_io::header(io,"hqp-block-rank",{1,checksum,Field::characteristic(),matrix.rows,matrix.columns.size(),16,17});
    };
    if(gc_io::exists(stem+".result")) {
        gc_io::checkpoint_input saved(stem+".result");header(saved);
        const auto r=gc_io::read_word(saved);saved.finish();
        write_text(stderr,"rank_cached path=",stem," rank=",r,'\n');
        return r;
    }
    std::size_t r=known_rank.value_or(0);
    if(known_rank && r>std::min(matrix.rows,matrix.columns.size())) std::abort();
    if(!known_rank) {
    auto packed=packed_matrix(matrix);
    if(!packed.rows_and_coeffs_.empty()) {
        // Resumable Wiedemann uses its domain: put the smaller dimension there.
        if(packed.domain_dim()>packed.image_dim()) packed=packed.transpose();
        Solver::options options;
        options.block_size=16; options.threads=8; options.trials=1; options.seed=17;
        options.checkpoint_path=stem+".recurrence";
        options.resume_checkpoint=true;
        options.on_checkpoint=[&](std::string_view phase) {
            write_text(stderr,"checkpoint_saved phase=",phase," path=",stem,'\n');
        };
        write_text(stderr,"block_wiedemann rows=",packed.image_dim()," columns=",packed.domain_dim(),
                   " nnz=",packed.rows_and_coeffs_.size()," threads=8 block_size=16 path=",stem,'\n');
        r=Solver(packed,options).rank().rank;
    }
    }
    gc_io::checkpoint_output saved(stem+".result");header(saved);
    gc_io::write_word(saved,r);saved.finish();
    return r;
}
}
