#pragma once
#include "ContractionMatrices.hpp"
#include "VectorSpace/sparse_transpose.hpp"

namespace GraphHomology {
template<class G> unsigned odd_vertex_pairs(const G& graph) {
    unsigned odd=0;
    for(auto degree:graph.valence_array()) odd+=degree%2;
    if(odd%2)std::abort();
    return odd/2;
}

// Restrict d to its filtration-preserving part, then enumerate each p separately.
inline std::vector<ContractionMatrix> odd_pair_blocks(const ContractionMatrix& matrix,
    std::span<const unsigned> source,std::span<const unsigned> target,unsigned groups) {
    if(source.size()!=matrix.columns() || target.size()!=matrix.rows)std::abort();
    std::vector<ContractionMatrixBuilder> builders(groups);
    std::vector<std::uint32_t> local(target.size());
    for(std::size_t r=0;r<target.size();++r) {
        if(target[r]>=groups)std::abort();
        local[r]=builders[target[r]].rows++;
    }
    std::vector<std::pair<std::uint32_t,int>> entries;
    for(std::size_t c=0;c<source.size();++c) {
        const auto p=source[c];
        if(p>=groups)std::abort();
        entries.clear();
        for(auto i=matrix.offsets[c];i<matrix.offsets[c+1];++i) {
            const auto r=matrix.row_indices[i],q=target[r];
            if(q!=p && q+1!=p)std::abort();
            if(q==p)entries.emplace_back(local[r],matrix.coefficients[i]);
        }
        builders[p].append_column(entries);
    }
    std::vector<ContractionMatrix> result;
    for(auto& builder:builders)result.push_back(std::move(builder).finish());
    return result;
}

struct PeeledRankMatrix {
    std::size_t pivots=0;
    ContractionMatrix core;
};

// An entry alone in its row OR column is a pivot without fill-in. Removing
// both that row and column decreases rank by exactly one over every field
// where the entry is nonzero. The remaining core goes to Block Wiedemann.
inline PeeledRankMatrix peel_rank_matrix(const ContractionMatrix& matrix) {
    VectorSpace::signed_sparse_transpose transposed(matrix);
    const auto rows=std::size_t(matrix.rows),columns=matrix.columns();
    std::vector<std::size_t> degree(rows+columns),queue;
    std::vector<unsigned char> removed(rows+columns);
    for(std::size_t r=0;r<rows;++r)degree[r]=transposed.offsets[r+1]-transposed.offsets[r];
    for(std::size_t c=0;c<columns;++c)degree[rows+c]=matrix.offsets[c+1]-matrix.offsets[c];
    for(std::size_t i=0;i<degree.size();++i)if(degree[i]==1)queue.push_back(i);
    PeeledRankMatrix result;
    for(std::size_t head=0;head<queue.size();++head) {
        const auto v=queue[head];
        if(removed[v] || degree[v]!=1)continue;
        std::size_t r=rows,c=columns;
        if(v<rows) {
            r=v;
            for(auto i=transposed.offsets[r];i<transposed.offsets[r+1];++i)
                if(!removed[rows+transposed.row_indices[i]]) {c=transposed.row_indices[i];break;}
        } else {
            c=v-rows;
            for(auto i=matrix.offsets[c];i<matrix.offsets[c+1];++i)
                if(!removed[matrix.row_indices[i]]) {r=matrix.row_indices[i];break;}
        }
        if(r==rows || c==columns)std::abort();
        removed[r]=removed[rows+c]=1;
        ++result.pivots;
        const auto decrement=[&](std::size_t i) {
            if(!removed[i] && --degree[i]==1)queue.push_back(i);
        };
        for(auto i=matrix.offsets[c];i<matrix.offsets[c+1];++i)decrement(matrix.row_indices[i]);
        for(auto i=transposed.offsets[r];i<transposed.offsets[r+1];++i)decrement(rows+transposed.row_indices[i]);
    }
    ContractionMatrixBuilder core;
    std::vector<std::uint32_t> local(rows);
    for(std::size_t r=0;r<rows;++r)if(!removed[r] && degree[r])local[r]=core.rows++;
    std::vector<std::pair<std::uint32_t,int>> entries;
    for(std::size_t c=0;c<columns;++c)if(!removed[rows+c] && degree[rows+c]) {
        entries.clear();
        for(auto i=matrix.offsets[c];i<matrix.offsets[c+1];++i)
            if(!removed[matrix.row_indices[i]])entries.emplace_back(local[matrix.row_indices[i]],matrix.coefficients[i]);
        core.append_column(entries);
    }
    result.core=std::move(core).finish();
    return result;
}
}
