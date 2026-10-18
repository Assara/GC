#include "GraphHomology/OddPairFiltration.hpp"
#include "VectorSpace/sparse_rank.hpp"
#include <cassert>
#include <iostream>
#include <random>
using namespace GraphHomology;
std::size_t exact_rank(const ContractionMatrix& m) {
    compressed_sparse_matrix<fieldType> a(m.rows);
    for(std::size_t c=0;c<m.columns();++c) {
        std::vector<decltype(a)::Basis> terms;
        for(auto i=m.offsets[c];i<m.offsets[c+1];++i)
            terms.emplace_back(m.row_indices[i],fieldType(int(m.coefficients[i])));
        a.add_col(terms);
    }
    return VectorSpace::sparse_rank<fieldType>::compute(a).rank;
}
int main() {
    std::mt19937 rng(1701);
    for(unsigned trial=0;trial<500;++trial) {
        ContractionMatrixBuilder builder;
        builder.rows=rng()%30;
        const unsigned columns=rng()%30,density=1+rng()%10;
        std::vector<std::pair<std::uint32_t,int>> terms;
        for(unsigned c=0;c<columns;++c) {
            terms.clear();
            for(unsigned r=0;r<builder.rows;++r)if(rng()%density==0)
                terms.emplace_back(r,int(rng()%7)-3);
            builder.append_column(terms);
        }
        auto m=std::move(builder).finish();
        auto peeled=peel_rank_matrix(m);
        assert(exact_rank(m)==peeled.pivots+exact_rank(peeled.core));
    }
    // A filtration-decreasing term must not enter either diagonal block.
    ContractionMatrixBuilder builder;builder.rows=3;
    std::vector<std::pair<std::uint32_t,int>> terms{{0,1},{1,2},{2,-1}};
    builder.append_column(terms);
    auto m=std::move(builder).finish();
    const std::array<unsigned,1> source{1};const std::array<unsigned,3> target{0,1,1};
    auto blocks=odd_pair_blocks(m,source,target,2);
    assert(blocks[0].columns()==0 && blocks[0].rows==1);
    assert(blocks[1].columns()==1 && blocks[1].rows==2 && blocks[1].nonzeros()==2);
    assert(blocks[1].coefficients[0]==2 && blocks[1].coefficients[1]==-1);
    std::cout<<"500 exact rank/peeling comparisons and filtration restriction passed\n";
}
