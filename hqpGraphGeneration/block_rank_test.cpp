#include "BlockRank.hpp"
#include <cassert>
#include <unistd.h>
using namespace hqp_cohomology;
int main() {
    char directory[]="/tmp/hqp_block_rank_XXXXXX";
    const auto root=std::filesystem::path(mkdtemp(directory));
    for(unsigned rows:{0u,3u,7u,19u}) for(unsigned columns:{0u,4u,9u,23u}) {
        Matrix matrix; matrix.rows=rows; matrix.columns.resize(columns);
        for(unsigned c=0;c<columns;++c)
            for(unsigned r=0;r<rows;++r) {
                // Deliberately dependent columns and coefficients beyond int8.
                int x=((r+1)*((c%3)+1)*173)%509-254;
                if(x) matrix.columns[c].emplace_back(r,x);
            }
        const auto exact=rank(matrix);
        const auto path=root/(std::to_string(rows)+"_"+std::to_string(columns));
        assert(wiedemann_rank(matrix,path)==exact);
        assert(wiedemann_rank(matrix,path)==exact);
    }
    Matrix large;large.rows=31;large.columns.resize(29);
    for(unsigned c=0;c<28;++c) {
        large.columns[c].emplace_back(c,1);
        large.columns[c].emplace_back(c+1,257);
    }
    assert(rank(large)==28);
    assert(wiedemann_rank(large,root/"large")==28);
    // Reload the solver's rank handoff, rather than only our small rank cache.
    const auto result=(root/"large").string()+"_F32783_"+std::to_string(matrix_hash(large))+".result";
    gc_io::remove_all(result);
    assert(wiedemann_rank(large,root/"large")==28);
    Matrix parallel;parallel.rows=80;parallel.columns.resize(64);
    std::uint32_t random=17;
    for(auto& column:parallel.columns)
        for(unsigned row=0;row<80;++row) {
            random=random*1664525u+1013904223u;
            column.emplace_back(row,int(random%1001)-500);
        }
    assert(wiedemann_rank(parallel,root/"parallel")==rank(parallel));
    write_text(stdout,"Block Wiedemann matches exact ranks, including rectangular, empty and cached cases.\n");
}
