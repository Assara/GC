#pragma once
#include <cstdlib>
#include <vector>
#include "packed_recurrence.hpp"

namespace VectorSpace::block_wiedemann_detail {
// A checkpoint is taken between complete Horner steps. Scratch is disposable.
template<Field K>
struct reconstruction_state {
    std::size_t rows, columns, degree, remaining;
    std::vector<K> accumulator;
    reconstruction_state(std::size_t rows,std::size_t columns,std::size_t degree)
        :rows(rows),columns(columns),degree(degree),remaining(degree),
         accumulator(recurrence_product(rows,columns)) {}
    template<class Stream>
    static void serialize_header(Stream& io) {
        gc_io::header(io,"reconstruction_state",{1});
        K::serialize_header(io);
    }
    void serialize_raw(gc_io::output& out) const {
        gc_io::write_word(out,rows);gc_io::write_word(out,columns);gc_io::write_word(out,degree);gc_io::write_word(out,remaining);
        gc_io::write_block<K>(out,"accumulated-vectors",accumulator,rows,columns);
    }
    void deserialize_raw(gc_io::input& in) {
        gc_io::expect_word(in,rows);gc_io::expect_word(in,columns);gc_io::expect_word(in,degree);remaining=gc_io::read_word(in);
        if(remaining>degree)std::abort();
        gc_io::read_block<K>(in,"accumulated-vectors",accumulator,rows,columns);
    }
};
}
