#pragma once
#include <cstdlib>
#include "packed_recurrence.hpp"
namespace VectorSpace::block_wiedemann_detail {
template<Field K>
struct recurrence_sequence {
    packed_moments<K> moments;
    std::size_t training;
    template<class Stream>
    static void serialize_header(Stream& io) {
        gc_io::header(io,"recurrence_sequence",{1});
        packed_moments<K>::serialize_header(io);
    }
    // Also accepts borrowed moments so exporting a solver sequence needs no copy.
    static void serialize_raw(gc_io::output& out,const packed_moments<K>& moments,std::size_t training) {
        if(!training || training>moments.size())std::abort();
        gc_io::write_word(out,moments.block_size());gc_io::write_word(out,moments.size());
        gc_io::write_word(out,training);moments.serialize_raw(out);
    }
    void serialize_raw(gc_io::output& out) const { serialize_raw(out,moments,training); }
    static recurrence_sequence deserialize_raw(gc_io::input& in) {
        const auto b=gc_io::read_word(in),total=gc_io::read_word(in),training=gc_io::read_word(in);
        if(!b || !training || training>total)std::abort();
        recurrence_sequence result{packed_moments<K>(b,total),training};
        result.moments.deserialize_raw(in);return result;
    }
    static recurrence_sequence load(const std::filesystem::path& path) {
        gc_io::checkpoint_input in(path);
        auto result=gc_io::deserialize<recurrence_sequence>(in);in.finish();return result;
    }
};
template<Field K>
void save_recurrence_sequence(const std::filesystem::path& path,const packed_moments<K>& moments,std::size_t training) {
    gc_io::checkpoint_output out(path);
    recurrence_sequence<K>::serialize_header(out);
    recurrence_sequence<K>::serialize_raw(out,moments,training);out.finish();
}
}
