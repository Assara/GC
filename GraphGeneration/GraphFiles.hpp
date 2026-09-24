#pragma once
#include "IO/File.hpp"
#include "types.hpp"
#include <cstring>
#include <span>

namespace GraphGeneration {

// Fixed-size records: exactly the half-edge array, without a header or padding.
// Dimensions come from the stage filename and its counts.tsv entry.
inline void write_half_edges(gc_io::output& out, std::span<const Int> endpoints) {
    static_assert(sizeof(Int)==1);
    out.write(reinterpret_cast<const char*>(endpoints.data()), endpoints.size());
}

template<class G, class Function>
std::size_t read_graph_file(const std::string& path, Function consume) {
    static_assert(sizeof(Int)==1 && G::N_HAIR==0);
    gc_io::input in(path);
    if(!in)gc_io::fail("cannot open graph file: "+path);
    std::size_t count=0;
    const auto emit=[&](const G& graph) {
        for(auto v:graph.half_edges)
            if(v>=G::N_VERTICES_)gc_io::fail("graph endpoint out of range: "+path);
        consume(graph);++count;
    };
    constexpr std::size_t bytes=2*G::N_EDGES_;
    static_assert(bytes>0 && bytes==G::SIZE);
    const auto data=in.contents();
    if(data.size()%bytes)gc_io::fail("truncated graph record: "+path);
    for(std::size_t offset=0;offset<data.size();offset+=bytes) {
        G graph;
        std::memcpy(graph.half_edges.data(),data.data()+offset,bytes);
        emit(graph);
    }
    return count;
}
}
