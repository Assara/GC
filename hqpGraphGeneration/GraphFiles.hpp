#pragma once

#include "hqpGraph.hpp"
#include "IO/Filesystem.hpp"
#include <vector>

namespace hqp_generation {
// One header, one count, then contiguous arrays of 8-bit vertex indices.
// The set is connected, independently hair-invariant, unsigned, and sorted.
template<class Graph>
void write_graph_set(const std::filesystem::path& path,const std::vector<Graph>& graphs) {
    gc_io::output out(path.string()+".tmp");
    gc_io::header(out,"hqp-connected-hair-orbits",{1});
    Graph::serialize_header(out);
    gc_io::write_word(out,graphs.size());
    if constexpr(sizeof(Graph)==sizeof(typename Graph::Array) && std::is_trivially_copyable_v<Graph>)
        out.write(reinterpret_cast<const char*>(graphs.data()),graphs.size()*sizeof(Graph));
    else
        for(const auto& graph:graphs) graph.serialize_raw(out);
    out.close();
    gc_io::rename(path.string()+".tmp",path);
}

template<class Graph>
std::vector<Graph> read_graph_set(const std::filesystem::path& path) {
    gc_io::input in(path);
    gc_io::header(in,"hqp-connected-hair-orbits",{1});
    Graph::serialize_header(in);
    const auto count=gc_io::read_word(in);
    if((in.size()-in.tellg())/sizeof(typename Graph::Array)!=count ||
       (in.size()-in.tellg())%sizeof(typename Graph::Array)) std::abort();
    std::vector<Graph> graphs(count);
    if constexpr(sizeof(Graph)==sizeof(typename Graph::Array) && std::is_trivially_copyable_v<Graph>)
        gc_io::read_bytes(in,graphs.data(),graphs.size()*sizeof(Graph));
    else
        for(auto& graph:graphs) graph=Graph::deserialize_raw(in);
    return graphs;
}
}
