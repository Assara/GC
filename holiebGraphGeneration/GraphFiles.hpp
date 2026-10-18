#pragma once
#include "hoLieBGraph.hpp"
#include "IO/Filesystem.hpp"
#include <vector>

namespace holieb_generation {
template<class Graph>
void write_graph_set(const std::filesystem::path& path,const std::vector<Graph>& graphs) {
    gc_io::output out(path.string()+".tmp");
    gc_io::header(out,"holieb-connected-tadpole-free-hair-orbits",{1});
    Graph::serialize_header(out);gc_io::write_word(out,graphs.size());
    out.write(reinterpret_cast<const char*>(graphs.data()),graphs.size()*sizeof(Graph));
    out.close();gc_io::rename(path.string()+".tmp",path);
}
template<class Graph>
auto read_graph_set(const std::filesystem::path& path) {
    gc_io::input in(path);
    gc_io::header(in,"holieb-connected-tadpole-free-hair-orbits",{1});
    Graph::serialize_header(in);
    const auto count=gc_io::read_word(in);
    if((in.size()-in.tellg())/sizeof(Graph)!=count || (in.size()-in.tellg())%sizeof(Graph)) std::abort();
    std::vector<Graph> graphs(count);
    gc_io::read_bytes(in,graphs.data(),graphs.size()*sizeof(Graph));return graphs;
}
}
