#include "IO/Filesystem.hpp"
#include "GraphGeneration/GraphFiles.hpp"
#include "graph.hpp"
#include "tests/ProcessChecks.hpp"
#include <cassert>
#include <iostream>
using G=Graph<4,6,0,0,0,1,fieldType>;
int main() {
    char directory[]="/tmp/gc-graph-bytes-XXXXXX";
    assert(::mkdtemp(directory));
    const auto stem=gc_io::join(directory,"graphs_L3_V4");
    G a;Int e=0;
    for(Int v=1;v<4;++v)for(Int u=0;u<v;++u)a.setEdge(e++,u,v);
    G b=a;std::reverse(b.half_edges.begin(),b.half_edges.end());
    {
        gc_io::output out(stem+".bin");
        GraphGeneration::write_half_edges(out,a.half_edges);
        GraphGeneration::write_half_edges(out,b.half_edges);out.close();
    }
    gc_io::input input(stem+".bin");assert(input.size()==24);
    assert(std::memcmp(input.contents().data(),a.half_edges.data(),12)==0);
    assert(std::memcmp(input.contents().data()+12,b.half_edges.data(),12)==0);
    int n=0;
    assert(GraphGeneration::read_graph_file<G>(stem+".bin",[&](const auto& g){assert(g.half_edges==(n++ ? b : a).half_edges);})==2);
    const auto bad=gc_io::join(directory,"bad.bin");
    {gc_io::output out(bad);out.put(0);out.close();}
    assert(test_support::fails([&]{GraphGeneration::read_graph_file<G>(bad,[](const auto&){});}));
    {gc_io::output out(bad);auto invalid=a;invalid.half_edges[0]=255;GraphGeneration::write_half_edges(out,invalid.half_edges);out.close();}
    assert(test_support::fails([&]{GraphGeneration::read_graph_file<G>(bad,[](const auto&){});}));
    {gc_io::output out(bad);out.close();}
    assert(GraphGeneration::read_graph_file<G>(bad,[](const auto&){assert(false);})==0);
    std::cout<<"Raw byte round-trip, preserved edge order/directions, truncation and endpoint checks passed\n";
}
