#include "ConnectedGenerator.hpp"
#include "GraphFiles.hpp"
#include <cassert>
#include <cstdio>

int main() {
    char directory[]="/tmp/hqp_graph_files_XXXXXX";
    const std::filesystem::path root=mkdtemp(directory);
    hqp_generation::generate_connected<3,6>([&](const auto& graphs) {
        using Graph=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        const auto path=root/(std::to_string(Graph::N_IO_)+".bin");
        hqp_generation::write_graph_set(path,graphs);
        assert(hqp_generation::read_graph_set<Graph>(path)==graphs);
        if(!graphs.empty()) {
            gc_io::output out(root/"single.bin");
            gc_io::serialize(out,graphs.front());out.close();
            gc_io::input in(root/"single.bin");
            assert(gc_io::deserialize<Graph>(in)==graphs.front());
        }
    });
    using Empty=hqpGraph<0,4,2,0,1,int>;
    hqp_generation::write_graph_set(root/"empty.bin",std::vector<Empty>{});
    assert(hqp_generation::read_graph_set<Empty>(root/"empty.bin").empty());
    using Zero=hqpGraph<2,0,1,0,1,int>;
    hqp_generation::write_graph_set(root/"zero.bin",std::vector<Zero>{Zero{}});
    assert(hqp_generation::read_graph_set<Zero>(root/"zero.bin")==std::vector<Zero>{Zero{}});
    std::puts("Graph files: all arities, individual graph, empty set and all-zero corolla round trips passed.");
}
