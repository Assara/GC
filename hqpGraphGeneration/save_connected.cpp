#include "ConnectedGenerator.hpp"
#include "GraphFiles.hpp"
#include "IO/Text.hpp"
#include <chrono>
#include <sys/resource.h>

int main(int argc,char** argv) {
    if(argc!=2) return 1;
    const std::filesystem::path directory=argv[1];
    gc_io::create_directories(directory);
    const auto start=std::chrono::steady_clock::now();
    hqp_generation::generate_connected<HQP_VERTICES,HQP_TOTAL>([&](const auto& graphs) {
        using Graph=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        const auto path=directory/("IO"+std::to_string(Graph::N_IO_)+"_E"+std::to_string(Graph::N_EDGES_)+".bin");
        const auto before=std::chrono::steady_clock::now();
        hqp_generation::write_graph_set(path,graphs);
        const auto now=std::chrono::steady_clock::now();
        struct rusage usage{};getrusage(RUSAGE_SELF,&usage);
        gc_io::input saved(path);
        gc_io::text line;
        line.append("V=",+Graph::N_VERTICES_," half_edges=",Graph::SIZE,
                    " IO=",+Graph::N_IO_," E=",+Graph::N_EDGES_," graphs=",graphs.size(),
                    " file_bytes=",saved.size()," peak_rss_kib=",usage.ru_maxrss,
                    " write_seconds=",std::chrono::duration<double>(now-before).count(),
                    " elapsed_seconds=",std::chrono::duration<double>(now-start).count(),'\n');
        const auto& bytes=line.str();
        std::fwrite(bytes.data(),1,bytes.size(),stdout);std::fflush(stdout);
    });
}
