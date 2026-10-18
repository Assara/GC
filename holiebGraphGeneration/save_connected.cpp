#include "ConnectedGenerator.hpp"
#include "GraphFiles.hpp"
#include "IO/Text.hpp"
#include <chrono>
#include <cstdio>

int main(int argc,char** argv) {
    if(argc<2) {
        std::fputs("usage: holieb_save_connected DIRECTORY [THREADS]\n",stderr);return 1;
    }
    const std::filesystem::path directory=argv[1];
    gc_io::create_directories(directory);
    const int threads=argc>2 ? std::atoi(argv[2]):8;
    if(threads<1) return 1;
    const auto start=std::chrono::steady_clock::now();
    holieb_generation::generate_connected<HOLIEB_V,HOLIEB_E,HOLIEB_OUT,HOLIEB_IN>([&](const auto& graphs) {
        using G=typename std::remove_cvref_t<decltype(graphs)>::value_type;
        const auto path=directory/("O"+std::to_string(G::N_OUT_HAIR_)+"_I"+std::to_string(G::N_IN_HAIR_)
            +"_E"+std::to_string(G::N_EDGES_)+".bin");
        holieb_generation::write_graph_set(path,graphs);
        if constexpr(G::N_EDGES_==HOLIEB_E) {
            std::vector<G> canonical(graphs.size());
            std::vector<unsigned char> nonzero(graphs.size());
            #pragma omp parallel for num_threads(threads) schedule(dynamic,64)
            for(std::size_t i=0;i<graphs.size();++i) {
                const auto term=G::canonized(typename G::Basis(graphs[i],typename G::Field{1}));
                nonzero[i]=term.getCoefficient()!=typename G::Field{};
                canonical[i]=term.getValue();
            }
            std::vector<G> basis;basis.reserve(graphs.size());
            for(std::size_t i=0;i<graphs.size();++i) if(nonzero[i]) basis.push_back(canonical[i]);
            std::sort(basis.begin(),basis.end());
            basis.erase(std::unique(basis.begin(),basis.end()),basis.end());
            const auto basis_path=directory/(path.stem().string()+"_basis.bin");
            holieb_generation::write_graph_set(basis_path,basis);
            if(holieb_generation::read_graph_set<G>(basis_path)!=basis) std::abort();
            std::printf("basis V=%u E=%u outputs=%u inputs=%u unsigned_graphs=%zu sign_zero=%zu dimension=%zu payload_bytes=%zu\n",
                unsigned(G::N_VERTICES_),unsigned(G::N_EDGES_),unsigned(G::N_OUT_HAIR_),unsigned(G::N_IN_HAIR_),
                graphs.size(),std::count(nonzero.begin(),nonzero.end(),0),basis.size(),basis.size()*sizeof(G));
        }
        gc_io::text message;
        message.append("V=",G::N_VERTICES_," outputs=",G::N_OUT_HAIR_," inputs=",G::N_IN_HAIR_,
            " E=",G::N_EDGES_," graphs=",graphs.size()," elapsed_seconds=",
            std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(),'\n');
        const auto& bytes=message.str();std::fwrite(bytes.data(),1,bytes.size(),stdout);std::fflush(stdout);
    },threads);
}
