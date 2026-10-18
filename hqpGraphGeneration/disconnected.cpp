#include "DisconnectedGenerator.hpp"
#include "IO/Text.hpp"
#include <chrono>

int main() {
    const auto start = std::chrono::steady_clock::now();
    hqp_generation::generate_disconnected<HQP_VERTICES,HQP_TOTAL>([&](const auto& graphs) {
        using Graph = typename std::remove_cvref_t<decltype(graphs)>::value_type;
        std::size_t dimension = 0;
        #pragma omp parallel for num_threads(8) reduction(+:dimension) schedule(dynamic,32)
        for (std::size_t i = 0; i < graphs.size(); ++i)
            dimension += Graph::canonized_hair_invariant(
                typename Graph::Basis(graphs[i], typename Graph::Field{1})).getCoefficient()
                != typename Graph::Field{};
        gc_io::text line;
        line.append("V=", +Graph::N_VERTICES_, " IO=", +Graph::N_IO_,
                    " E=", +Graph::N_EDGES_, " graphs=", graphs.size(),
                    " dimension=", dimension, " elapsed_seconds=",
                    std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(), "\n");
        const auto& bytes = line.str();
        std::fwrite(bytes.data(), 1, bytes.size(), stdout);
        std::fflush(stdout);
    });
}
