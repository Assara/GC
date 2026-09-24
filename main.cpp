#include "IO/Text.hpp"
#include "IO/Filesystem.hpp"
#include "IO/File.hpp"
#include <filesystem>
#include <iostream>
#include "graph.hpp"
#include "GC.hpp"
#include "examplegraphs.hpp"

#define GC_CONTRACTION_PLAYGROUND_NO_MAIN
#include "GC_contraction_playground.cpp"

int main() {
    using WheelGC = OddGCdegZero<20>;
    constexpr const char* kOutputPath = "/home/assar/Projects/GC/output/classes/W19_class.txt";

    WheelGC start(wheel_graph<19>());
    auto rep = try_find_quadratic_contraction_representative_via_min_triangle_split_solver(start);
    if (!rep.has_value()) {
        std::cout << "no solution" << std::endl;
        return 1;
    }

    auto gamma = *rep;
    gamma.standardize_all();
    gamma.sort_elements();

    gc_io::create_directories("/home/assar/Projects/GC/output/classes");
    gc_io::output out(kOutputPath);
    if (!out) {
        std::cerr << "failed to open output file: " << kOutputPath << std::endl;
        return 1;
    }

    out.append("graph_size: (20,38)\n");
    out.append("field_type: ", fieldType::name(), "\n");
    out.append("number_of_graphs: ", gamma.size(), "\n");
    for (const auto& be : gamma.data()) {
        out.append(be.getCoefficient(), "; ");
        for (Int e = 0; e < WheelGC::GraphType::N_EDGES_; ++e) {
            auto edge = be.getValue().getEdge(e);
            out.append("(", +edge.first, ",", +edge.second, ")");
            if (e + 1 < WheelGC::GraphType::N_EDGES_) {
                out.append(", ");
            }
        }
        out.append("\n");
    }
    out.close();

    std::cout << "saved class to " << kOutputPath << std::endl;
    std::cout << "representative size = " << gamma.size() << std::endl;

    auto d_final = gamma.d_contraction();
    std::cout << "d_contraction size = " << d_final.size() << std::endl;
    return 0;
}
