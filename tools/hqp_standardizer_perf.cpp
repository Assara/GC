#include "hqp_standardizer_samples.hpp"
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string_view>

template<class Graph>
bool has_parallel_edges(Graph graph) {
    graph.sortEdges();
    for (std::size_t i = Graph::N_HAIR + 2; i < Graph::SIZE; i += 2)
        if (graph.half_edges[i] == graph.half_edges[i - 2] &&
            graph.half_edges[i + 1] == graph.half_edges[i - 1]) return true;
    return false;
}

template<class Graph>
void measure(std::string_view name, const std::vector<typename Graph::Basis>& workload, int iterations) {
    using Clock = std::chrono::steady_clock;
    hqpGraphStandardizer<Graph> standardizer;
    // Warm up outside timing. Each iteration reads the same raw presentations.
    for (const auto& input : workload) {
        const auto result = standardizer.standardize4(input);
        asm volatile("" : : "g"(&result) : "memory");
    }
    for (int iteration = 0; iteration < iterations; ++iteration) {
        std::uint64_t checksum = 1469598103934665603ULL;
        std::size_t zero = 0;
        const auto start = Clock::now();
        for (const auto& input : workload) {
            const auto result = standardizer.standardize4(input);
            zero += result.getCoefficient() == typename Graph::Field{};
            // Zero representatives have no canonical byte representation.
            if (result.getCoefficient() == typename Graph::Field{}) continue;
            for (const auto value : result.getValue().half_edges) checksum = (checksum ^ value) * 1099511628211ULL;
            checksum = (checksum ^ (result.getCoefficient() == typename Graph::Field{1} ? 1u : 2u)) * 1099511628211ULL;
        }
        const auto seconds = std::chrono::duration<double>(Clock::now() - start).count();
        std::cout << name << '\t' << Graph::C_ << '\t' << Graph::D_ << '\t'
                  << iteration + 1 << '\t' << workload.size() << '\t' << zero << '\t'
                  << seconds << '\t' << seconds * 1e9 / workload.size() << '\t' << checksum << std::endl;
    }
}

template<Int V, Int IO, int d>
void run(std::string_view name, std::size_t count, int iterations, std::uint64_t seed,
         bool symmetric = false, bool allow_parallel = false) {
    using Graph = hqpGraph<IO,2*V,V,0,d,Z32783>;
    std::mt19937_64 rng(seed);
    std::vector<typename Graph::Basis> workload;
    workload.reserve(count);
    while (workload.size() < count) {
        const auto graph = hqp_samples::balanced<Graph>(rng, symmetric);
        if (!allow_parallel && has_parallel_edges(graph)) continue;
        workload.push_back(hqp_samples::relabel(graph, rng));
    }
    measure<Graph>(name, workload, iterations);
}

template<int d>
void run_splits(std::size_t count, int iterations, std::uint64_t seed) {
    using Parent = hqpGraph<2,18,6,0,d,Z32783>;
    using Graph = typename Parent::SplitGraph;
    std::mt19937_64 rng(seed);
    std::vector<typename Graph::Basis> workload;
    workload.reserve(count);
    while (workload.size() < count) {
        const auto parent = hqp_samples::balanced<Parent>(rng);
        if (has_parallel_edges(parent)) continue;
        const auto splits = parent.unsorted_splits();
        const auto stride = std::max<std::size_t>(1, splits.size() / 8);
        for (std::size_t i = 0; i < splits.size(); i += stride) {
            workload.push_back(splits.raw_elements()[i]);
            if (workload.size() == count) break;
        }
    }
    measure<Graph>("split_V7", workload, iterations);
}

int main(int argc, char** argv) {
    const auto count = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 1000;
    const auto iterations = argc > 2 ? std::atoi(argv[2]) : 3;
    const auto seed = argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 17;
    if (!count || iterations < 1) return 1;
    std::cout << "# seed=" << seed << " single-thread compiler=" << __VERSION__ << '\n';
    std::cout << "case\tc\td\titeration\tgraphs\tzero\tseconds\tns_per_graph\tchecksum\n" << std::setprecision(9);
    run<8,0,0>("random_V8",count,iterations,seed);
    run<8,0,1>("random_V8",count,iterations,seed);
    run<12,0,0>("random_V12",count,iterations,seed);
    run<12,0,1>("random_V12",count,iterations,seed);
    run<12,0,0>("multigraph_V12",count,iterations,seed,false,true);
    run<12,0,1>("multigraph_V12",count,iterations,seed,false,true);
    run<12,4,0>("hairy_V12",count,iterations,seed);
    run<12,4,1>("hairy_V12",count,iterations,seed);
    run<12,0,0>("symmetric_V12",count,iterations,seed,true);
    run<12,0,1>("symmetric_V12",count,iterations,seed,true);
    run_splits<0>(count,iterations,seed);
    run_splits<1>(count,iterations,seed);
}
