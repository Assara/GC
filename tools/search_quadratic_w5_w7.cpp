#include <chrono>
#include <cstdio>
#include <filesystem>
#include <string_view>
#include <omp.h>
#include "LinearProbeSet.hpp"
#include "IO/Filesystem.hpp"
#include "coalgebra_search.hpp"
#include "examplegraphs.hpp"

namespace {
using W5 = OddGCdegZero<6>;
using W7 = OddGCdegZero<8>;
using Search = OddGCdegZero<13>;
using SearchGraph = Search::GraphType;
using Wedge = DegreeZeroGraphWedge<48, 2>;
using Clock = std::chrono::steady_clock;

template<class T> void save(const std::filesystem::path& path, const T& value) {
    gc_io::output out(path);
    gc_io::serialize(out, value);
}
template<class T> T load(const std::filesystem::path& path) {
    gc_io::input in(path);
    return gc_io::deserialize<T>(in);
}
template<class G> void check_quadratic_cycle(G& cycle) {
    if(cycle.data().size()==0 || cycle.d_contraction().data().size()!=0) std::abort();
    for(const auto& term:cycle.data())
        if(!coalgebra_utils::detail::is_three_four_valent(term.getValue())) std::abort();
}
std::vector<SearchGraph> ordered(const linear_probe_set<SearchGraph>& set) {
    std::vector<SearchGraph> result;
    result.reserve(set.size());
    for(std::size_t i=0;i<set.capacity();++i)
        if(!set.data()[i].empty()) result.push_back(set.data()[i]);
    std::sort(result.begin(),result.end());
    return result;
}
void save_support(const std::filesystem::path& path,const std::vector<SearchGraph>& graphs) {
    Search::L basis;
    for(const auto& graph:graphs) basis.append_in_basis_order(graph,fieldType{1});
    save(path,basis);
}
void import_native(const std::filesystem::path& path,const std::filesystem::path& destination) {
    // geng -n: native 32-bit vertex count and one 32-bit adjacency word
    // per vertex (n=13). This is only an import; saved graphs use LinComb bytes.
    gc_io::input in(path);
    constexpr std::size_t record_bytes=14*sizeof(std::uint32_t);
    if(!in || in.size()%record_bytes) std::abort();
    const auto bytes=in.contents();
    const auto count=bytes.size()/record_bytes;
    std::vector<SearchGraph> canonical(count);
    std::size_t sign_zero=0;
    for(std::size_t first=0;first<count;first+=10000) {
        const auto end=std::min(count,first+10000);
        #pragma omp parallel for num_threads(8) reduction(+:sign_zero)
        for(std::size_t i=first;i<end;++i) {
            std::array<std::uint32_t,14> record;
            std::memcpy(record.data(),bytes.data()+i*record_bytes,record_bytes);
            if(record[0]!=13) std::abort();
            SearchGraph graph;
            unsigned edge=0;
            for(unsigned u=0;u<13;++u) {
                if(record[u+1]&((std::uint32_t{1}<<19)-1)) std::abort();
                if(record[u+1]&(std::uint32_t{1}<<(31-u))) std::abort();
                for(unsigned v=u+1;v<13;++v) {
                    const bool uv=record[u+1]&(std::uint32_t{1}<<(31-v));
                    const bool vu=record[v+1]&(std::uint32_t{1}<<(31-u));
                    if(uv!=vu) std::abort();
                    if(uv) {if(edge==24)std::abort();graph.setEdge(edge++,u,v);}
                }
            }
            if(edge!=24 || !coalgebra_utils::detail::is_three_four_valent(graph)) std::abort();
            SearchGraph::Basis term(graph,fieldType{1});
            auto result=SearchGraph::canonized(term);
            if(result.getCoefficient()==fieldType{}) ++sign_zero;
            else canonical[i]=result.getValue();
        }
        std::printf("import processed=%zu/%zu sign_zero=%zu\n",end,count,sign_zero);std::fflush(stdout);
    }
    std::erase_if(canonical,[](const auto& graph){return graph.empty();});
    std::sort(canonical.begin(),canonical.end());
    if(std::adjacent_find(canonical.begin(),canonical.end())!=canonical.end()) std::abort();
    save_support(destination,canonical);
    std::printf("full_basis input=%zu sign_zero=%zu dimension=%zu path=%s\n",count,sign_zero,canonical.size(),destination.c_str());
}
template<class A,class B>
void insertions(const A& outer,const B& inner,linear_probe_set<SearchGraph>& support) {
    for(const auto& a:outer.data()) for(const auto& b:inner.data()) {
        for(Int v=0;v<A::GraphType::N_VERTICES_;++v) {
            auto raw=coalgebra_utils::gra_insert_low_valent_vertex_raw(a.getValue(),v,b.getValue());
            for(auto term:raw) {
                auto canonical=SearchGraph::canonized(term);
                if(canonical.getCoefficient()!=fieldType{}) support.insert(canonical.getValue());
            }
        }
        std::printf("insertion_pair support=%zu\n",support.size());std::fflush(stdout);
    }
}
void expand(const std::vector<SearchGraph>& graphs,linear_probe_set<SearchGraph>& support) {
    // Process each contraction target once. All original candidates are retained.
    linear_probe_set<Search::ContGraphType> targets;
    for(const auto& graph:graphs) {
        auto differential=Search(graph,AssumeBasisOrderTag{}).d_contraction();
        for(const auto& term:differential.data()) targets.insert(term.getValue());
    }
    std::printf("expansion contraction_targets=%zu\n",targets.size());std::fflush(stdout);
    std::size_t processed=0;
    const auto start=Clock::now();
    for(std::size_t i=0;i<targets.capacity();++i) {
        const auto& graph=targets.data()[i];
        if(graph.empty()) continue;
        for(Int v=0;v<Search::ContGraphType::N_VERTICES_;++v) {
            Search::ContGC::SplitL raw;
            graph.split_vertex_even(v,graph.adjacent(v),raw,fieldType{1});
            for(auto term:raw) {
                if(!coalgebra_utils::detail::is_three_four_valent(term.getValue())) continue;
                auto canonical=SearchGraph::canonized(term);
                if(canonical.getCoefficient()!=fieldType{}) support.insert(canonical.getValue());
            }
        }
        if(++processed%50==0 || processed==targets.size()) {
            std::printf("expansion processed=%zu/%zu support=%zu seconds=%.3f\n",processed,targets.size(),support.size(),
                std::chrono::duration<double>(Clock::now()-start).count());
            std::fflush(stdout);
        }
    }
}
}

int main(int argc,char** argv) {
    if(argc<3 || (std::string_view(argv[1])!="prepare" && std::string_view(argv[1])!="solve"
            && std::string_view(argv[1])!="import-native" && std::string_view(argv[1])!="solve-full")) {
        std::fprintf(stderr,"usage: %s prepare|solve DIRECTORY [expansion_rounds=0]\n"
            "       %s import-native DIRECTORY GENG_NATIVE_FILE\n"
            "       %s solve-full DIRECTORY\n",argv[0],argv[0],argv[0]);return 1;
    }
    omp_set_dynamic(0);omp_set_num_threads(8);
    const std::filesystem::path directory=argv[2];
    gc_io::create_directories(directory);
    if(std::string_view(argv[1])=="import-native") {
        if(argc!=4) return 1;
        import_native(argv[3],directory/"support_full.lincomb");return 0;
    }
    const bool full=std::string_view(argv[1])=="solve-full";
    const auto rounds=argc>3 ? gc_io::number<unsigned>(argv[3]) : 0;
    std::vector<bool> l{false},ll{false,false},lr{false,true};
    W5 q5(V_graph<5>(l));q5.scalar_multiply(fieldType{2});
    W7 q7(V_graph<7>(ll));q7+=W7(V_graph<7>(lr));q7.scalar_multiply(fieldType{2});
    q5.standardize_all();q5.sort_elements();q7.standardize_all();q7.sort_elements();
    check_quadratic_cycle(q5);check_quadratic_cycle(q7);
    const auto target=coalgebra_search::wedge_target<W5,W7,Wedge>(q5,q7);
    if(target.size()==0) std::abort();
    std::printf("field=%u loop=12 vertices=13 edges=24 Q5_terms=%zu Q7_terms=%zu target_terms=%zu\n",
        unsigned(fieldType::characteristic()),q5.data().size(),q7.data().size(),target.size());std::fflush(stdout);
    const auto support_path=directory/(full ? "support_full.lincomb" : "support_round"+std::to_string(rounds)+".lincomb");
    if(std::string_view(argv[1])=="prepare") {
        save(directory/"Q5.lincomb",q5);save(directory/"Q7.lincomb",q7);
        linear_probe_set<SearchGraph> support;
        insertions(q5,q7,support);insertions(q7,q5,support);
        auto graphs=ordered(support);
        save_support(directory/"support_round0.lincomb",graphs);
        for(unsigned round=1;round<=rounds;++round) {
            expand(graphs,support);graphs=ordered(support);
            save_support(directory/("support_round"+std::to_string(round)+".lincomb"),graphs);
        }
        auto restored=load<Search::L>(support_path);
        if(restored.size()!=graphs.size()) std::abort();
        for(std::size_t i=0;i<graphs.size();++i)
            if(!(restored.raw_elements()[i].getValue()==graphs[i]) || restored.raw_elements()[i].getCoefficient()!=fieldType{1}) std::abort();
        std::printf("prepared support=%zu path=%s roundtrip=verified\n",graphs.size(),support_path.c_str());
        return 0;
    }
    const auto basis=load<Search::L>(support_path);
    std::vector<SearchGraph> graphs;graphs.reserve(basis.size());
    for(const auto& term:basis) {
        if(!coalgebra_utils::detail::is_three_four_valent(term.getValue())) std::abort();
        graphs.push_back(term.getValue());
    }
    std::printf("search support=%zu exact_target=Q5_wedge_Q7\n",graphs.size());std::fflush(stdout);
    auto solution=coalgebra_search::find_cobracket_lift_in_support<Search>(graphs,q5,q7,true);
    if(!solution) {
        std::puts("No verified solution returned for this support; this is not an impossibility certificate.");return 2;
    }
    check_quadratic_cycle(*solution);
    save(directory/(full ? "class_full.lincomb" : "class_round"+std::to_string(rounds)+".lincomb"),*solution);
    std::printf("verified dC=0 DeltaC=Q5_wedge_Q7 class_terms=%zu\n",solution->data().size());
}
