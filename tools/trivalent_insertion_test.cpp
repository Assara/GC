#include "coalgebra_utils.hpp"
#include "examplegraphs.hpp"
#include "IO/Error.hpp"
#include <iostream>

template<Int N>
void check(std::size_t expected) {
    const auto outer=wheel_graph<N>();
    const auto inner=loop_graph<5>();
    const auto all=coalgebra_utils::gra_insert_vertex_unrestricted_raw(outer,0,inner,fieldType{7});
    const auto pruned=coalgebra_utils::gra_insert_vertex_unrestricted_raw(outer,0,inner,fieldType{7},3);
    auto actual=pruned.begin();
    std::size_t count=0;
    for(const auto& term:all) {
        bool valid=true;
        for(auto d:term.getValue().valence_array()) if(d<3) valid=false;
        if(!valid)continue;
        if(actual==pruned.end() || actual->getValue()!=term.getValue()
            || actual->getCoefficient()!=term.getCoefficient())
            gc_io::fail("pruned insertion differs from exhaustive post-filtering");
        ++actual;++count;
    }
    if(actual!=pruned.end() || count!=expected)gc_io::fail("incorrect surjection count");
    const auto reverse=coalgebra_utils::gra_insert_vertex_trivalent(inner,0,outer);
    if(reverse.size())gc_io::fail("reverse insertion retained bivalent vertices");
}
int main() {
    check<4>(0);
    check<5>(120);
    check<6>(1800);
    std::cout << "Trivalent insertion: exhaustive agreement for valences 4, 5, 6; reverse insertions empty\n";
}
