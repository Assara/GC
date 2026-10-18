// Lowest mixed arity of the one-sided tetrahedron connecting construction.
// Exact integer checks in the edge-ordered, symmetric-hair (c,d)=(0,1) model.
#include "hoLieBGraph.hpp"
#include "ConnectedGenerator.hpp"
#include "hqpGraphGeneration/Cohomology.hpp"
#include "IO/Filesystem.hpp"
#include <cstdio>
#include <numeric>

template<class G> using Sum=VectorSpace::LinComb<G,int>;
template<class G> auto differential(const Sum<G>& x) {
    typename G::SplitLinComb dx;
    for(const auto& term:x.raw_elements()) {
        const auto splits=term.getValue().unsorted_splits(term.getCoefficient());
        dx.append_scaled_without_sort(splits,1);
    }
    dx.standardize_and_sort();return dx;
}

int main(int argc,char** argv) {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    using OneSided=hoLieBGraph<4,6,1,0,0,1,int>;
    using Mixed=hoLieBGraph<5,7,1,1,0,1,int>;
    Sum<OneSided> x;
    for(unsigned directions=0;directions<64;++directions) {
        OneSided graph;unsigned edge=0;
        for(Int a=0;a<4;++a) for(Int b=a+1;b<4;++b,++edge) {
            graph.half_edges[1+2*edge]=(directions>>edge)&1 ? a:b;
            graph.half_edges[2+2*edge]=(directions>>edge)&1 ? b:a;
        }
        for(Int v=0;v<4;++v) {
            graph.half_edges[0]=v;
            if(graph.admissible()) x.append_in_basis_order(graph,1);
        }
    }
    x.standardize_and_sort();
    const auto dx=differential(x);
    std::printf("one_sided V=4 E=6 outputs=1 inputs=0 terms=%zu differential_terms=%zu\n",x.size(),dx.size());
    Sum<Mixed> z;
    for(const auto& term:x.raw_elements()) {
        const auto& parent=term.getValue();Mixed child;
        // Attach a (one external input, one external output) corolla to the output.
        child.half_edges[0]=4;child.half_edges[1]=4;
        std::copy(parent.half_edges.begin()+1,parent.half_edges.end(),child.half_edges.begin()+2);
        child.half_edges[14]=4;child.half_edges[15]=parent.half_edges[0];
        z.append_in_basis_order(child,term.getCoefficient());
    }
    z.standardize_and_sort();
    int divisor=0;
    for(const auto& term:z.raw_elements()) divisor=std::gcd(divisor,term.getCoefficient());
    if(divisor) {
        Sum<Mixed> primitive;
        for(const auto& term:z.raw_elements()) primitive.append_in_basis_order(term.getValue(),term.getCoefficient()/divisor);
        z=std::move(primitive);
    }
    const auto dz=differential(z);
    std::printf("mixed V=5 E=7 outputs=1 inputs=1 terms=%zu differential_terms=%zu\n",z.size(),dz.size());
    if(dx.size()!=0 || dz.size()!=0 || z.size()==0) return 1;

    const std::filesystem::path directory=argc>1 ? argv[1]:"results/holieb_tetrahedron_lift";
    gc_io::create_directories(directory);
    using Saved=Mixed::RebindField<Z32783>;
    VectorSpace::LinComb<Saved,Z32783> saved;
    gc_io::text readable;
    readable.append("# hoLieB c=0 d=1 V=5 E=7 outputs=1 inputs=1; integer coefficients\n",
        "# Layout: output vertex, input vertex, then (target,source) edges; zero-based vertices.\n");
    for(const auto& term:z.raw_elements()) {
        const auto& g=term.getValue();
        if(!g.admissible() || !g.connected() || g.has_tadpole()) return 2;
        saved.append_in_basis_order(Saved(g.half_edges),Z32783{term.getCoefficient()});
        readable.append(term.getCoefficient()," :");
        for(auto v:g.half_edges) readable.append(' ',int(v));
        readable.append('\n');
    }
    {gc_io::output out(directory/"cycle.lincomb");gc_io::serialize(out,saved);}
    {gc_io::input in(directory/"cycle.lincomb");if(gc_io::deserialize<decltype(saved)>(in)!=saved) return 3;}
    {gc_io::output out(directory/"cycle.txt");out.write(readable.str().data(),readable.str().size());}

    // Small finite-field membership check using the existing sparse rank routine.
    // Enumerate every possible tadpole-free parent, not just tetrahedral parents.
    using Parent=hoLieBGraph<4,6,1,1,0,1,int>;
    std::vector<Parent> parents;
    holieb_generation::generate_connected<4,6,1,1,0,1,int>([&](const auto& layer) {
        using G=typename std::remove_cvref_t<decltype(layer)>::value_type;
        if constexpr(std::same_as<G,Parent>) parents=layer;
    },1);
    std::printf("boundary_check parents_unsigned=%zu\n",parents.size());
    // Independent exhaustive parent enumeration. Odd edges kill repeated directed
    // edges, so choose six of the twelve possible tadpole-free directed edges.
    std::vector<Parent> exhaustive,generated;
    std::array<std::pair<Int,Int>,12> edges{};unsigned index=0;
    for(Int a=0;a<4;++a) for(Int b=0;b<4;++b) if(a!=b) edges[index++]={a,b};
    Parent candidate;
    const auto enumerate=[&](auto&& self,unsigned begin,unsigned used)->void {
        if(used==6) {
            for(Int out=0;out<4;++out) for(Int in=0;in<4;++in) {
                candidate.half_edges[0]=out;candidate.half_edges[1]=in;
                if(!candidate.admissible() || !candidate.connected()) continue;
                auto term=Parent::canonized(Parent::Basis(candidate,1));
                if(term.getCoefficient()) exhaustive.push_back(term.getValue());
            }
            return;
        }
        for(unsigned e=begin;e+6-used<=12;++e) {
            candidate.half_edges[2+2*used]=edges[e].first;
            candidate.half_edges[3+2*used]=edges[e].second;
            self(self,e+1,used+1);
        }
    };
    enumerate(enumerate,0,0);
    for(const auto& parent:parents) {
        const auto term=Parent::canonized(Parent::Basis(parent,1));
        if(term.getCoefficient()) generated.push_back(term.getValue());
    }
    const auto unique=[](auto& list) {
        std::sort(list.begin(),list.end());list.erase(std::unique(list.begin(),list.end()),list.end());
    };
    unique(exhaustive);unique(generated);
    if(exhaustive!=generated) return 4;
    std::printf("independent_parent_enumeration verified=%zu\n",exhaustive.size());
    std::vector<Sum<Mixed>> columns;
    std::vector<Mixed> rows;
    for(const auto& parent:parents) {
        if(!Parent::canonized(Parent::Basis(parent,1)).getCoefficient()) continue;
        columns.push_back(parent.split_vertex_differential());
        for(const auto& term:columns.back().raw_elements()) rows.push_back(term.getValue());
    }
    for(const auto& term:z.raw_elements()) rows.push_back(term.getValue());
    std::sort(rows.begin(),rows.end());rows.erase(std::unique(rows.begin(),rows.end()),rows.end());
    hqp_cohomology::Matrix matrix;matrix.rows=rows.size();
    const auto append=[&](const auto& column) {
        auto& target=matrix.columns.emplace_back();
        for(const auto& term:column.raw_elements())
            target.emplace_back(std::lower_bound(rows.begin(),rows.end(),term.getValue())-rows.begin(),term.getCoefficient());
    };
    for(const auto& column:columns) append(column);
    const auto rank=hqp_cohomology::rank(matrix);
    append(z);
    const auto augmented=hqp_cohomology::rank(matrix);
    std::printf("boundary_check F=32783 rows=%zu columns=%zu rank=%zu augmented_rank=%zu nonboundary=%d\n",
        rows.size(),columns.size(),rank,augmented,int(augmented>rank));
    gc_io::text report;
    report.append("integer_cycle=1\nindependent_parent_enumeration=1\nterms=",z.size(),"\nfield=32783\nrank=",rank,
        "\naugmented_rank=",augmented,"\nnonboundary=",int(augmented>rank),'\n');
    {gc_io::output out(directory/"verification.txt");out.write(report.str().data(),report.str().size());}
}
