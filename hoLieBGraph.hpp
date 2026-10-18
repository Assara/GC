#pragma once
#include <algorithm>
#include <array>
#include "types.hpp"
#include "IO/Serialization.hpp"
#include "VectorSpace/LinComb.hpp"
#include "hoLieBGraphStandardizer.hpp"

// Same template order as Graph. Zero-based vertices. Directed edges retain
// their input/output endpoints; canonicalization never reverses them.
template<Int N_VERTICES, Int N_EDGES, Int N_OUT_HAIR, Int N_IN_HAIR,
         signedInt c, signedInt d, typename FieldType>
class hoLieBGraph {
public:
    static constexpr Int N_VERTICES_=N_VERTICES, N_EDGES_=N_EDGES;
    static constexpr Int N_OUT_HAIR_=N_OUT_HAIR, N_IN_HAIR_=N_IN_HAIR;
    static constexpr signedInt C_=c, D_=d;
    static constexpr std::size_t N_HAIR=std::size_t{N_OUT_HAIR}+N_IN_HAIR;
    static constexpr std::size_t SIZE=N_HAIR+2*std::size_t{N_EDGES};
    static constexpr int SWAP_EDGE_SIGN=((c%2!=0)!=(d%2!=0)) ? -1:1;
    static constexpr int SWAP_VERTICES_SIGN=-SWAP_EDGE_SIGN;
    using Field=FieldType;
    using Array=std::array<Int,SIZE>;
    using Basis=BasisElement<hoLieBGraph,Field>;
    using SplitGraph=hoLieBGraph<N_VERTICES+1,N_EDGES+1,N_OUT_HAIR,N_IN_HAIR,c,d,Field>;
    using SplitLinComb=VectorSpace::LinComb<SplitGraph,Field>;
    template<class K> using RebindField=hoLieBGraph<N_VERTICES,N_EDGES,N_OUT_HAIR,N_IN_HAIR,c,d,K>;

    // Outputs, then inputs, then internal (target,source) pairs.
    Array half_edges{};
    constexpr hoLieBGraph()=default;
    constexpr explicit hoLieBGraph(const Array& a):half_edges(a) {}
    constexpr bool operator==(const hoLieBGraph&) const=default;
    constexpr bool operator<(const hoLieBGraph& b) const { return half_edges<b.half_edges; }
    constexpr int compare(const hoLieBGraph& b) const {
        for(std::size_t i=0;i<SIZE;++i)
            if(half_edges[i]!=b.half_edges[i]) return int(half_edges[i])-int(b.half_edges[i]);
        return 0;
    }
    static constexpr std::size_t half_edge_direction(std::size_t i) {
        return i<N_HAIR ? (i<N_OUT_HAIR ? 1:0) : (i-N_HAIR)%2;
    }
    void sort_hairs() {
        std::sort(half_edges.begin(),half_edges.begin()+N_OUT_HAIR);
        std::sort(half_edges.begin()+N_OUT_HAIR,half_edges.begin()+N_HAIR);
    }
    int sortEdges() {
        int sign=1;
        for(std::size_t e=1;e<N_EDGES;++e) {
            const auto a=half_edges[N_HAIR+2*e], b=half_edges[N_HAIR+2*e+1];
            auto j=e;
            while(j) {
                const auto p=N_HAIR+2*(j-1);
                if(half_edges[p]<a || (half_edges[p]==a && half_edges[p+1]<=b)) break;
                half_edges[p+2]=half_edges[p];half_edges[p+3]=half_edges[p+1];--j;
                if constexpr(SWAP_EDGE_SIGN==-1) sign=-sign;
            }
            half_edges[N_HAIR+2*j]=a;half_edges[N_HAIR+2*j+1]=b;
        }
        return sign;
    }
    static Basis canonized(const Basis& b) { return hoLieBGraphStandardizer<hoLieBGraph>{}.standardize4(b); }
    static Basis canonized_labeled(const Basis& b) { return hoLieBGraphStandardizer<hoLieBGraph,false>{}.standardize4(b); }
    static Basis canonized_hair_invariant(const Basis& b) { return canonized(b); }

    auto valences() const {
        std::array<std::array<std::size_t,2>,N_VERTICES> count{};
        for(std::size_t i=0;i<SIZE;++i) ++count[half_edges[i]][half_edge_direction(i)];
        return count;
    }
    bool has_source_or_sink() const {
        for(const auto& x:valences()) if(!x[0] || !x[1]) return true;
        return false;
    }
    bool admissible() const {
        for(const auto& x:valences()) if(!x[0] || !x[1] || x[0]+x[1]<3) return false;
        return true;
    }
    bool has_tadpole() const {
        for(std::size_t i=N_HAIR;i<SIZE;i+=2) if(half_edges[i]==half_edges[i+1]) return true;
        return false;
    }
    bool connected() const {
        if constexpr(!N_VERTICES) return false;
        std::array<bool,N_VERTICES> reached{};reached[0]=true;
        for(std::size_t pass=0;pass<N_VERTICES;++pass)
            for(std::size_t i=N_HAIR;i<SIZE;i+=2) {
                const auto a=half_edges[i],b=half_edges[i+1];
                if(reached[a] || reached[b]) reached[a]=reached[b]=true;
            }
        return std::all_of(reached.begin(),reached.end(),[](bool b){return b;});
    }

    void split_vertex(Int v,SplitLinComb& result,Field coefficient=Field{1}) const {
        if(coefficient==Field{}) return;
        std::array<std::size_t,SIZE> incoming{},outgoing{};
        std::size_t ni=0,no=0;
        for(std::size_t i=0;i<SIZE;++i) if(half_edges[i]==v) {
            if(half_edge_direction(i)==0) incoming[ni++]=i;else outgoing[no++]=i;
        }
        if(!ni || !no || ni+no<4) return;
        SplitGraph child;
        std::copy(half_edges.begin(),half_edges.end(),child.half_edges.begin());
        child.half_edges[SIZE]=v;child.half_edges[SIZE+1]=N_VERTICES;
        std::array<bool,SIZE> move_in{},move_out{};
        // Source N needs an original input; target v needs an original output.
        // Both children must have at least two old flags plus the new edge.
        for(std::size_t a=1;a<=ni;++a) for(std::size_t b=0;b<no;++b) {
            if(a+b<2 || ni+no-a-b<2) continue;
            std::fill_n(move_in.begin(),ni,false);std::fill_n(move_in.begin(),a,true);
            do {
                for(std::size_t i=0;i<ni;++i) child.half_edges[incoming[i]]=move_in[i] ? N_VERTICES:v;
                std::fill_n(move_out.begin(),no,false);std::fill_n(move_out.begin(),b,true);
                do {
                    for(std::size_t i=0;i<no;++i) child.half_edges[outgoing[i]]=move_out[i] ? N_VERTICES:v;
                    result.append_in_basis_order(child,coefficient);
                } while(std::prev_permutation(move_out.begin(),move_out.begin()+no));
            } while(std::prev_permutation(move_in.begin(),move_in.begin()+ni));
        }
    }
    SplitLinComb unsorted_splits(Field coefficient=Field{1}) const {
        SplitLinComb result;
        for(Int v=0;v<N_VERTICES;++v) split_vertex(v,result,coefficient);
        return result;
    }
    SplitLinComb split_vertex_differential(Field coefficient=Field{1}) const {
        auto result=unsorted_splits(coefficient);result.standardize_and_sort();return result;
    }

    // Glue selected input/output hairs. Reject a tadpole before forming a child.
    template<class Visit> bool glue_hairs(std::size_t input,std::size_t output,Visit&& visit) const
        requires(N_IN_HAIR>0 && N_OUT_HAIR>0) {
        const auto target=half_edges[N_OUT_HAIR+input], source=half_edges[output];
        if(target==source) return false;
        using Child=hoLieBGraph<N_VERTICES,N_EDGES+1,N_OUT_HAIR-1,N_IN_HAIR-1,c,d,Field>;
        Child child;std::size_t k=0;
        for(std::size_t i=0;i<N_OUT_HAIR;++i) if(i!=output) child.half_edges[k++]=half_edges[i];
        for(std::size_t i=0;i<N_IN_HAIR;++i) if(i!=input) child.half_edges[k++]=half_edges[N_OUT_HAIR+i];
        std::copy(half_edges.begin()+N_HAIR,half_edges.end(),child.half_edges.begin()+k);
        child.half_edges[Child::SIZE-2]=target;child.half_edges[Child::SIZE-1]=source;
        visit(child);return true;
    }

    template<class Stream> static void serialize_header(Stream& io) {
        gc_io::header(io,"hoLieBGraph",{1,N_VERTICES,N_EDGES,N_OUT_HAIR,N_IN_HAIR,
            std::uint64_t(c),std::uint64_t(d),sizeof(Int)});
    }
    void serialize_raw(gc_io::output& out) const { out.write(reinterpret_cast<const char*>(half_edges.data()),sizeof(half_edges)); }
    static hoLieBGraph deserialize_raw(gc_io::input& in) {
        hoLieBGraph graph;gc_io::read_bytes(in,graph.half_edges.data(),sizeof(half_edges));return graph;
    }
};
