#include "graph.hpp"
#include "GC.hpp"
#include "IO/Filesystem.hpp"
#include "tests/ProcessChecks.hpp"
#include <cassert>
#include <iostream>

using G=Graph<4,6,0,0,0,1,Z32783>;
using B=BasisElement<G,Z32783>;
using L=VectorSpace::LinComb<G,Z32783>;
using C=GC<4,6,0,0,0,1>;
static_assert(gc_io::Serializable<G> && gc_io::Deserializable<G>);
static_assert(gc_io::Serializable<B> && gc_io::Deserializable<B>);
static_assert(gc_io::Serializable<L> && gc_io::Deserializable<L>);
static_assert(gc_io::Serializable<C> && gc_io::Deserializable<C>);
static_assert(!gc_io::Serializable<BasisElement<int,int>>);
static_assert(!gc_io::Deserializable<VectorSpace::LinComb<int,int>>);
static_assert(!gc_io::Serializable<Graph<4,6,0,0,0,1,int>>);

template<class T> T roundtrip(const std::string& path,const T& value) {
    {gc_io::output out(path);gc_io::serialize(out,value);}
    gc_io::input in(path);auto restored=gc_io::deserialize<T>(in);
    assert(in.peek()==-1);return restored;
}
void same(const L& a,const L& b) {
    assert(a.size()==b.size());
    for(std::size_t i=0;i<a.size();++i) {
        assert(a.raw_elements()[i].getValue().half_edges==b.raw_elements()[i].getValue().half_edges);
        assert(a.raw_elements()[i].getCoefficient()==b.raw_elements()[i].getCoefficient());
    }
}
int main() {
    char directory[]="/tmp/gc-serialization-test-XXXXXX";
    assert(::mkdtemp(directory));
    const auto path=gc_io::join(directory,"object.bin");
    const auto reject=gc_io::join(directory,"reject.bin");
    G graph(std::array<Int,12>{0,1,0,2,0,3,1,2,1,3,2,3});
    G reordered=graph;
    std::swap(reordered.half_edges[0],reordered.half_edges[1]);
    std::swap(reordered.half_edges[2],reordered.half_edges[10]);
    std::swap(reordered.half_edges[3],reordered.half_edges[11]);
    assert(roundtrip(path,reordered).half_edges==reordered.half_edges);
    using Hairy=Graph<3,2,1,1,-1,0,Z32783>;
    Hairy hairy(std::array<Int,6>{2,0,0,1,1,2});
    assert(roundtrip(path,hairy).half_edges==hairy.half_edges);
    {gc_io::output out(path);reordered.serialize_raw(out);}
    {gc_io::input in(path);assert(in.size()==12);
     assert(in.contents()==std::string_view(reinterpret_cast<const char*>(reordered.half_edges.data()),12));}
    const auto field_test=[&]<class K>() {
        static_assert(gc_io::Serializable<K> && gc_io::Deserializable<K>);
        for(auto v:{std::uint64_t(0),std::uint64_t(1),std::uint64_t(K::characteristic()-1)}) {
            K value(v);assert(roundtrip(path,value)==value);
        }
        {gc_io::output out(reject);K::serialize_header(out);
         typename K::serialized_value_type invalid=K::characteristic();
         out.write(reinterpret_cast<const char*>(&invalid),sizeof(invalid));}
        assert(test_support::fails([&]{gc_io::input in(reject);gc_io::deserialize<K>(in);},"residue"));
    };
    field_test.operator()<Z32783>();field_test.operator()<Z2179564669>();
    field_test.operator()<Z2305843009213693951>();field_test.operator()<Z34821139123>();
    field_test.operator()<Z4294967291>();
    B term(reordered,Z32783(-3));auto restored=roundtrip(path,term);
    assert(restored.total_equality(term));
    std::vector<B> elements{B(reordered,7),B(graph,0),B(reordered,13),B(graph,-1)};
    L combination(std::move(elements),AssumeBasisOrderTag{});
    same(combination,roundtrip(path,combination));
    same(L{},roundtrip(path,L{}));
    auto gc_terms=combination;C gc(gc_terms);
    same(gc.data(),roundtrip(path,gc).data());
    // GC and LinComb are byte-for-byte interchangeable on disk.
    {gc_io::input in(path);same(combination,gc_io::deserialize<L>(in));assert(in.peek()==-1);}
    {gc_io::output out(reject);gc_io::serialize(out,combination);}
    {gc_io::input a(path),b(reject);assert(a.contents()==b.contents());}
    {gc_io::input in(reject);same(combination,gc_io::deserialize<C>(in).data());assert(in.peek()==-1);}
    // Both serialization operations remain optional for ordinary algebra.
    VectorSpace::LinComb<int,int> plain(3,AssumeBasisOrderTag{},2);
    plain+=plain;assert(plain.size()==1 && plain.raw_elements()[0].getCoefficient()==4);
    // Headers are rejected before any raw payload is required.
    {gc_io::output out(reject);G::serialize_header(out);}
    assert(test_support::fails([&]{gc_io::input in(reject);
        gc_io::deserialize<Graph<4,6,0,0,1,1,Z32783>>(in);},"mismatch"));
    assert(test_support::fails([&]{gc_io::input in(reject);
        gc_io::deserialize<Graph<5,6,0,0,0,1,Z32783>>(in);},"mismatch"));
    assert(test_support::fails([&]{gc_io::input in(reject);
        gc_io::deserialize<Graph<4,6,0,0,0,1,Z4294967291>>(in);},"mismatch"));
    assert(test_support::fails([&]{gc_io::input in(reject);gc_io::deserialize<B>(in);},"mismatch"));
    for(auto encoding: {std::array<std::uint64_t,2>{8,gc_io::native_byte_order},
                        std::array<std::uint64_t,2>{4,1-gc_io::native_byte_order}}) {
        {gc_io::output out(reject);
         gc_io::write_header(out,"Z32783",{1,32783,encoding[0],encoding[1]});}
        assert(test_support::fails([&]{gc_io::input in(reject);gc_io::deserialize<Z32783>(in);},"mismatch"));
    }
    {auto invalid=graph;invalid.half_edges[0]=255;
     gc_io::output out(reject);gc_io::serialize(out,invalid);}
    assert(test_support::fails([&]{gc_io::input in(reject);gc_io::deserialize<G>(in);},"endpoint"));
    {gc_io::output out(reject);gc_io::write_header(out,"LinComb",{2,8});}
    assert(test_support::fails([&]{gc_io::input in(reject);gc_io::deserialize<L>(in);},"mismatch"));
    {gc_io::output out(reject);L::serialize_header(out);gc_io::write_word(out,UINT64_MAX);}
    assert(test_support::fails([&]{gc_io::input in(reject);gc_io::deserialize<L>(in);},"too large"));
    roundtrip(path,gc);
    std::string bytes;
    {gc_io::input in(path);bytes=in.contents();}
    for(auto length:{std::size_t(0),std::size_t(9),bytes.size()-1}) {
        {gc_io::output out(reject);out.write(bytes.data(),length);}
        assert(test_support::fails([&]{gc_io::input in(reject);gc_io::deserialize<C>(in);},"truncated"));
    }
    // No headers are repeated per term: the raw LC adds only a count and records.
    {gc_io::output out(reject);combination.serialize_raw(out);}
    {gc_io::input in(reject);assert(in.size()==8+combination.size()*(12+sizeof(Z32783::serialized_value_type)));}
    gc_io::remove_all(directory);
    std::cout<<"Graph, five fields, BasisElement, LinComb and GC round-trips; optional interfaces and invalid input rejection passed\n";
}
