#include "OCGMapExperiment.hpp"
#include <bit>
#include <cassert>
#include <cstdio>
#include <filesystem>
#include <map>
#include <numeric>
#include <tuple>

// A cyclic, permutation-equivariant corolla experiment in the current OCG
// convention (c=0,d=1). F0 is the normalized sum of one open hair. F1 has
// one internal edge and three opens; substitutions use F0 at other vertices.
// No changes are made to the general OCG_Fn homotopy construction.
// The quadratic condition (F1 composed with F1)d=0 starts at six hairs.
// The linear identities already obstruct this ansatz at five hairs.

using F = fieldType;
using oc_experiment::parity;
using oc_experiment::uniform_F0;
template<Int H, Int V=1> using Tree = Graph<V,V-1,H,0,0,1,F>;
template<Int H> using Local = OCGC<Tree<H,2>>;

// Hairs are even and labeled. A permutation acts on the odd open flags
// with its exterior sign; graph standardization supplies the other signs.
template<class G>
OCGC<G> hair_average(const G& graph,const GraphDirections<G>& flags) {
    std::array<Int,G::N_HAIR> permutation{};
    std::iota(permutation.begin(),permutation.end(),Int{0});
    std::vector<typename OCGC<G>::Base> terms;
    do {
        G moved=graph;
        GraphDirections<G> moved_flags=flags;
        std::vector<Int> opens;
        for(Int i=0;i<G::SIZE;++i) {
            const Int j=i<G::N_HAIR ? permutation[i] : i;
            moved.half_edges[j]=graph.half_edges[i];
            moved_flags[j]=flags[i];
            if(flags[i]) opens.push_back(j);
        }
        typename OCGraph<G>::DirectionComb decoration;
        decoration.append_in_basis_order(moved_flags,F{parity(opens)});
        terms.emplace_back(OCGraph<G>(moved,std::move(decoration)),F{1});
    } while(std::next_permutation(permutation.begin(),permutation.end()));
    return OCGC<G>(std::move(terms));
}

template<Int H>
std::vector<Local<H>> invariant_basis() {
    std::vector<Local<H>> basis;
    for(Int left=2;left<=H/2;++left) {
        Tree<H,2> graph;
        for(Int i=0;i<H;++i) graph.half_edges[i]=i<left ? 0 : 1;
        graph.setEdge(0,0,1);
        // Two open hairs at one vertex would be killed by their transposition.
        // Thus three opens use either one internal flag and two hair flags,
        // or both internal flags and one hair flag.
        for(unsigned kind=0;kind<4;++kind) {
            GraphDirections<Tree<H,2>> flags;
            if(kind<2) {
                flags[0]=flags[left]=flags[H+kind]=true;
            } else {
                flags[H]=flags[H+1]=flags[kind==2 ? 0 : left]=true;
            }
            auto orbit=hair_average(graph,flags);
            if(orbit.empty()) continue;
            const auto& first=orbit.data().front();
            orbit=orbit.scaled(F{1}/(first.getCoefficient()*first.getValue().front().getCoefficient()));
            for(const auto& graph_term:orbit.data())
                for(const auto& term:graph_term.getValue().raw_elements()) {
                    const F coefficient=graph_term.getCoefficient()*term.getCoefficient();
                    assert(coefficient==F{1} || coefficient==F{-1});
                }
            bool duplicate=false;
            for(const auto& previous:basis)
                if((previous+orbit.scaled(F{-1})).empty()) { duplicate=true; break; }
            if(!duplicate) basis.push_back(std::move(orbit));
        }
    }
    return basis;
}

// Substitute one local F1 and F0 at every other original vertex. Local hairs
// are the incident half-edges in array order; the new edge is appended.
template<Int K,class G>
auto extend_F1(const G& graph,const Local<K>& local) {
    using Target=typename G::SplitGraph;
    std::vector<typename OCGC<Target>::Base> terms;
    for(Int v=0;v<G::N_VERTICES_;++v) {
        const auto incident=graph.adjacent(v);
        if(incident.size()!=K) continue;
        std::array<std::vector<Int>,G::N_VERTICES_> adjacent;
        F weight{1};
        for(Int w=0;w<G::N_VERTICES_;++w) if(w!=v) {
            adjacent[w]=graph.adjacent(w);
            weight/=F{adjacent[w].size()};
        }
        auto index=[&](Int h)->Int { return h<K ? incident[h] : G::SIZE+h-K; };
        auto vertex=[&](Int u)->Int { return u==0 ? v : G::N_VERTICES_; };
        for(const auto& graph_term:local.data()) {
            Target target;
            std::copy(graph.half_edges.begin(),graph.half_edges.end(),target.half_edges.begin());
            const auto& replacement=graph_term.getValue();
            for(Int h=0;h<K+2;++h)
                target.half_edges[index(h)]=vertex(replacement.graph.half_edges[h]);
            typename OCGraph<Target>::DirectionComb directions;
            for(const auto& decoration:replacement.raw_elements()) {
                std::array<Int,G::N_VERTICES_> chosen{};
                auto enumerate=[&](auto&& self,Int w)->void {
                    if(w==G::N_VERTICES_) {
                        GraphDirections<Target> flags;
                        std::vector<Int> opens;
                        for(Int u=0;u<G::N_VERTICES_;++u) {
                            if(u==v) {
                                for(Int h=0;h<K+2;++h)
                                    if(decoration.getValue()[h]) opens.push_back(index(h));
                            } else opens.push_back(chosen[u]);
                        }
                        for(Int h:opens) flags[h]=true;
                        directions.append_in_basis_order(flags,weight*decoration.getCoefficient()*F{parity(opens)});
                    } else if(w==v) self(self,w+1);
                    else for(Int h:adjacent[w]) { chosen[w]=h; self(self,w+1); }
                };
                enumerate(enumerate,0);
            }
            terms.emplace_back(OCGraph<Target>(target,std::move(directions)),graph_term.getCoefficient());
        }
    }
    return OCGC<Target>(std::move(terms));
}

template<Int K,class C>
auto extend_F1(const C& chain,const Local<K>& local) requires requires { chain.data(); } {
    OCGC<typename C::GraphType::SplitGraph> result;
    for(const auto& term:chain.data())
        result+=extend_F1<K>(term.getValue(),local).scaled(term.getCoefficient());
    return result;
}

struct Equations {
    using Key=std::vector<Int>;
    std::size_t variables;
    std::map<Key,std::vector<F>> rows;

    template<class G> static Key key_of(const G& graph,const GraphDirections<G>& flags,Int phase) {
        Key key{G::N_HAIR,phase};
        key.insert(key.end(),graph.half_edges.begin(),graph.half_edges.end());
        for(bool flag:flags.raw()) key.push_back(flag);
        return key;
    }

    template<class G> void add(const OCGC<G>& chain,Int phase,std::size_t column,F factor=F{1}) {
        for(const auto& graph:chain.data()) for(const auto& decoration:graph.getValue().raw_elements()) {
            auto key=key_of(graph.getValue().graph,decoration.getValue(),phase);
            auto [it,inserted]=rows.try_emplace(std::move(key));
            if(inserted) it->second.resize(variables+1);
            it->second[column]+=factor*graph.getCoefficient()*decoration.getCoefficient();
        }
    }

    std::vector<F> solve(Int max_hairs,bool include_phase2=true,gc_io::output* summary=nullptr) const {
        std::vector<std::vector<F>> pivots(variables);
        std::size_t rank=0,contradictions=0,used=0;
        for(const auto& [key,original]:rows) {
            if(key[0]>max_hairs || (!include_phase2 && key[1]==2)) continue;
            auto row=original;
            bool pivot=false;
            for(std::size_t j=0;j<variables;++j) if(row[j]!=F{}) {
                if(pivots[j].empty()) {
                    const F inverse=F{1}/row[j];
                    for(std::size_t k=j;k<=variables;++k) row[k]*=inverse;
                    pivots[j]=std::move(row); ++rank; pivot=true; break;
                }
                const F coefficient=row[j];
                for(std::size_t k=j;k<=variables;++k) row[k]-=coefficient*pivots[j][k];
            }
            if(!pivot && row.back()!=F{}) ++contradictions;
            ++used;
        }
        std::printf("hairs<=%u second_identity=%u equations=%zu rank=%zu consistent=%u contradictory_rows=%zu\n",
            unsigned(max_hairs),unsigned(include_phase2),used,rank,unsigned(contradictions==0),contradictions);
        std::fflush(stdout);
        if(summary) summary->append(unsigned(max_hairs),'\t',unsigned(include_phase2),'\t',used,'\t',rank,'\t',
            rank+(contradictions!=0),'\t',contradictions==0,'\n');
        if(contradictions) return {};
        std::vector<F> solution(variables);
        for(std::size_t j=variables;j-->0;) if(!pivots[j].empty()) {
            solution[j]=pivots[j].back();
            for(std::size_t k=j+1;k<variables;++k) solution[j]-=pivots[j][k]*solution[k];
        }
        return solution;
    }
};

template<Int H> struct Model {
    static constexpr Int hairs=H;
    std::vector<Local<H>> basis=invariant_basis<H>();
    std::size_t offset=0;
};

template<Int H>
Local<H> evaluate(const Model<H>& model,const std::vector<F>& coefficients) {
    Local<H> result;
    for(std::size_t j=0;j<model.basis.size();++j)
        result+=model.basis[j].scaled(coefficients[model.offset+j]);
    return result;
}

template<Int H,class Models>
void equations(Equations& system,const Model<H>& model,const Models& models) {
    Tree<H> corolla;
    corolla.half_edges.fill(0);
    const auto delta=GC<1,0,H,0,0,1>(corolla).delta();
    const auto defect=uniform_F0(delta)+uniform_F0(corolla).delta_v().scaled(F{-1});
    system.add(defect,1,system.variables);
    for(std::size_t j=0;j<model.basis.size();++j) {
        system.add(model.basis[j].delta_e(),1,model.offset+j);
        system.add(model.basis[j].delta_v(),2,model.offset+j);
    }
    std::apply([&](const auto&... lower) {
        ([&] {
            using M=std::decay_t<decltype(lower)>;
            if constexpr(M::hairs<H)
                for(std::size_t j=0;j<lower.basis.size();++j)
                    system.add(extend_F1<M::hairs>(delta,lower.basis[j]),2,lower.offset+j,F{-1});
        }(),...);
    },models);
}

template<Int H,class Models>
void check_extension(const Model<H>& model,const Models& models,const std::vector<F>& coefficients) {
    Tree<H> corolla;
    corolla.half_edges.fill(0);
    const auto delta=GC<1,0,H,0,0,1>(corolla).delta();
    OCGC<Tree<H,3>> extension;
    for(const auto& term:delta.data()) {
        const auto& graph=term.getValue();
        OCGC<Tree<H,3>> image;
        std::apply([&](const auto&... lower) {
            ([&] {
                using M=std::decay_t<decltype(lower)>;
                if constexpr(M::hairs<H)
                    image+=extend_F1<M::hairs>(graph,evaluate(lower,coefficients));
            }(),...);
        },models);
        const auto defect=uniform_F0(GC<2,1,H,0,0,1>(graph).delta())
            +uniform_F0(graph).delta_v().scaled(F{-1});
        auto error=image.delta_e()+defect.scaled(F{-1});
        error.standardize_and_sort();
        assert(error.empty());
        extension+=image.scaled(term.getCoefficient());
    }
    const auto obstruction=evaluate(model,coefficients).delta_v()+extension.scaled(F{-1});
    assert(obstruction.delta_e().empty());
    std::printf("hairs=%u substitution_edge_identity=ok obstruction_edge_cycle=ok\n",unsigned(H));
}

int main(int argc,char** argv) {
    const std::filesystem::path directory=argc>1 ? argv[1] : "output/oc_corolla_map_F32783";
    std::filesystem::create_directories(directory);
    std::tuple<Model<4>,Model<5>,Model<6>> models;
    std::size_t variables=0;
    std::apply([&](auto&... model) {
        ((model.offset=variables,variables+=model.basis.size(),
          std::printf("hairs=%u invariant_F1_parameters=%zu\n",unsigned(model.hairs),model.basis.size())),...);
    },models);
    std::fflush(stdout);
    Equations system{variables,{}};
    std::apply([&](const auto&... model) { (equations(system,model,models),...); },models);
    const auto edge_solution=system.solve(6,false);
    assert(!edge_solution.empty());
    std::apply([&](const auto&... model) { (check_extension(model,models,edge_solution),...); },models);
    gc_io::output summary(directory/"summary.tsv");
    summary.append("# field=",F::characteristic(),"; symmetric hairs; F0=sum(open one hair)/arity\n",
        "max_hairs\tsecond_identity\tequations\trank\taugmented_rank\tconsistent\n");
    for(Int n=4;n<=6;++n) {
        const auto solution=system.solve(n,true,&summary);
        if(solution.empty()) continue;
        std::printf("solution:");
        for(auto coefficient:solution) std::printf(" %u",coefficient.value());
        std::puts("");
        if(n==4) {
            gc_io::output out(directory/"F1_h4.lincomb.bin");
            gc_io::serialize(out,evaluate(std::get<0>(models),solution));
        }
    }

    // An exact two-row obstruction, independent of every F1(C5) coefficient.
    // b is the coefficient of a C4 split with both internal flags open and
    // one open hair. Symmetry makes it the same for all four hair choices.
    const Tree<4,2> four({0,1,0,1, 0,1});
    GraphDirections<Tree<4,2>> four_flags;
    four_flags[4]=four_flags[5]=true;
    const auto& first=system.rows.at(Equations::key_of(four,four_flags,1));
    const Tree<5,3> five({0,2,1,1,2, 0,1,0,2});
    GraphDirections<Tree<5,3>> five_flags;
    for(Int i=5;i<9;++i) five_flags[i]=true;
    const auto& second=system.rows.at(Equations::key_of(five,five_flags,2));
    for(std::size_t j=0;j<variables;++j) {
        assert(first[j]==(j==1 ? F{4} : F{}));
        assert(second[j]==(j==1 ? -F{2}/F{3} : F{}));
    }
    assert(first.back()==F{1}/F{9} && second.back()==F{});
    // Four possible closed hairs give 4b=1/9 at arity four. At arity five,
    // d_v never opens both ends of its new edge. The other side contributes
    // b/3 from each of the two edge contractions: 0=2b/3. Hence 0=1.
    gc_io::output certificate(directory/"certificate.tsv");
    certificate.append("# b: coefficient of the four-hair split with both internal flags and one hair open\n",
        "# first target: hairs=(0,1,0,1), edges=(0,1), opens=(4,5)\n",
        "# second target: hairs=(0,2,1,1,2), edges=(0,1),(0,2), opens=(5,6,7,8)\n",
        "arity\tidentity\tweight\tb_coefficient\trhs\n",
        "4\tedge\t9\t4\t1/9\n5\tvertex\t54\t-2/3\t0\n");
    std::puts("Exact certificate: 4*b=1/9 and (2/3)*b=0; weighted sum gives 0=1.");

    gc_io::output matrix(directory/"equations.tsv");
    gc_io::output keys(directory/"keys.tsv");
    matrix.append("# integer rows, variables=",variables,"; last column is RHS\n");
    matrix.append("# denominators cleared per arity; coefficients have magnitude < 6*240, below p/2\n");
    for(const auto& [key,row]:system.rows) {
        unsigned scale=key[0];
        for(unsigned a=2;a+2<=key[0];++a)
            scale=std::lcm(scale,(a+1)*(key[0]-a+1));
        for(unsigned k=3;k<key[0];++k) scale=std::lcm(scale,k);
        matrix.append(unsigned(key[0]),'\t',unsigned(key[1]),'\t',scale);
        for(F coefficient:row) {
            int value=(coefficient*F{scale}).value();
            if(value>int(F::characteristic()/2)) value-=F::characteristic();
            matrix.append('\t',value);
        }
        matrix.append('\n');
        for(std::size_t j=0;j<key.size();++j) keys.append(j ? "\t" : "",unsigned(key[j]));
        keys.append('\n');
    }
}
