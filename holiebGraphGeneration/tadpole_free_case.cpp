// Small labelled-leg sectors of ordinary Holieb_{1,1}.
// Orientation: ordered vertices (odd); directed internal edges are even.
// No tadpoles, no sources/sinks, total valence >=3. Parallel edges allowed.
#include "hqpGraphGeneration/BlockRank.hpp"
#include <chrono>
#include <numeric>
#include <set>
#include <map>

using namespace hqp_cohomology;
struct Graph {
    int vertices{};
    std::vector<int> inputs,outputs;
    std::vector<std::pair<int,int>> edges; // source, target
    auto operator<=>(const Graph&) const = default;
};

std::pair<Graph,int> canonical(const Graph& g) {
    std::vector<int> p(g.vertices);
    std::iota(p.begin(),p.end(),0);
    Graph best;
    int sign=0;
    bool first=true,zero=false;
    do {
        int s=1;
        for(int i=0;i<g.vertices;++i) for(int j=i+1;j<g.vertices;++j)
            if(p[i]>p[j]) s=-s;
        Graph h=g;
        for(auto& v:h.inputs) v=p[v];
        for(auto& v:h.outputs) v=p[v];
        for(auto& [a,b]:h.edges) { a=p[a];b=p[b]; }
        std::sort(h.edges.begin(),h.edges.end());
        if(first || h<best) { best=std::move(h);sign=s;zero=false;first=false; }
        else if(h==best && sign!=s) zero=true;
    } while(std::next_permutation(p.begin(),p.end()));
    return {best,zero ? 0:sign};
}

bool admissible(const Graph& g) {
    std::vector<int> in(g.vertices),out(g.vertices);
    for(int v:g.inputs) ++in[v];
    for(int v:g.outputs) ++out[v];
    for(auto [a,b]:g.edges) { if(a==b) return false; ++out[a];++in[b]; }
    for(int v=0;v<g.vertices;++v)
        if(!in[v] || !out[v] || in[v]+out[v]<3) return false;
    std::vector<bool> seen(g.vertices);seen[0]=true;
    for(int i=0;i<g.vertices;++i) for(auto [a,b]:g.edges)
        if(seen[a] || seen[b]) seen[a]=seen[b]=true;
    return std::all_of(seen.begin(),seen.end(),[](bool x){return x;});
}

std::map<Graph,int> differential(const Graph& g);

std::vector<Graph> enumerate(int v,int e,int m,int n) {
    Graph g{v,std::vector<int>(n),std::vector<int>(m),{}};
    std::vector<std::pair<int,int>> possible;
    for(int a=0;a<v;++a) for(int b=0;b<v;++b) if(a!=b) possible.emplace_back(a,b);
    std::set<Graph> found;
    const auto hairs=[&](auto&& self,int i)->void {
        if(i==m+n) {
            if(admissible(g)) {
                auto [h,s]=canonical(g);
                if(s) found.insert(std::move(h));
                else if(v<=3 && !differential(g).empty()) std::abort();
            }
            return;
        }
        for(int a=0;a<v;++a) {
            (i<n ? g.inputs[i]:g.outputs[i-n])=a;
            self(self,i+1);
        }
    };
    const auto edges=[&](auto&& self,int begin)->void {
        if(int(g.edges.size())==e) { hairs(hairs,0);return; }
        for(int i=begin;i<int(possible.size());++i) {
            g.edges.push_back(possible[i]);self(self,i);g.edges.pop_back();
        }
    };
    edges(edges,0);
    return {found.begin(),found.end()};
}

std::map<Graph,int> differential(const Graph& g) {
    std::map<Graph,int> result;
    for(int v=0;v<g.vertices;++v) {
        // Pointers into a fixed child; each subset moves incident flags to
        // the appended vertex. New edge points from appended vertex to v.
        Graph h=g; ++h.vertices;
        std::vector<int*> flags;
        for(auto& x:h.inputs) if(x==v) flags.push_back(&x);
        for(auto& x:h.outputs) if(x==v) flags.push_back(&x);
        for(auto& [a,b]:h.edges) {
            if(a==v) flags.push_back(&a);
            if(b==v) flags.push_back(&b);
        }
        if(flags.size()<4) continue;
        for(std::uint64_t mask=0;mask<(std::uint64_t{1}<<flags.size());++mask) {
            for(std::size_t i=0;i<flags.size();++i) *flags[i]=(mask>>i)&1 ? g.vertices:v;
            Graph child=h;child.edges.emplace_back(g.vertices,v);
            if(!admissible(child)) continue;
            auto [key,s]=canonical(child);
            if(s) result[key]+=s;
        }
    }
    for(auto it=result.begin();it!=result.end();) {
        if(!it->second) it=result.erase(it); else ++it;
    }
    return result;
}

Matrix matrix(const std::vector<Graph>& source,const std::vector<Graph>& target) {
    Matrix a;a.rows=target.size();a.columns.resize(source.size());
    for(std::size_t i=0;i<source.size();++i) for(const auto& [g,c]:differential(source[i])) {
        const auto it=std::lower_bound(target.begin(),target.end(),g);
        if(it==target.end() || *it!=g) std::abort();
        a.columns[i].emplace_back(it-target.begin(),c);
    }
    return a;
}

int main(int argc,char** argv) {
    const int m=argc>1 ? std::atoi(argv[1]):2,n=argc>2 ? std::atoi(argv[2]):1;
    const auto start=std::chrono::steady_clock::now();
    std::vector<Graph> basis[3];
    for(int i=0;i<3;++i) {
        basis[i]=enumerate(i+2,i+3,m,n);
        write_text(stdout,"basis outputs=",m," inputs=",n," V=",i+2," E=",i+3,
                   " degree=",i-m-n," dimension=",basis[i].size(),'\n');
    }
    // Check differential equivariance under every adjacent vertex transposition.
    for(const auto& layer:basis) for(const auto& g:layer) {
        auto expected=differential(g);
        for(auto& [key,c]:expected) c=-c;
        for(int v=0;v+1<g.vertices;++v) {
            auto h=g;
            const auto swap=[&](int& x) { if(x==v) x=v+1; else if(x==v+1) x=v; };
            for(auto& x:h.inputs) swap(x);
            for(auto& x:h.outputs) swap(x);
            for(auto& [a,b]:h.edges) { swap(a);swap(b); }
            if(differential(h)!=expected) std::abort();
        }
    }
    write_text(stdout,"vertex_sign_equivariance=passed sign_zero_descent_V_le_3=passed\n");
    auto a=matrix(basis[0],basis[1]),b=matrix(basis[1],basis[2]);
    if(!square_zero(a,b)) std::abort();
    write_text(stdout,"d_squared=0_over_Z\n");
    using Solver=VectorSpace::block_wiedemann_solver<Field>;
    Solver::options options;options.threads=1;options.block_size=8;
    const auto rank=[&](const Matrix& mat) {
        auto packed=packed_matrix(mat);
        if(packed.domain_dim()>packed.image_dim()) packed=packed.transpose();
        return Solver(packed,options).rank().rank;
    };
    const auto ri=rank(a),ro=rank(b),dim=basis[1].size();
    if(ri+ro>dim) std::abort();
    write_text(stdout,"field=32783 rank_in=",ri," rank_out=",ro," H=",dim-ri-ro,
        " seconds=",std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(),'\n');
}
