// Exact component-factor bordering for binary normalized Gram matrices G = 4(6I+A)-J.
#pragma once
#include "graph23.hpp"
#include <cmath>
#include <memory>
#include <unordered_map>
#include <unordered_set>
namespace comp {
using namespace g23;
inline Key graph_key(const Graph& g){
    Key out{};if(g.weighted_pair)out[3]|=std::uint64_t(1)<<63;int e=0;
#ifdef MAXDET_PACKED_ROWS
    for(int i=1;i<g.n;e+=i,i++){
        std::uint64_t v=g.rows[i]&(bit(i)-1);int word=e/64,shift=e%64;
        out[word]|=v<<shift;if(shift+i>64)out[word+1]|=v>>(64-shift);
    }
#else
    for(int i=0;i<g.n;i++)for(int j=0;j<i;j++,e++)if(g.edge(i,j))out[e/64]|=std::uint64_t(1)<<(e%64);
#endif
    return out;
}
inline Graph induced(const Graph& g,Mask subset){
    Graph o(count(subset));int i=0;
    if(g.weighted_pair){
        if((subset&3)!=0&&(subset&3)!=3)throw std::logic_error("separated protected pair");
        o.weighted_pair=(subset&3)==3;
    }
#ifdef MAXDET_PACKED_ROWS
    if(subset){
        int offset=__builtin_ctz(subset);Mask mask=bit(o.n)-1;
        if(subset==(mask<<offset)){for(int k=0;k<o.n;k++)o.rows[k]=(g.rows[k+offset]>>offset)&mask;return o;}
    }
#endif
    for(Mask z=subset;z;z&=z-1,i++){
        int v=__builtin_ctz(z),j=0;
        for(Mask q=subset;q&&j<i;q&=q-1,j++)if(g.edge(v,__builtin_ctz(q)))o.set(i,j,true);
    }
    return o;
}
inline std::vector<Mask> components(const Graph& g){
    std::vector<Mask> out;Mask todo=bit(g.n)-1;
    while(todo){
        Mask q=todo&-todo;todo^=q;Mask one=q;
        while(q){Mask a=0;for(Mask t=q;t;t&=t-1)a|=g.rows[__builtin_ctz(t)];q=a&todo;todo&=~q;one|=q;}
        out.push_back(one);
    }
    return out;
}
struct Inverse {
    Square adj{};I p=1;
    explicit Inverse(const Graph& g){
        for(int k=0;k<g.n;k++){
            Row w{};I t=0;
            for(int i=0;i<k;i++){
                for(int j=0;j<k;j++)w[i]+=g.coefficient(k,j)*adj[i][j];
                t+=g.coefficient(k,i)*w[i];
            }
            W raw=6*W(p)-t;
            if(raw<=0||raw>INT64_MAX)throw std::logic_error("nonpositive or oversized component");
            I next=I(raw);
            for(int i=0;i<k;i++){
                for(int j=0;j<=i;j++){
                    W z=W(next)*adj[i][j]+W(w[i])*w[j];
                    if(z%p)throw std::logic_error("component adjugate");adj[i][j]=adj[j][i]=I(z/p);
                }
                adj[i][k]=adj[k][i]=-w[i];
            }
            adj[k][k]=p;p=next;
        }
    }
};
struct Option{Mask word;I t,u;};
struct Options{
    I p,q;std::vector<Option> rows;
    Options(const Graph& g,I cap_n,I cap_d):p(1),q(0){
        Inverse f(g);p=f.p;Row rs{};for(int i=0;i<g.n;i++)for(int j=0;j<g.n;j++)rs[i]+=f.adj[i][j];
        for(int i=0;i<g.n;i++)q+=rs[i];
        auto twins=g.twins();Row chosen{};std::array<int,24> min_twice_edges{};
        for(int k=1;k<=g.n;k++){
            // For the selected coordinates S, the test vector 1_S gives the
            // lower bound |S|^2/(6|S|+2e_weighted(S)) on every completion.
            W req=cap_n>0?(W(k)*k*cap_d+cap_n-1)/cap_n:W(INT32_MAX);
            min_twice_edges[k]=int(std::min<W>(INT32_MAX,req-6*k));
        }
        auto visit=[&](auto&& rec,int level,Mask mask,I t,I u,int set_size,int inside_edges)->void{
            if(level==int(twins.size())){
                if(W(t)*cap_d<=W(p)*cap_n)rows.push_back({mask,t,u});return;
            }
            auto& a=twins[level];int x=a[0];I linear=f.adj[x][x];
            for(int j=0;j<level;j++)linear+=2*f.adj[x][twins[j][0]]*chosen[j];
            I off=a.size()>1?f.adj[x][a[1]]:0;
            int links=count(g.rows[x]&mask),within=a.size()>1?g.coefficient(x,a[1]):0;
            if(g.weighted_pair&&x<2&&(mask&bit(1-x)))links+=g.coefficient(x,1-x)-int(g.edge(x,1-x));
            for(int k=0;k<=int(a.size());k++){
                if(k)mask|=bit(a[k-1]);chosen[level]=k;
                int e=inside_edges+k*links+k*(k-1)*within/2,n=set_size+k;
                if(2*e>=min_twice_edges[n])rec(rec,level+1,mask,t+linear*k+off*k*(k-1),u+rs[x]*k,n,e);
            }
        };visit(visit,0,0,0,0,0,0);
        std::sort(rows.begin(),rows.end(),[](const Option& a,const Option& b){return a.t!=b.t?a.t<b.t:a.word<b.word;});
    }
};
struct Part {
    Graph g;Key code;bool clique=true;std::unique_ptr<Options> opts;
    int option_tier=-1;bool twins_done=false;std::vector<Part*> reductions;
    Part(int n,Key k):g(n,k),code(k){
        if(g.weighted_pair){
            for(int i=2;i<n;i++)for(Mask z=g.rows[i]&(bit(i)-1)&~Mask(3);z;z&=z-1){
                int j=__builtin_ctz(z);if((g.rows[i]^g.rows[j])&~(bit(i)|bit(j)))clique=false;
            }
        }else for(int i=0;i<n;i++)if(count(g.rows[i])!=n-1)clique=false;
    }
};
using Parts=std::vector<Part*>;
inline bool by_part(const Part* a,const Part* b){return a->g.weighted_pair!=b->g.weighted_pair?a->g.weighted_pair:a->g.n!=b->g.n?a->g.n<b->g.n:a->code<b->code;}
inline void append_graph(Graph& o,const Graph& g){int start=o.n;if(g.weighted_pair){if(start)throw std::logic_error("marked component must come first");o.weighted_pair=true;}for(int i=0;i<g.n;i++)o.rows[start+i]=g.rows[i]<<start;o.n+=g.n;}
inline Key pack(Parts parts){
    std::sort(parts.begin(),parts.end(),by_part);Graph g(0);for(auto* c:parts)append_graph(g,c->g);return graph_key(g);
}
struct Cache {
    std::array<std::unordered_map<Key,Part*,Hash>,24> raw;
    std::array<std::unordered_map<Key,std::unique_ptr<Part>,Hash>,24> canon;
    std::unordered_set<Key,Hash> fired;std::size_t total=0,raw_size=0,opts_size=0;I cap_n,cap_d;
    Cache(I cn,I cd):cap_n(cn),cap_d(cd){}
    Part* get(const Graph& g){
        auto k=graph_key(g);auto& r=raw[g.n];auto found=r.find(k);if(found!=r.end())return found->second;
        auto ck=Canonical(g).best;auto& c=canon[g.n];auto it=c.find(ck);
        if(it==c.end()){it=c.emplace(ck,std::make_unique<Part>(g.n,ck)).first;total++;}
        auto p=it->second.get();r.emplace(k,p);raw_size++;return p;
    }
    Parts split_packed(const Graph& g){
        Parts result;
        for(Mask vertices:components(g)){
            auto a=induced(g,vertices);auto k=graph_key(a);auto& c=canon[a.n];auto it=c.find(k);
            if(it==c.end()){it=c.emplace(k,std::make_unique<Part>(a.n,k)).first;total++;}
            result.push_back(it->second.get());
        }
        return result;
    }
    const Options& options(Part* p,I core_score=0,I cutoff=0){
        // Every component cost t/p is nonnegative. The exact border identity
        // requires each cost to be <= 6-cutoff/core_score for this deletion.
        int tier=INT32_MAX;I num=cap_n,den=cap_d;
        if(core_score){
            W raw=6*W(core_score)-cutoff;
            int t=int(std::max<W>(0,(32*raw+core_score-1)/core_score));
            if(W(t)*cap_d<32*W(cap_n)){tier=t;num=t;den=32;}
        }
        if(!p->opts||p->option_tier<tier){
            if(p->opts)opts_size-=p->opts->rows.size();
            p->opts=std::make_unique<Options>(p->g,num,den);p->option_tier=tier;opts_size+=p->opts->rows.size();
        }
        return *p->opts;
    }
    const Parts& reduce(Part* p){
        if(!p->twins_done){
            for(auto& a:p->g.twins())if(a.size()>1&&p->g.edge(a[0],a[1])){
                auto* c=get(induced(p->g,(bit(p->g.n)-1)^bit(a[0])));
                if(std::find(p->reductions.begin(),p->reductions.end(),c)==p->reductions.end())p->reductions.push_back(c);
            }
            p->twins_done=true;
        }
        return p->reductions;
    }
    Parts split(const Graph& g){Parts p;for(Mask c:components(g))p.push_back(get(induced(g,c)));return p;}
    void bound_memory(){
        if(total>16000||raw_size>85000||opts_size>1400000){
            for(auto& c:raw)c.clear();for(auto& c:canon)c.clear();total=raw_size=opts_size=0;
        }
        if(fired.size()>80000)fired.clear();
    }
};
struct Output{
    std::vector<Key> core;std::vector<std::pair<Key,I>> squares;I nodes=0,above=0,kept=0;
#ifdef MAXDET_RANKED
    std::vector<I> parents;
#endif
};
inline void successors(Cache& cache,Parts& parts,Output& res,I parent_score=0){
    std::sort(parts.begin(),parts.end(),by_part);
    for(int i=0;i<int(parts.size());i++){
        auto* p=parts[i];if(i&&parts[i-1]==p)continue;
        for(auto* smaller:cache.reduce(p)){
            parts[i]=smaller;res.core.push_back(pack(parts));parts[i]=p;
#ifdef MAXDET_RANKED
            res.parents.push_back(parent_score);
#endif
        }
    }
}
using BorderVisitor=void (*)(const Graph&,const Parts&,I,I,void*);
struct Search {
    BorderVisitor inspect;void* context;
    Cache& c;Output& out;I cut,ceiling;bool force;
    Parts a;std::array<const Options*,limit> opt{};Row factors{},suffix{},idx{};
    I P=1,Q=0,D;W Tlimit;
    Search(Cache& cache,const Graph& g,I target,bool exceptional,Output& result,I maximum=INT64_MAX,BorderVisitor visitor=nullptr,void* state=nullptr,bool defer_search=false,bool packed_core=false,I known_score=0):inspect(visitor),context(state),c(cache),out(result),cut(target),ceiling(maximum),force(exceptional),a(packed_core?c.split_packed(g):c.split(g)){
        std::sort(a.begin(),a.end(),[](auto* x,auto* y){return x->g.weighted_pair!=y->g.weighted_pair?x->g.weighted_pair:by_part(y,x);});
        for(int i=0;i<int(a.size());i++){opt[i]=&c.options(a[i],known_score,cut);P*=opt[i]->p;}
        for(int i=int(a.size());i-->0;){factors[i]=P/opt[i]->p;suffix[i]=suffix[i+1]+factors[i]*opt[i]->q;}
        Q=suffix[0];D=4*P-Q;if(known_score&&D!=known_score)throw std::logic_error("supplied core score");if(D<=0)throw std::logic_error("invalid core");
        Tlimit=6*W(P)-(W(cut)*P/D);if(Tlimit<0||defer_search)return;visit(0,0,0);
    }
    void visit(int i,I t,I u){
        out.nodes++;
        // Complete the square over all unassigned real coefficients. Rigorous, cheaper form:
        // first ignore the nonnegative remaining squared term. Enforce it exactly at the leaf.
        if(i==int(a.size())){
            W z=(6*W(P)-t)*D-W(P-u)*(P-u);if(z<=W(cut)*P)return;
            if(z%P)throw std::logic_error("nonintegral component border");accept(I(z/P));return;
        }
        int first=i&&a[i]==a[i-1]?int(idx[i-1]):0;auto& rows=opt[i]->rows;
        for(int j=first;j<int(rows.size());j++){
            const auto& r=rows[j];W tt=W(t)+W(r.t)*factors[i];if(tt>=Tlimit+1)break;
            I v=I(tt),w=u+r.u*factors[i];idx[i]=j;
            // Projection on the free component indicator gives an upper bound on the penalty.
            // Division rounds down, hence this prune is conservative. Quantities fit 128 bits.
            I den=D+suffix[i+1];W b=W(P-w)*(P-w);W penalty=(b/den)*D;
            if((6*W(P)-v)*D-penalty<=W(cut)*P)continue;
            visit(i+1,v,w);
        }
    }
    void accept(I k){
        if(k>ceiling)return;
        out.above++;int changed=1,small=24;Mask selects=0;Parts keep;Graph changed_graph(0);Mask adjacent=0;
        for(int i=0;i<int(a.size());i++){
            Mask v=opt[i]->rows[idx[i]].word;
            if(v){selects|=bit(i);changed+=a[i]->g.n;}
            else if(!a[i]->clique)small=std::min(small,a[i]->g.n);
        }
        // Every above-cut graph has an ascent at an offending edge in a smallest nonclique
        // component, or an exceptional 22-row seed. Only calls from such a component are needed.
        if(!force&&changed>small)return;
        for(int i=0;i<int(a.size());i++){
            if(selects&bit(i)){adjacent|=opt[i]->rows[idx[i]].word<<changed_graph.n;append_graph(changed_graph,a[i]->g);}
            else keep.push_back(a[i]);
        }
        int pivot=changed_graph.n;changed_graph.n++;for(Mask v=adjacent;v;v&=v-1)changed_graph.set(pivot,__builtin_ctz(v),true);
        if(!force){
            bool offender=false;
            for(Mask z=adjacent;z;z&=z-1){int j=__builtin_ctz(z);if(!changed_graph.protected_vertex(j)&&((changed_graph.rows[pivot]^changed_graph.rows[j])&~(bit(pivot)|bit(j))))offender=true;}
            if(!offender)return;
            // Among all non-twin edges in this component choose a relabelling-invariant
            // minimum pair of endpoint degrees. Keep all tied choices and both orientations.
            auto priority=[&](int i,int j){int x=count(changed_graph.rows[i]),y=count(changed_graph.rows[j]);return 32*std::min(x,y)+std::max(x,y);};
            int incident=1000,other=1000;
            for(int i=0;i<changed_graph.n;i++)for(Mask z=changed_graph.rows[i]&(bit(i)-1);z;z&=z-1){
                int j=__builtin_ctz(z);if(changed_graph.protected_vertex(j))continue;if(!((changed_graph.rows[i]^changed_graph.rows[j])&~(bit(i)|bit(j))))continue;
                auto& b=i==pivot?incident:other;b=std::min(b,priority(i,j));
            }
            if(incident>other)return;
        }
        if(inspect){inspect(changed_graph,keep,k,D,context);return;}
        auto* part=c.get(changed_graph);keep.push_back(part);auto key=pack(keep);
        if(!c.fired.insert(key).second)return;
        out.kept++;I s=I(std::sqrt(double(k)));while(W(s+1)*(s+1)<=k)s++;while(W(s)*s>k)s--;
        if(W(s)*s==k)out.squares.emplace_back(key,k);
        successors(c,keep,out,k);
    }
};
}
