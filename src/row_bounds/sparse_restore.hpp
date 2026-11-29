// Bound a non-twin descendant by the support size of the unknown row change.
#pragma once
#include "priority_score.hpp"
namespace sparse_restore {
using namespace comp;
struct Block{
    int n;I p,q=0;std::vector<I> adj,linear,rank_one;
    explicit Block(const Graph& g):n(g.n),adj(n*n),linear(n),rank_one(n*n){
        Inverse a(g);p=a.p;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)linear[i]+=(adj[i*n+j]=a.adj[i][j]);
        for(I x:linear)q+=x;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            W numerator=W(linear[i])*linear[j]-W(q)*adj[i*n+j];
            if(numerator%p)throw std::logic_error("block derivative");rank_one[i*n+j]=I(numerator/p);
        }
    }
};
struct Cache{
    int total=0;std::array<std::unordered_map<Key,Block,Hash>,24> tables;
    Block* get(const Graph& g){
        auto& t=tables[g.n];auto key=graph_key(g);auto it=t.find(key);
        if(it==t.end()){it=t.try_emplace(key,g).first;total++;}
        return &it->second;
    }
};
struct Core{
    const Graph& g;I P=1,Q=0,h;std::array<Block*,23> blocks{};std::array<int,23> group{},off{};int count=0;
    Row rest{},otherq{},diag{};Square K{};
    Core(const Graph& graph,Cache& cache):g(graph){
        if(cache.total>50000){for(auto& t:cache.tables)t.clear();cache.total=0;}
        for(Mask mask:components(g)){
            auto* b=cache.get(induced(g,mask));blocks[count]=b;int j=0;
            for(Mask w=mask;w;w&=w-1,j++){int i=__builtin_ctz(w);group[i]=count;off[i]=j;}
            Q=I(W(Q)*b->p+W(P)*b->q);P=I(W(P)*b->p);count++;
        }
        h=4*P-Q;
        for(int b=0;b<count;b++){rest[b]=P/blocks[b]->p;otherq[b]=(Q-rest[b]*blocks[b]->q)/blocks[b]->p;}
        for(int i=0;i<g.n;i++){
            int a=group[i],x=off[i];auto* b=blocks[a];
            for(int j=0;j<=i;j++){
                int c=group[j],y=off[j];W val;
                if(a==c)val=W(4*rest[a]-otherq[a])*b->adj[x*b->n+y]+W(rest[a])*b->rank_one[x*b->n+y];
                else val=W(rest[a]/blocks[c]->p)*b->linear[x]*blocks[c]->linear[y];
                if(val<INT64_MIN||val>INT64_MAX)throw std::overflow_error("scaled inverse");
                K[i][j]=K[j][i]=I(val);
            }
            diag[i]=K[i][i];
        }
    }
    void verify()const{
        Factors f;std::vector<int> o;for(int i=0;i<g.n;i++){f.append(g,o,i);o.push_back(i);}
        if(f.d!=h||f.co!=K)throw std::logic_error("independent full inverse differs");
    }
    I bound(I cut,int qmax,I minimum_parent=0)const{
        I out=cut;
        for(int y=0;y<g.n;y++){
            I gap=h-5*diag[y];if(gap<=0)continue;
            I parent=I(10*W(h)-25*W(diag[y]));if(parent<=minimum_parent)continue;
            if(17*W(parent-out)<=3*W(gap))continue;
            // Any nonzero change has entries ±4. For a supported k-subset,
            // lambda_max of the principal Gram block is at most 20+3k.
            int k=qmax+1;I remainder=I((W(20+3*k)*parent-4*W(k)*gap)/(20+3*k));
            out=std::max(out,remainder);
            Row sign{},single{};
            for(int t=0;t<g.n;t++)if(t!=y){
                sign[t]=g.edge(t,y)?-1:1;single[t]=10*sign[t]*K[y][t]-diag[t];
            }
            auto examine=[&](I gain,I w){
                I s=parent+gain;
                if(s>out&&gain<0&&W(s)*diag[y]+W(w)*w<=W(h)*h)out=s;
            };
            for(int i=0;i<g.n;i++)if(i!=y){
                I w=gap+sign[i]*K[y][i];examine(single[i],w);
                if(qmax<2)continue;
                for(int j=0;j<i;j++)if(j!=y){
                    I pair=single[i]+single[j]-2*sign[i]*sign[j]*K[i][j];
                    I wij=w+sign[j]*K[y][j];examine(pair,wij);
                    if(qmax<3)continue;
                    for(int t=0;t<j;t++)if(t!=y){
                        I triple=pair+single[t]-2*sign[t]*(sign[i]*K[i][t]+sign[j]*K[j][t]);
                        examine(triple,wij+sign[t]*K[y][t]);
                    }
                }
            }
        }
        return out;
    }
};
}
