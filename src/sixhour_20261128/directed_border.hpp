#pragma once
#include "../row_bounds/sparse_restore.hpp"
namespace directed {
using namespace comp;
// Each accepted oriented reverse step must undo an actual determinant ascent.
// Track all possible clone vertices jointly through the component-factor recursion.
struct Border:Search{
    Graph ordered;std::array<int,24> offset{},support{};std::array<Mask,23> clone{};Row gaps{},parent{};
#ifdef MAXDET_LOCAL_METRIC
    std::array<const sparse_restore::Block*,23> block{};std::array<int,23> which{},place{};
    Row diagonal{};
#else
    const sparse_restore::Core inverse;
#endif
    static Graph arrange(const Parts& a){Graph g(0);for(auto* p:a)append_graph(g,p->g);return g;}
    Border(Cache& c,const Graph& g,I cut,Output& o,I upper,sparse_restore::Cache& cache,I h=0):
          Search(c,g,cut,false,o,upper,nullptr,nullptr,true,true,h),ordered(arrange(a))
#ifndef MAXDET_LOCAL_METRIC
          ,inverse(ordered,cache)
#endif
          {
#ifndef MAXDET_LOCAL_METRIC
        if(inverse.h!=D)throw std::logic_error("core score");
#endif
        for(size_t i=0;i<a.size();i++)offset[i+1]=offset[i]+a[i]->g.n;
#ifdef MAXDET_LOCAL_METRIC
        if(cache.total>50000){for(auto& t:cache.tables)t.clear();cache.total=0;}
        for(int i=0;i<int(a.size());i++){
            auto* b=block[i]=cache.get(a[i]->g);I rest=P/b->p,otherq=(Q-rest*b->q)/b->p;
            for(int j=0;j<b->n;j++){
                int y=offset[i]+j;which[y]=i;place[y]=j;
                diagonal[y]=I(W(4*rest-otherq)*b->adj[j*b->n+j]+W(rest)*b->rank_one[j*b->n+j]);
            }
        }
#else
        const auto& diagonal=inverse.diag;
#endif
        Mask viable=0;int off=ordered.weighted_pair?24:20;
        for(int j=0;j<ordered.n;j++){
            if(ordered.protected_vertex(j))continue;I gap=gaps[j]=D-5*diagonal[j],p=parent[j]=5*D+5*gap;
            if(gap<=0||17*W(p-cut)<=3*W(gap))continue;
            int maxsize=ordered.n-1;
            // Weighted borderline conservatively rounded by comparing the integer cutoff.
            while(maxsize && (off+3*maxsize)*W(p-cut)<=4*W(maxsize)*gap)--maxsize;
            if(!maxsize)continue;support[j]=maxsize;clone[j]=ordered.rows[j]|bit(j);viable|=bit(j);
        }
        if(viable&&Tlimit>=0)extend(0,0,0,0,viable);
    }
    void extend(int i,I t,I u,Mask neighborhood,Mask viable){
        out.nodes++;
        if(i==int(a.size())){
            W numerator=(6*W(P)-t)*D-W(P-u)*(P-u);
            if(numerator<=W(cut)*P||numerator>W(ceiling)*P)return;
            I d=I(numerator/P);if(numerator%P)throw std::logic_error("border score");
            int off=ordered.weighted_pair?24:20;
            for(Mask m=viable;m;m&=m-1){
                int j=__builtin_ctz(m);Mask changes=neighborhood^clone[j];int k=count(changes);
                if(!k||(off+3*k)*W(parent[j]-d)<4*W(k)*gaps[j])continue;
#ifdef MAXDET_LOCAL_METRIC
                int bidx=which[j],x=place[j];auto* b=block[bidx];I projection=0;
                Mask v=(neighborhood>>offset[bidx])&(bit(b->n)-1);
                for(;v;v&=v-1)projection+=b->adj[x*b->n+__builtin_ctz(v)];
                W numer=W(D)*projection-W(P-u)*b->linear[x];I w=I(numer/b->p);
                if(W(d)*diagonal[j]+W(w)*w<=W(D)*D){accept(d);return;}
#else
                I w=gaps[j];for(Mask z=changes;z;z&=z-1){int v=__builtin_ctz(z);w+=(clone[j]&bit(v))?-inverse.K[j][v]:inverse.K[j][v];}
                if(W(d)*inverse.diag[j]+W(w)*w<=W(D)*D){accept(d);return;}
#endif
            }return;
        }
        int first=i&&a[i]==a[i-1]?int(idx[i-1]):0;Mask fixed=bit(offset[i+1])-1;
        for(int j=first;j<int(opt[i]->rows.size());j++){
            const auto& r=opt[i]->rows[j];W tt=W(t)+W(r.t)*factors[i];if(tt>Tlimit)break;
            I v=I(tt),w=u+r.u*factors[i];W b=W(P-w)*(P-w);
            if((6*W(P)-v)*D-(b/(D+suffix[i+1]))*D<=W(cut)*P)continue;
            Mask next=neighborhood|(r.word<<offset[i]);Mask eligible=viable&(~fixed|next);
            for(Mask mm=eligible;mm;mm&=mm-1){int y=__builtin_ctz(mm);if(count((next^clone[y])&fixed)>support[y])eligible^=bit(y);}
            if(!eligible)continue;idx[i]=j;extend(i+1,v,w,next,eligible);
        }
    }
};
}
