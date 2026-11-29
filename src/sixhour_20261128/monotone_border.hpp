#pragma once
#include "monotone_ascent.hpp"
namespace monotone {
struct Border : Search {
    Graph order; sparse_restore::Core metric; std::array<int,24> offset{},support{}; Row parent{},gap{};
    std::array<Mask,23> clone{}; int required;
    static Graph arrange(const Parts& a){Graph g(0);for(auto* p:a)append_graph(g,p->g);return g;}
    Border(Cache& c,const Graph& g,I cut,Output& o,sparse_restore::Cache& cache,I h):
        Search(c,g,cut,false,o,INT64_MAX,nullptr,nullptr,true,true,h),order(arrange(a)),metric(order,cache),
        required(maximum(order,metric)){
        if(metric.h!=D)throw std::logic_error("inconsistent core score");
        for(int i=0;i<int(a.size());i++)offset[i+1]=offset[i]+a[i]->g.n;
        Mask viable=0;int off=order.weighted_pair?24:20;for(int j=0;j<order.n;j++){
            if(order.protected_vertex(j)||!passes(D,metric.diag[j],cut,required))continue;
            gap[j]=D-5*metric.diag[j];parent[j]=5*D+5*gap[j];int k=order.n-1;
            while(k&&(off+3*k)*W(parent[j]-cut)<=4*W(k)*gap[j])k--;
            if(!k)continue;viable|=bit(j);support[j]=k;clone[j]=order.rows[j]|bit(j);
        }
        if(viable&&Tlimit>=0)visit(0,0,0,0,viable);
    }
    void submit(I val,Mask neighbors){
        out.above++;Graph part(0);Mask joined=0;Parts kept;
        for(int i=0;i<int(a.size());i++){
            Mask sub=(neighbors>>offset[i])&(bit(a[i]->g.n)-1);
            if(sub){joined|=sub<<part.n;append_graph(part,a[i]->g);}else kept.push_back(a[i]);
        }
        int v=part.n++;for(Mask z=joined;z;z&=z-1)part.set(v,__builtin_ctz(z),true);
        kept.push_back(c.get(part));auto key=pack(kept);if(!c.fired.insert(key).second)return;
        out.kept++;I r=sqrt_int(val);if(W(r)*r==val)out.squares.emplace_back(key,val);
        successors(c,kept,out,val);
    }
    void visit(int i,I t,I u,Mask neighbors,Mask viable){
        out.nodes++;if(i==int(a.size())){
            W raw=(6*W(P)-t)*D-W(P-u)*(P-u);
            if(raw<=W(cut)*P)return;
            I val=I(raw/P);if(W(val)*P!=raw)throw std::logic_error("nonintegral border");
            // A candidate that fails this strict inequality is already covered as a forced deletion.
            if(val<=5*D)return;
            int off=order.weighted_pair?24:20;
            for(Mask z=viable;z;z&=z-1){
                int j=__builtin_ctz(z);Mask changed=neighbors^clone[j];int k=count(changed);
                if(!k||(off+3*k)*W(parent[j]-val)<4*W(k)*gap[j])continue;
                I w=gap[j];for(Mask v=changed;v;v&=v-1){int x=__builtin_ctz(v);w+=(clone[j]&bit(x))?-metric.K[j][x]:metric.K[j][x];}
                W principal=W(val)*metric.diag[j]+W(w)*w;if(principal>W(D)*D)continue;
                I other=I(principal/D);if(W(other)*D!=principal)throw std::logic_error("border deletion");
                I e=5*(D+other)-25*metric.diag[j]-val;
#ifdef MAXDET_STRONG_ORIENTATION
                I small=other-5*metric.diag[j];
                if(small<=0||W(scale)*e<W(required)*small)continue;
#else
                if(W(scale)*e<W(required)*gap[j])continue;
#endif
                submit(val,neighbors);return;
            }return;
        }
        int first=i&&a[i]==a[i-1]?int(idx[i-1]):0;Mask fixed=bit(offset[i+1])-1;
        for(int j=first;j<int(opt[i]->rows.size());j++){
            auto& r=opt[i]->rows[j];W tt=W(t)+W(r.t)*factors[i];if(tt>Tlimit)break;
            I v=I(tt),w=u+r.u*factors[i];W b=W(P-w)*(P-w);
            if((6*W(P)-v)*D-(b/(D+suffix[i+1]))*D<=W(cut)*P)continue;
            Mask next=neighbors|(r.word<<offset[i]);Mask eligible=viable&(~fixed|next);
            for(Mask z=eligible;z;z&=z-1){int y=__builtin_ctz(z);if(count((next^clone[y])&fixed)>support[y])eligible^=bit(y);}
            if(!eligible)continue;idx[i]=j;visit(i+1,v,w,next,eligible);
        }
    }
};
}
