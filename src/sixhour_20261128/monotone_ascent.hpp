// Inverse energy of an offending adjacent row pair, monotone under every positive extension.
#pragma once
#include "../row_bounds/sparse_restore.hpp"
namespace monotone {
using namespace comp;
constexpr int scale=1024;
inline int energy(I h,I a,I b,I mixed){
    W minor=W(a)*b-W(mixed)*mixed;
    I c=I(minor/h);
    if(W(c)*h!=minor)throw std::logic_error("nonintegral two-row deletion");
    I delta=5*(a+b)-25*c-h,small=std::min(a,b)-5*c,large=std::max(a,b)-5*c;
    if(small<=0)return 0;
    if(delta<0)throw std::logic_error("negative inverse energy");
#ifdef MAXDET_STRONG_ORIENTATION
    return int(std::min<W>(5*scale,(W(scale)*delta)/small));
#else
    return int((W(scale)*delta)/large);
#endif
}
inline int maximum(const Graph& g,const sparse_restore::Core& m){
    int q=0;for(int i=0;i<g.n;i++)if(!g.protected_vertex(i))for(Mask z=g.rows[i]&(bit(i)-1);z;z&=z-1){
        int j=__builtin_ctz(z);if(g.protected_vertex(j)||!((g.rows[i]^g.rows[j])&~(bit(i)|bit(j))))continue;
        q=std::max(q,energy(m.h,m.diag[i],m.diag[j],m.K[i][j]));
    }return q;
}
struct Local{
    sparse_restore::Cache calc;std::array<std::unordered_map<Key,int,Hash>,24> memo;int total=0;
    int certificate(const Graph& g){
        if(total>150000){for(auto& t:memo)t.clear();total=0;}
        int q=0;
        for(Mask v:components(g)){
            auto part=induced(g,v);auto k=graph_key(part);auto& t=memo[part.n];auto it=t.find(k);
            if(it==t.end()){
                sparse_restore::Core m(part,calc);it=t.emplace(k,maximum(part,m)).first;total++;
            }q=std::max(q,it->second);
        }
        return q;
    }
};
inline bool passes(I h,I m,I cut,int q){
    I gap=h-5*m,p=5*h+5*gap;
#ifdef MAXDET_STRONG_ORIENTATION
    if(q>=5*scale)return false;
#endif
    q=std::min(q,5*scale);return gap>0 && 17*W(p-cut)>3*W(gap) && W(scale)*(p-cut)>W(q)*gap;
}
}
