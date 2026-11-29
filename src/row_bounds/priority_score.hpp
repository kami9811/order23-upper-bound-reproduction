// Upper score of every possible twin-parent of a binary core. No floating point in scores.
#pragma once
#include "component_border.hpp"
namespace comp {
struct MinorProfile {
    I p=0,q=0;
    std::vector<std::pair<I,I>> deletions;
    explicit MinorProfile(const Graph& g){
        Inverse a(g);p=a.p;Row sums{};
        for(int i=0;i<g.n;i++)for(int j=0;j<g.n;j++)sums[i]+=a.adj[i][j];
        for(int i=0;i<g.n;i++)q+=sums[i];
        for(int i=0;i<g.n;i++){
            if(g.protected_vertex(i))continue;
            I minor=a.adj[i][i];W z=W(q)*minor-W(sums[i])*sums[i];
            if(z%p)throw std::logic_error("component deletion");
            std::pair<I,I> item(minor,I(z/p));
            if(std::find(deletions.begin(),deletions.end(),item)==deletions.end())deletions.push_back(item);
        }
    }
};
struct ProfileCache {
    std::array<std::unordered_map<Key,MinorProfile,Hash>,24> tables;
    int total=0;
    std::pair<I,I> core_minimum(const Graph& g,I* component_product=nullptr){
        if(total>150000){for(auto& t:tables)t.clear();total=0;}
        std::vector<const MinorProfile*> parts;I p=1,q=0;
        for(Mask comp:components(g)){
            auto x=induced(g,comp);auto k=graph_key(x);auto& tab=tables[x.n];auto it=tab.find(k);
            if(it==tab.end()){it=tab.emplace(k,MinorProfile(x)).first;total++;}
            auto& a=it->second;
            W qq=W(q)*a.p+W(p)*a.q,pp=W(p)*a.p;
            if(qq>INT64_MAX||pp>INT64_MAX)throw std::overflow_error("partial core factors");
            p=I(pp);q=I(qq);parts.push_back(&a);
        }
        if(component_product)*component_product=p;
        I score=4*p-q,small=INT64_MAX;
        for(auto* a:parts){
            I rest=p/a->p,rest_q=(q-rest*a->q)/a->p;
            for(auto [pa,qa]:a->deletions)small=std::min(small,(4*rest-rest_q)*pa-rest*qa);
        }
        return {score,small};
    }
    I maximum(const Graph& g){
        auto [score,small]=core_minimum(g);W f=10*W(score)-25*W(small);
        if(f>INT64_MAX||f<INT64_MIN)throw std::overflow_error("clone upper bound");return I(f);
    }
};
inline I sqrt_int(I v){if(v<=0)return 0;I r=I(std::sqrt(double(v)));while(W(r+1)*(r+1)<=v)r++;while(W(r)*r>v)r--;return r;}
}
