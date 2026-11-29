// Edge colors encode -1, 3, -5 and 7. The first two vertices form the fixed exceptional pair.
#pragma once
#include "graph23.hpp"
namespace colored {
using namespace g23;
inline int marked_vertices=2;
inline bool individually_marked=false;
using CKey=std::array<std::uint64_t,8>;
struct CHash{std::size_t operator()(const CKey& k)const{
    Key a{k[0],k[1],k[2],k[3]},b{k[4],k[5],k[6],k[7]};return Hash{}(a)^(Hash{}(b)*0x9e3779b97f4a7c15ULL);}};
std::string encode4(const CKey& k){Key a,b;std::copy_n(k.begin(),4,a.begin());std::copy_n(k.begin()+4,4,b.begin());return encode(a)+encode(b);}
CKey decode4(const std::string& s){if(s.size()!=128)throw std::invalid_argument("edge code");auto a=decode(s.substr(0,64)),b=decode(s.substr(64));CKey k;std::copy(a.begin(),a.end(),k.begin());std::copy(b.begin(),b.end(),k.begin()+4);return k;}
constexpr int values[]={-1,3,-5,7};
struct Graph4{
    int n;std::array<Mask,limit> lo{},hi{};
    Graph4(int n,const CKey& code):n(n){
        for(int i=0,e=0;i<n;i++)for(int j=0;j<i;j++,e++){
            int x=int((code[e/64]>>(e%64))&1)+2*int((code[4+e/64]>>(e%64))&1);set(i,j,x);
        }
    }
    int color(int i,int j)const{return int((lo[i]>>j)&1)+2*int((hi[i]>>j)&1);}
    int gram(int i,int j)const{return i==j?23:values[color(i,j)];}
    void set(int i,int j,int x){auto one=[&](auto& r,bool on){if(on){r[i]|=bit(j);r[j]|=bit(i);}else{r[i]&=~bit(j);r[j]&=~bit(i);}};one(lo,x&1);one(hi,x&2);}
    CKey key(const std::vector<int>& order)const{
        CKey k{};for(int i=0,t=0;i<n;i++)for(int j=0;j<i;j++,t++){
            int c=color(order[i],order[j]);auto b=std::uint64_t(1)<<(t%64);
            if(c&1)k[t/64]|=b;if(c&2)k[4+t/64]|=b;
        }return k;
    }
    std::vector<std::vector<int>> twins(int omit=-1)const{
        std::vector<std::vector<int>> out;Mask allowed=(bit(n)-1)&~(omit<0?0:bit(omit));
        Mask todo=allowed;
        while(todo){int p=__builtin_ctz(todo);todo^=bit(p);std::vector<int> a{p};
            // Marked and unmarked vertices are never interchanged. Treat both marked vertices as singletons.
            if(p>=marked_vertices)for(Mask q=todo;q;q&=q-1){
                int j=__builtin_ctz(q);
                if(!(((lo[p]^lo[j])|(hi[p]^hi[j]))&allowed&~(bit(p)|bit(j)))){a.push_back(j);todo^=bit(j);}
            }out.push_back(std::move(a));
        }return out;
    }
};
struct CCanon {
    const Graph4& g;std::vector<std::vector<int>> b;int n;std::array<std::array<Mask,4>,limit> a{};
    bool has=false;CKey best{};using Cells=std::vector<std::vector<int>>;
    explicit CCanon(const Graph4& o):g(o),b(g.twins()),n(int(b.size())){
        std::map<int,std::vector<int>> cols;for(int i=0;i<n;i++){
            auto& t=b[i];int c=i<marked_vertices?(individually_marked?i:0):marked_vertices+int(t.size())*4+(t.size()>1?g.color(t[0],t[1]):0);
            cols[c].push_back(i);for(int j=0;j<i;j++){int z=g.color(t[0],b[j][0]);a[i][z]|=bit(j);a[j][z]|=bit(i);}
        }Cells cells;for(auto& c:cols)cells.push_back(c.second);visit(cells);
    }
    void visit(Cells cells){
        for(;;){
            std::vector<Mask> masks;for(auto& t:cells){Mask m=0;for(int i:t)m|=bit(i);masks.push_back(m);}Cells next;
            for(auto& t:cells){if(t.size()==1){next.push_back(t);continue;}
                std::map<std::vector<int>,std::vector<int>> div;
                for(int i:t){std::vector<int> sig;for(Mask m:masks)for(int z=1;z<4;z++)sig.push_back(count(a[i][z]&m));div[sig].push_back(i);}
                for(auto& d:div)next.push_back(std::move(d.second));
            }
            if(next.size()==cells.size())break;cells=std::move(next);
        }
        int c=-1;for(int i=0;i<int(cells.size());i++)if(cells[i].size()>1&&(c<0||cells[i].size()<cells[c].size()))c=i;
        if(c<0){std::vector<int> order;for(auto& t:cells)for(int v:b[t[0]])order.push_back(v);auto k=g.key(order);if(!has||k<best){has=true;best=k;}return;}
        auto old=cells[c];std::vector<int> tried;
        for(int v:old){
            bool redundant=false;for(int w:tried){Mask diff=0;for(int z=1;z<4;z++)diff|=a[v][z]^a[w][z];if(!(diff&~(bit(v)|bit(w)))){redundant=true;break;}}
            if(redundant)continue;tried.push_back(v);auto ns=cells;ns[c]={v};auto rest=old;rest.erase(std::find(rest.begin(),rest.end(),v));ns.insert(ns.begin()+c+1,rest);visit(std::move(ns));
        }
    }
};
}
