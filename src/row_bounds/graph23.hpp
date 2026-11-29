// Finite binary Gram matrices, invertible vertex relabellings, and exact fraction-free bordering.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace g23 {
using I=std::int64_t;
using W=__int128_t;
using Mask=std::uint32_t;
constexpr int limit=23;
#ifdef MAXDET_WEIGHING_RUNS
constexpr int run_count=MAXDET_WEIGHING_RUNS;
#else
constexpr int run_count=23;
#endif
inline Mask bit(int i){return Mask(1)<<i;}
inline int count(Mask m){return __builtin_popcount(m);}
using Key=std::array<std::uint64_t,4>;
struct Hash{
    std::size_t operator()(const Key& k)const{
        std::uint64_t h=0x9e3779b97f4a7c15ULL;
        for(auto w:k){w^=w>>30;w*=0xbf58476d1ce4e5b9ULL;w^=w>>27;w*=0x94d049bb133111ebULL;h^=w+(h<<6)+(h>>2);}
        return h;
    }
};
std::string encode(const Key& k){std::ostringstream s;s<<std::hex<<std::setfill('0');for(auto x:k)s<<std::setw(16)<<x;return s.str();}
Key decode(const std::string& s){if(s.size()!=64)throw std::invalid_argument("invalid graph code");Key k;for(int i=0;i<4;i++)k[i]=std::stoull(s.substr(i*16,16),nullptr,16);return k;}
#ifdef MAXDET_FIXED_CORNER
inline int active_corner_size=0;
inline int active_corner_values[6][6]{};
#endif
struct Graph{
    int n;std::array<Mask,limit> rows{};
    bool weighted_pair=false;
    bool protected_vertex(int i) const {
#ifdef MAXDET_FIXED_PAIR
        return i<2;
#elif defined(MAXDET_FIXED_CORNER)
        return i<active_corner_size;
#elif defined(MAXDET_WEIGHTED_EDGE)
        return weighted_pair&&i<2;
#else
        return false;
#endif
    }
    int coefficient(int i,int j) const {
#ifdef MAXDET_WEIGHTED_EDGE
        if(weighted_pair&&i+j==1)return (MAXDET_WEIGHTED_EDGE+1)/4;
#endif
        return int(edge(i,j));
    }
    explicit Graph(int size):n(size){}
    Graph(int size,const Key& k):n(size){
#ifdef MAXDET_WEIGHTED_EDGE
        weighted_pair=bool(k[3]>>63);
#endif
#ifdef MAXDET_PACKED_ROWS
        for(int i=1,pos=0;i<n;pos+=i,i++){
            int word=pos/64,shift=pos%64;auto v=k[word]>>shift;
            if(shift+i>64)v|=k[word+1]<<(64-shift);
            rows[i]=Mask(v)&(bit(i)-1);
            for(Mask b=rows[i];b;b&=b-1)rows[__builtin_ctz(b)]|=bit(i);
        }
#else
        for(int i=0,t=0;i<n;i++)for(int j=0;j<i;j++,t++)if(k[t/64]>>(t%64)&1)set(i,j,true);
#endif
    }
    bool edge(int i,int j)const{return (rows[i]>>j)&1;}
    int gram(int i,int j)const{
#ifdef MAXDET_FIXED_PAIR
        if(i+j==1)return MAXDET_FIXED_PAIR;
#elif defined(MAXDET_FIXED_CORNER)
        if(i!=j&&i<active_corner_size&&j<active_corner_size)return active_corner_values[i][j];
#endif
        return i==j?run_count:4*coefficient(i,j)-1;
    }
    void set(int i,int j,bool value){
        if(value){rows[i]|=bit(j);rows[j]|=bit(i);}
        else{rows[i]&=~bit(j);rows[j]&=~bit(i);}
    }
    Key key(const std::vector<int>& order)const{
        Key k{};if(weighted_pair)k[3]|=std::uint64_t(1)<<63;int t=0;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++,t++)if(edge(order[i],order[j]))k[t/64]|=std::uint64_t(1)<<(t%64);
        return k;
    }
    std::vector<std::vector<int>> twins(int omit=-1)const{
        std::vector<std::vector<int>> groups;Mask allowed=(bit(n)-1)&~(omit<0?0:bit(omit)),todo=allowed;
        while(todo){
            int i=__builtin_ctz(todo);todo^=bit(i);std::vector<int> g{i};
if(protected_vertex(i)){groups.push_back(g);continue;}
            for(Mask q=todo;q;q&=q-1){
                int j=__builtin_ctz(q);
                if(!((rows[i]^rows[j])&allowed&~(bit(i)|bit(j)))){g.push_back(j);todo^=bit(j);}
            }
            groups.push_back(std::move(g));
        }
        return groups;
    }
};
struct Canonical {
    const Graph& g;std::vector<std::vector<int>> groups;
    int n;std::array<Mask,limit> adj{};std::vector<int> best_order;Key best{};bool has=false;
    using Cells=std::vector<std::vector<int>>;
    explicit Canonical(const Graph& x):g(x),groups(x.twins()),n(int(groups.size())){
        std::map<int,std::vector<int>> colors;
        for(int i=0;i<n;i++){
            auto& a=groups[i];int color=int(a.size())*2+(a.size()>1&&g.edge(a[0],a[1]));
if(g.protected_vertex(a[0])){
#ifdef MAXDET_FIXED_CORNER
                color=a[0]-active_corner_size;
#else
                color=0;
#endif
            }
            colors[color].push_back(i);
            for(int j=0;j<i;j++)if(g.edge(a[0],groups[j][0])){adj[i]|=bit(j);adj[j]|=bit(i);}
        }
        Cells cells;for(auto& z:colors)cells.push_back(z.second);visit(cells);
    }
    void refine(Cells& cells)const{
        while(true){
            std::vector<Mask> masks;for(auto& c:cells){Mask m=0;for(int i:c)m|=bit(i);masks.push_back(m);}
            Cells next;bool split=false;
            for(auto& c:cells){
                if(c.size()==1){next.push_back(c);continue;}
                std::map<std::vector<int>,std::vector<int>> parts;
                for(int i:c){std::vector<int> sig;for(auto m:masks)sig.push_back(count(adj[i]&m));parts[sig].push_back(i);}
                split|=parts.size()>1;for(auto& z:parts)next.push_back(std::move(z.second));
            }
            cells=std::move(next);if(!split)return;
        }
    }
    void visit(Cells cells){
        refine(cells);int chosen=-1;
        for(int i=0;i<int(cells.size());i++)if(cells[i].size()>1&&(chosen<0||cells[i].size()<cells[chosen].size()))chosen=i;
        if(chosen<0){
            std::vector<int> order;for(auto& c:cells)for(int j:groups[c[0]])order.push_back(j);
            auto k=g.key(order);if(!has||k<best){best=k;best_order=std::move(order);has=true;}return;
        }
        auto c=cells[chosen];std::vector<int> tried;
        for(int v:c){
            bool redundant=false;
            for(int w:tried)if(!((adj[v]^adj[w])&~(bit(v)|bit(w)))){redundant=true;break;}
            if(redundant)continue;
            tried.push_back(v);auto cc=cells;cc[chosen]={v};
            auto rest=c;rest.erase(std::find(rest.begin(),rest.end(),v));cc.insert(cc.begin()+chosen+1,rest);visit(std::move(cc));
        }
    }
};
using Row=std::array<I,limit>;
using Square=std::array<Row,limit>;
struct Factors{
    int n=0;I d=4;Square co{}; // d=det(G)/4^(n-1), co=4*d*inverse(G)
    void add(const Row& v){
        Row w{};W quad=0;
        for(int i=0;i<n;i++){
            W sum=0;for(int j=0;j<n;j++)sum+=W(co[i][j])*v[j];
            if(sum%4)throw std::logic_error("border divisibility");
            w[i]=I(sum/4);quad+=W(w[i])*v[i];
        }
        W raw=run_count*W(d)-quad;if(raw<=0||raw%4)throw std::logic_error("invalid positive border");
        I next=I(raw/4);
        for(int i=0;i<n;i++){
            for(int j=0;j<=i;j++){
                W z=W(next)*co[i][j]+W(w[i])*w[j];
                if(z%d)throw std::logic_error("adjugate divisibility");
                co[i][j]=co[j][i]=I(z/d);
            }
            co[i][n]=co[n][i]=-w[i];
        }
        co[n][n]=d;d=next;n++;
    }
    template<class Matrix> void append(const Matrix& g,const std::vector<int>& order,int vertex){
        Row v{};for(int j=0;j<n;j++)v[j]=g.gram(order[j],vertex);add(v);
    }
};
}
