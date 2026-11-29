// All possible columns of X from X X^T=G, with optional exact orthogonal-clique lifting.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <map>
#include <functional>
#include <stdexcept>
#include <vector>
using namespace std;
using I=int64_t;constexpr int n=23;
using Col=array<I,n>;
using Bits=vector<uint64_t>;
struct Column{uint32_t mask;Col dual;};
I signed_sum(const Col& v,uint32_t mask){I z=0;for(int i=0;i<n;i++)z+=(mask>>i&1)?-v[i]:v[i];return z;}
bool test(const Bits& v,int i){return (v[i/64]>>(i%64))&1;}
void clear(Bits& v,int i){v[i/64]&=~(uint64_t(1)<<(i%64));}
int first(const Bits& x){
    for(size_t i=0;i<x.size();i++)if(x[i])return int(64*i+__builtin_ctzll(x[i]));
    return -1;
}
struct Clique{
    vector<Bits> adj;vector<int> path;I nodes=0,limit;bool incomplete=false;
    explicit Clique(vector<Bits> g,I cap):adj(std::move(g)),limit(cap){}
    bool run(Bits vertices){
        if(path.size()==n)return true;
        if(++nodes>limit){incomplete=true;return false;}
        vector<int> order,colors;
        Bits remaining=vertices;int color=0;
        while(first(remaining)>=0){
            ++color;Bits avail=remaining;
            while(true){
                int v=first(avail);if(v<0)break;
                order.push_back(v);colors.push_back(color);clear(remaining,v);clear(avail,v);
                for(size_t i=0;i<avail.size();i++)avail[i]&=~adj[v][i];
            }
        }
        for(int j=int(order.size())-1;j>=0;j--){
            if(int(path.size())+colors[j]<n)return false;
            int v=order[j];path.push_back(v);
            Bits next=vertices;for(size_t i=0;i<next.size();i++)next[i]&=adj[v][i];
            if(run(std::move(next)))return true;
            path.pop_back();if(incomplete)return false;clear(vertices,v);
        }
        return false;
    }
};
int main(int argc,char**argv){
    if(argc!=2&&argc!=4&&(argc!=3||(string(argv[2])!="relations"&&string(argv[2])!="typecount")))return 2;I limit=stoll(argv[1]),den;
    if(!(cin>>den)||den<=0)return 2;
    array<Col,n> m{};I sumabs=0;
    for(auto& r:m)for(I& v:r){
        if(!(cin>>v))return 2;
        if(v>INT64_MAX/1024||v<-INT64_MAX/1024||sumabs>INT64_MAX/8-abs(v))throw overflow_error("quadratic form");
        sumabs+=abs(v);
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(m[i][j]!=m[j][i])return 2;
    if(argc==3&&string(argv[2])=="typecount"){
        int k;cin>>k;vector<vector<int>> groups(k);vector<int> size(k),sums(k);
        for(int i=0;i<k;i++){uint32_t mask;cin>>mask;for(int j=0;j<n;j++)if(mask>>j&1)groups[i].push_back(j);size[i]=int(groups[i].size());}
        vector<I> diag(k);vector<vector<I>> cross(k,vector<I>(k));I constant=0;
        for(int i=0;i<k;i++){
            int u=groups[i][0];diag[i]=size[i]>1?m[u][groups[i][1]]:0;
            constant+=size[i]*(m[u][u]-diag[i]);
            for(int j=0;j<i;j++)cross[i][j]=2*m[u][groups[j][0]];
        }
        array<array<int,24>,24> bin{};for(int i=0;i<=23;i++){bin[i][0]=bin[i][i]=1;for(int j=1;j<i;j++)bin[i][j]=bin[i-1][j-1]+bin[i-1][j];}
        I count=0;
        function<void(int,I,I,bool)> visit=[&](int i,I q,I mult,bool positive){
            if(count>=23)return;
            if(i==k){if(q==den)count+=mult;return;}
            I linear=0;for(int j=0;j<i;j++)linear+=cross[i][j]*sums[j];
            for(int t=-size[i];t<=size[i];t+=2){
                if(!positive&&t<0)continue;sums[i]=t;
                visit(i+1,q+t*(linear+t*diag[i]),mult*bin[size[i]][(size[i]+t)/2],positive||t>0);
            }
        };
        visit(0,constant,1,false);cout<<"typecount "<<count<<'\n';return 0;
    }
    Col dual{};for(int i=0;i<n;i++)dual[i]=signed_sum(m[i],0);
    I quad=signed_sum(dual,0);
    vector<Column> cols;
    for(uint32_t s=0;s<(1u<<22);s++){
        uint32_t mask=(s^(s>>1))<<1;
        if(s){
            int j=1+__builtin_ctz(s);int change=(mask>>j&1)?-2:2;
            quad+=2*change*dual[j]+4*m[j][j];
            for(int i=0;i<n;i++)dual[i]+=change*m[j][i];
        }
        if(!(s%65536)){
            for(int i=0;i<n;i++)if(dual[i]!=signed_sum(m[i],mask))throw logic_error("Gray update");
            if(signed_sum(dual,mask)!=quad)throw logic_error("quadratic update");
        }
        if(quad==den)cols.push_back({mask,dual});
    }
    // Independently expand c=1-2*indicator(S), with S split into two eleven-bit masks.
    // This check never updates a signed quadratic form between adjacent candidates.
    constexpr int half=2048;
    array<I,half> left{},right{},cross{};
    auto partial=[&](int offset,array<I,half>& costs){
        for(int mask=1;mask<half;mask++){
            int bit=__builtin_ctz(unsigned(mask)),i=offset+bit,rest=mask&(mask-1);
            I interactions=0;
            for(int j=0;j<11;j++)if((rest>>j)&1)interactions+=m[i][offset+j];
            costs[mask]=costs[rest]+4*(m[i][i]-signed_sum(m[i],0))+8*interactions;
        }
    };
    partial(1,left);partial(12,right);
    I base=0;for(int i=0;i<n;i++)base+=signed_sum(m[i],0);
    vector<uint32_t> check_masks;
    for(int lo=0;lo<half;lo++){
        I offsets[11]{};
        for(int j=0;j<11;j++)for(int i=0;i<11;i++)if(lo>>i&1)offsets[j]+=8*m[i+1][j+12];
        for(int hi=0;hi<half;hi++){
            if(hi)cross[hi]=cross[hi&(hi-1)]+offsets[__builtin_ctz(unsigned(hi))];
            if(base+left[lo]+right[hi]+cross[hi]==den)check_masks.push_back((uint32_t(hi)<<12)|(lo<<1));
        }
    }
    vector<uint32_t> gray_masks;for(const auto& c:cols)gray_masks.push_back(c.mask);
    sort(gray_masks.begin(),gray_masks.end());sort(check_masks.begin(),check_masks.end());
    if(gray_masks!=check_masks)throw logic_error("independent column set differs");
    cout<<"eligible "<<cols.size()<<' '<<(1u<<22)<<'\n';
    if(argc==3){
        int ng;cin>>ng;vector<uint32_t> group(ng);
        for(auto& g:group)cin>>g;if(!cin)return 2;
        map<vector<int>,int> types;vector<int> type_of,examples;
        for(size_t i=0;i<cols.size();i++){
            vector<int> sums;int orient=0;
            for(auto g:group){
                int val=__builtin_popcount(g)-2*__builtin_popcount(cols[i].mask&g);
                if(!orient&&val)orient=val>0?1:-1;sums.push_back(val);
            }
            for(int& val:sums)val*=orient;
            int next=int(types.size());auto [where,added]=types.emplace(sums,next);
            if(added){examples.push_back(int(i));cout<<"type "<<next;for(int u:sums)cout<<' '<<u;cout<<'\n';}
            type_of.push_back(where->second);
        }
        for(size_t q=0;q<examples.size();q++){
            vector<int> count(types.size(),0);const auto& c=cols[examples[q]];
            for(size_t j=0;j<cols.size();j++)if(!signed_sum(c.dual,cols[j].mask))count[type_of[j]]++;
            cout<<"links "<<q;for(int u:count)cout<<' '<<u;cout<<'\n';
        }
        return 0;
    }
    if(cols.size()<n){cout<<"result excluded 0 0\n";return 0;}
    if(cols.size()>9000){cout<<"result incomplete 0 0\n";return 0;}
    size_t size=(cols.size()+63)/64;
    vector<Bits> adj(cols.size(),Bits(size));I edges=0;
    for(size_t i=0;i<cols.size();i++)for(size_t j=0;j<i;j++){
        if(!signed_sum(cols[i].dual,cols[j].mask)){
            adj[i][j/64]|=uint64_t(1)<<(j%64);adj[j][i/64]|=uint64_t(1)<<(i%64);edges++;
        }
    }
    Bits all(size,~uint64_t(0));if(cols.size()%64)all.back()=(uint64_t(1)<<(cols.size()%64))-1;
    if(argc==4){
        int repetitions=stoi(argv[2]);mt19937_64 rng(stoull(argv[3]));int successes=0;
        for(int sample=0;sample<repetitions;sample++){
            Clique search(adj,limit);Bits candidates=all;int prefix=2+int(rng()%12);
            for(int depth=0;depth<prefix;depth++){
                int size=0;for(auto x:candidates)size+=__builtin_popcountll(x);
                if(!size)break;int rank=int(rng()%size),v=-1;
                for(size_t i=0;i<candidates.size();i++){
                    auto b=candidates[i];int count=__builtin_popcountll(b);
                    if(rank>=count){rank-=count;continue;}
                    while(rank--)b&=b-1;v=int(64*i+__builtin_ctzll(b));break;
                }
                search.path.push_back(v);
                for(size_t i=0;i<candidates.size();i++)candidates[i]&=adj[v][i];
            }
            if(search.run(candidates)){
                successes++;cout<<"design "<<sample;
                for(int i:search.path)cout<<' '<<cols[i].mask;cout<<'\n';
            }
        }
        cout<<"sampled "<<repetitions<<' '<<successes<<'\n';return 0;
    }
    Clique search(std::move(adj),limit);bool ok=search.run(all);
    cout<<"result "<<(ok?"realized":search.incomplete?"incomplete":"excluded")<<' '<<search.nodes<<' '<<edges;
    if(ok)for(int i:search.path)cout<<' '<<cols[i].mask;
    cout<<'\n';
}
