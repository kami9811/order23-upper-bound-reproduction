#include "graph4.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <unordered_set>
using namespace colored;
namespace fs=std::filesystem;
using Clock=std::chrono::steady_clock;
struct Option{std::array<int,4> cnt;int sum,squares;};
struct Slice{int len;I d,cap;std::vector<I> diag,off;std::vector<std::vector<I>> cross;};
struct Grow{
    const Graph4& g;int pivot;Mask sib;I cut,parent;
    std::vector<std::vector<int>> groups;
    std::vector<Slice> slices;std::vector<std::vector<Option>> opts;
    std::array<int,limit> idx{},sums{},sq{};
    std::vector<std::pair<I,CKey>> children;
    I work=0,leaves=0;
    Grow(const Graph4& x,int p,Mask siblings,I cutoff,I k,int colors):g(x),pivot(p),sib(siblings),cut(cutoff),parent(k),groups(g.twins(p)){
        std::sort(groups.begin(),groups.end(),[](auto& a,auto& b){return a.size()!=b.size()?a.size()>b.size():a[0]<b[0];});
        Factors f;std::vector<int> order,first;
        for(auto& a:groups){
            first.push_back(int(order.size()));for(int v:a){f.append(g,order,v);order.push_back(v);}
            int len=int(first.size());Slice s{len,f.d,0};s.cross.resize(len);
            for(int i=0;i<len;i++){
                int j=first[i];s.diag.push_back(f.co[j][j]);s.off.push_back(groups[i].size()>1?f.co[j][j+1]:0);
                for(int u=0;u<i;u++)s.cross[i].push_back(f.co[j][first[u]]);
            }
            slices.push_back(std::move(s));
            bool needed=false;for(int j:a)if(sib&bit(j))needed=true;
            int n=int(a.size());std::vector<Option> op;
            for(int d=0;d<=(colors>=4?n:0);d++)for(int c=0;c<=(colors>=3?n-d:0);c++)for(int b=0;b<=n-d-c;b++){
                int z=n-b-c-d;if(needed&&z==n)continue;
                op.push_back({{z,b,c,d},-z+3*b-5*c+7*d,z+9*b+25*c+49*d});
            }
            opts.push_back(std::move(op));
        }
        W margin=92*W(f.d)-16*W(cut);if(margin<=0)return;
        for(auto& s:slices){W c=(margin*s.d-1)/f.d;if(c>INT64_MAX)throw std::overflow_error("cut");s.cap=I(c);}
        visit(0);
    }
    void visit(int level){
        work++;auto& s=slices[level];W base=0,lin=0;
        for(int i=0;i<level;i++){
            base+=W(s.diag[i]-s.off[i])*sq[i]+W(s.off[i])*sums[i]*sums[i];
            for(int j=0;j<i;j++)base+=2*W(s.cross[i][j])*sums[i]*sums[j];
            lin+=2*W(s.cross[level][i])*sums[i];
        }
        for(int j=0;j<int(opts[level].size());j++){
            auto& o=opts[level][j];W v=base+W(s.diag[level]-s.off[level])*o.squares+(lin+W(s.off[level])*o.sum)*o.sum;
            if(v>s.cap)continue;idx[level]=j;sums[level]=o.sum;sq[level]=o.squares;
            if(level+1<int(slices.size())){visit(level+1);continue;}
            leaves++;W raw=92*W(s.d)-v;if(raw%16)throw std::logic_error("integrality");I score=I(raw/16);
            if(score<=cut)throw std::logic_error("cut");if(score>=parent)continue;
            Graph4 child=g;
            for(int t=0;t<int(groups.size());t++){
                auto& a=opts[t][idx[t]].cnt;int pos=0;
                for(int color=0;color<4;color++)for(int q=0;q<a[color];q++)child.set(pivot,groups[t][pos++],color);
            }
            children.emplace_back(score,CCanon(child).best);
        }
    }
};
struct Entry{CKey k;I d;};
int main(int argc,char** argv){
    if(argc!=6 && argc!=7)return 2;
    if(argc==7){marked_vertices=std::stoi(argv[6]);individually_marked=true;}
    const int n=std::stoi(argv[1]),colors=std::stoi(argv[5]);const I cut=std::stoll(argv[2]);fs::path base=argv[3];
    auto end=Clock::now()+std::chrono::seconds(std::stoi(argv[4]));
    std::vector<Entry> pool;std::unordered_set<CKey,CHash> seen;
    auto insert=[&](CKey k,I d){if(!seen.insert(k).second)return false;pool.push_back({k,d});return true;};
    std::ifstream input(base/"graphs.txt");I d;std::string s;
    while(input>>d>>s)insert(decode4(s),d);
    std::ofstream log(base/"graphs.txt",std::ios::app);
    while(std::cin>>d>>s)if(d>cut){Graph4 g(n,decode4(s));auto k=CCanon(g).best;if(insert(k,d))log<<d<<' '<<encode4(k)<<'\n';}
    std::size_t i=0;I nodes=0,leaves=0;std::ifstream prev(base/"cursor.txt");if(prev.good())prev>>i>>nodes>>leaves;
    if(i>pool.size())throw std::logic_error("journal");
    auto checkpoint=[&](std::size_t t){log.flush();std::ofstream o(base/"cursor.tmp");o<<t<<' '<<nodes<<' '<<leaves<<' '<<pool.size()<<'\n';o.close();fs::rename(base/"cursor.tmp",base/"cursor.txt");};
    auto mark=Clock::now();
    for(;i<pool.size();i++){
        if(Clock::now()>=end||fs::exists(base/"STOP"))break;
        Entry e=pool[i];Graph4 g(n,e.k);
        for(auto& a:g.twins())if(a[0]>=marked_vertices&&a.size()>1&&g.color(a[0],a[1])==1){
            Mask siblings=0;for(int t:a)if(t!=a[0])siblings|=bit(t);
            Grow grow(g,a[0],siblings,cut,e.d,colors);nodes+=grow.work;leaves+=grow.leaves;
            for(auto& [v,k]:grow.children)if(insert(k,v))log<<v<<' '<<encode4(k)<<'\n';
        }
        if(Clock::now()-mark>std::chrono::seconds(3)){checkpoint(i+1);mark=Clock::now();}
    }
    checkpoint(i);std::cout<<i<<' '<<pool.size()<<' '<<nodes<<' '<<leaves<<'\n';
}
