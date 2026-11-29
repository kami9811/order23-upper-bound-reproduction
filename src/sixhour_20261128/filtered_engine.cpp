// Hybrid reverse search. Sufficiently close to the cutoff an oriented child can
// differ from its twin parent in at most two positions. Generate those edits directly.
#include "../row_bounds/sparse_restore.hpp"
#include "../row_bounds/exact_key_index.hpp"
#ifdef MAXDET_DIRECTED_BOUND
#include "directed_border.hpp"
#endif
#ifdef MAXDET_MONOTONE
#include "monotone_border.hpp"
#endif
#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <thread>
using namespace comp;
namespace fs=std::filesystem;
struct Worker {
    Cache borders;
    ProfileCache profiles;
#ifdef MAXDET_MONOTONE
    monotone::Local local;
#endif
    sparse_restore::Cache derivatives;
    std::unordered_map<Key,bool,Hash> viable;
    I cut;
    Worker(I threshold,I cap):borders(6*cap-threshold,cap),cut(threshold){}
    int depth(I h,I small,bool marked)const{
        I gap=h-5*small,p=5*h+5*gap;
        if(gap<=0 || 17*W(p-cut)<=3*W(gap))return 0;
        int offset=marked?24:20;
        for(int k=2;k<=3;++k)if((offset+3*k)*W(p-cut)<=4*W(k)*gap)return k-1;
        return 3;
    }
    bool eligible(const Key& k){
        if(viable.size()>180000)viable.clear();
        auto it=viable.find(k);if(it!=viable.end())return it->second;
        Graph g(22,k);auto [h,m]=profiles.core_minimum(g);
        bool v=depth(h,m,g.weighted_pair)>0;
#ifdef MAXDET_MONOTONE
        if(v)v=monotone::passes(h,m,cut,local.certificate(g));
#endif
        viable.emplace(k,v);return v;
    }
    void sparse(const Graph& g,int limit,Output& o){
        sparse_restore::Core a(g,derivatives);
        for(int y=0;y<22;++y){
            if(g.protected_vertex(y))continue;
            I gap=a.h-5*a.diag[y],parent=5*a.h+5*gap;
            int hops=depth(a.h,a.diag[y],g.weighted_pair);
            if(!hops)continue;
            if(hops>limit)throw std::logic_error("nonmonotone support bound");
            Row signs{},single{};
            for(int i=0;i<22;++i){signs[i]=g.edge(y,i)?-1:1;single[i]=10*signs[i]*a.K[y][i]-a.diag[i];}
            auto add=[&](Mask edits,I gain,I w){
                ++o.nodes;I d=parent+gain;
                if(gain>=0 || d<=cut || W(d)*a.diag[y]+W(w)*w>W(a.h)*a.h)return;
                Graph child=g;child.n=23;Mask adj=(g.rows[y]|bit(y))^edits;
                for(Mask z=adj;z;z&=z-1)child.set(22,__builtin_ctz(z),true);
                auto parts=borders.split(child);
                // Resolved a true ascent. Additional valid orientations are harmless.
                ++o.above;auto key=pack(parts);if(!borders.fired.insert(key).second)return;
                ++o.kept;I s=sqrt_int(d);if(s*s==d)o.squares.emplace_back(key,d);
                successors(borders,parts,o,d);
            };
            for(int i=0;i<22;++i)if(i!=y){
                I w=gap+signs[i]*a.K[y][i];
                add(bit(i),single[i],w);
                if(hops<2)continue;
                for(int j=0;j<i;++j)if(j!=y){
                    add(bit(i)|bit(j),single[i]+single[j]-2*signs[i]*signs[j]*a.K[i][j],
                        w+signs[j]*a.K[y][j]);
                }
            }
        }
    }
    void expand(const Key& key,bool force,Output& o){
        borders.bound_memory();
        Graph g(22,key);auto [h,m]=profiles.core_minimum(g);
        int level=depth(h,m,g.weighted_pair);
        if(force)Search(borders,g,cut,true,o);
        #ifdef MAXDET_MONOTONE
        else if(level)monotone::Border(borders,g,cut,o,derivatives,h);
#else
        else if(level==3){
            I gap=h-5*m,ceiling=I(5*W(h)+5*W(gap)-(3*W(gap)+16)/17);
#ifdef MAXDET_DIRECTED_BOUND
            directed::Border(borders,g,cut,o,ceiling,derivatives,h);
#else
            Search(borders,g,cut,false,o,ceiling);
#endif
        }
        else if(level)sparse(g,level,o);
#endif
        o.core.erase(std::remove_if(o.core.begin(),o.core.end(),[&](auto& k){return !eligible(k);}),o.core.end());
    }
};
int main(int argc,char**argv){
    if(argc!=6)return 2;
    I cut=std::stoll(argv[1]),cap=std::stoll(argv[2]);
    fs::path dir=argv[3];int threads=std::stoi(argv[4]),seconds=std::stoi(argv[5]);
    auto end=std::chrono::steady_clock::now()+std::chrono::seconds(seconds);
    std::vector<std::unique_ptr<Worker>> w;for(int i=0;i<threads;++i)w.push_back(std::make_unique<Worker>(cut,cap));
    std::unordered_set<Key,Hash> forced,squares;KeyIndex pool;I score;std::string word;
    std::ifstream corelog(dir/"cores.txt");while(corelog>>word)pool.insert(decode(word));
    std::ifstream sql(dir/"squares.txt");while(sql>>score>>word)squares.insert(decode(word));
    std::ofstream cores(dir/"cores.txt",std::ios::app),sq(dir/"squares.txt",std::ios::app);
    auto push=[&](Key k){if(pool.insert(k))cores<<encode(k)<<'\n';};
    auto square=[&](Key k,I v){if(squares.insert(k).second)sq<<v<<' '<<encode(k)<<'\n';};
    int n;
    while(std::cin>>n>>score>>word){
        Graph g(n,decode(word));auto parts=w[0]->borders.split(g);auto key=pack(parts);
        if(n==22){forced.insert(key);push(key);continue;}
        if(n!=23 || score<=cut)throw std::logic_error("seed");
        I d=sqrt_int(score);if(d*d==score)square(key,score);
        Output out;successors(w[0]->borders,parts,out);
        for(const auto& k:out.core)if(w[0]->eligible(k))push(k);
        w[0]->borders.bound_memory();
    }
    size_t cursor=0;I nodes=0,above=0,kept=0;
    std::ifstream old(dir/"cursor.txt");if(old)old>>cursor>>nodes>>above>>kept;
    if(cursor>pool.size())throw std::logic_error("cursor");
    auto stamp=std::chrono::steady_clock::now();
    auto checkpoint=[&](){
        cores.flush();sq.flush();std::ofstream f(dir/"cursor.tmp");
        f<<cursor<<' '<<nodes<<' '<<above<<' '<<kept<<' '<<pool.size()<<' '<<squares.size()<<'\n';
        f.close();fs::rename(dir/"cursor.tmp",dir/"cursor.txt");
    };
    while(cursor<pool.size() && std::chrono::steady_clock::now()<end && !fs::exists(dir/"STOP")){
        size_t count=std::min<size_t>(1024,pool.size()-cursor);std::atomic<size_t> next{0};
        std::vector<Output> outputs(count);
        auto batch=[&](int i){for(;;){auto n=next.fetch_add(1);if(n>=count)break;auto& k=pool[cursor+n];w[i]->expand(k,forced.count(k),outputs[n]);}};
        std::vector<std::thread> crew;for(int i=1;i<threads;++i)crew.emplace_back(batch,i);
        batch(0);for(auto& t:crew)t.join();
        for(auto& o:outputs){
            for(auto k:o.core)push(k);for(auto [k,v]:o.squares)square(k,v);
            nodes+=o.nodes;above+=o.above;kept+=o.kept;
        }
        cursor+=count;
        if(std::chrono::steady_clock::now()-stamp>std::chrono::seconds(4)){checkpoint();stamp=std::chrono::steady_clock::now();}
    }
    checkpoint();std::cout<<cursor<<' '<<pool.size()<<' '<<squares.size()<<'\n';
    return 0;
}
