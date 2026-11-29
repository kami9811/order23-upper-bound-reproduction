// Continue an immutable core journal with exact shared-word interning. The
// hash table is only an index: every equality checks all four original words.
#define main filtered_original_main
#include "filtered_engine.cpp"
#undef main
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
struct TwoHash {
    size_t operator()(const std::array<uint64_t,2>& a)const{return a[0]^(a[1]+0x9e3779b97f4a7c15ULL+(a[0]<<7)+(a[0]>>3));}
};
class Interned {
    struct Entry{uint64_t first;uint32_t middle,end;};
    static constexpr size_t shift=16,block=size_t(1)<<shift;
    std::vector<std::unique_ptr<Entry[]>> entries;
    std::vector<uint64_t> middle;
    std::vector<std::array<uint64_t,2>> tails;
    std::unordered_map<uint64_t,uint32_t> m_ids;
    std::unordered_map<std::array<uint64_t,2>,uint32_t,TwoHash> t_ids;
    std::vector<uint32_t> slots;size_t used=0;
    const Entry& at(size_t i)const{return entries[i>>shift][i&(block-1)];}
    size_t find(const Key& k)const{
        size_t p=Hash{}(k)&(slots.size()-1);
        while(slots[p]){
            const auto& e=at(slots[p]-1);
            if(e.first==k[0]&&middle[e.middle]==k[1]&&tails[e.end][0]==k[2]&&tails[e.end][1]==k[3])break;
            p=(p+1)&(slots.size()-1);
        }return p;
    }
public:
    Interned(size_t n){size_t m=1024;while(3*m/4<n)m*=2;slots.resize(m);}
    size_t size()const{return used;}
    bool contains(const Key& k)const{return bool(slots[find(k)]);}
    uint32_t position(const Key& k)const{return slots[find(k)];}
    Key key(size_t i)const{const auto& e=at(i);auto p=tails[e.end];return {e.first,middle[e.middle],p[0],p[1]};}
    bool add(const Key& k){
        if(used>=UINT32_MAX-1)throw std::overflow_error("index");
        if(4*(used+1)>3*slots.size()){
            slots.assign(2*slots.size(),0);for(size_t i=0;i<used;i++)slots[find(key(i))]=uint32_t(i+1);
        }
        auto p=find(k);if(slots[p])return false;
        auto m=m_ids.emplace(k[1],middle.size());if(m.second)middle.push_back(k[1]);auto mid=m.first->second;
        std::array<uint64_t,2> t{k[2],k[3]};auto q=t_ids.emplace(t,tails.size());if(q.second)tails.push_back(t);auto tail=q.first->second;
        if(!(used&(block-1)))entries.emplace_back(std::make_unique<Entry[]>(block));
        entries[used>>shift][used&(block-1)]={k[0],mid,tail};slots[p]=uint32_t(++used);return true;
    }
    void stats(std::ostream& o)const{o<<used<<' '<<middle.size()<<' '<<tails.size();}
};
Key quick(const char* s){
    Key k{};for(int i=0;i<64;i++){unsigned x=(s[i]>='a'?s[i]-'a'+10:s[i]-'0');if(x>15)throw std::logic_error("hex");k[i/16]=(k[i/16]<<4)|x;}
    if(s[64]!='\n')throw std::logic_error("line");return k;
}
#ifndef MAXDET_RANKED
int main(int argc,char**argv){
    if(argc!=8)return 2;using C=std::chrono::steady_clock;
    fs::path src=argv[1],out=argv[2];I cut=std::stoll(argv[3]),cap=std::stoll(argv[4]);
    int threads=std::stoi(argv[5]),sec=std::stoi(argv[6]),control=std::stoi(argv[7]);auto end=C::now()+std::chrono::seconds(sec);
    size_t cur,nsource,nsq;I fn,fa,fk;std::ifstream info(src/"cursor.txt");if(!(info>>cur>>fn>>fa>>fk>>nsource>>nsq))return 3;
    if(control)cur=0;
    auto source=src/"cores.txt";size_t size=fs::file_size(source);if(size!=65*nsource)return 4;
    int fd=open(source.c_str(),O_RDONLY);if(fd<0)return 5;
    auto mem=(const char*)mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,0);if(mem==MAP_FAILED)return 6;
    Interned pool(nsource);for(size_t i=0;i<nsource;i++)if(!pool.add(quick(mem+65*i)))throw std::logic_error("duplicate source core");
    munmap((void*)mem,size);close(fd);
    std::string key;I v;std::ifstream prior(out/"extra-cores.txt");while(prior>>key)if(!pool.add(decode(key)))throw std::logic_error("duplicate tail");
    std::ofstream cores(out/"extra-cores.txt",std::ios::app),sq(out/"squares.txt",std::ios::app);
    std::unordered_set<Key,Hash> squares,forced;
    if(!control){std::ifstream input(src/"squares.txt");while(input>>v>>key)squares.insert(decode(key));if(squares.size()!=nsq)return 7;}
    {std::ifstream input(out/"squares.txt");while(input>>v>>key)squares.insert(decode(key));}
    std::vector<std::unique_ptr<Worker>> w;for(int i=0;i<threads;i++)w.emplace_back(std::make_unique<Worker>(cut,cap));
    auto add=[&](const Key& k){if(pool.add(k))cores<<encode(k)<<'\n';};
    auto square=[&](const Key& k,I v){if(squares.insert(k).second)sq<<v<<' '<<encode(k)<<'\n';};
    int n;while(std::cin>>n>>v>>key){
        auto p=w[0]->borders.split(Graph(n,decode(key)));auto k=pack(p);
        if(n==22){forced.insert(k);if(!pool.contains(k))throw std::logic_error("missing forced root");}
        else if(n==23){I d=sqrt_int(v);if(d*d==v)square(k,v);Output o;successors(w[0]->borders,p,o);for(auto& t:o.core)if(!pool.contains(t)&&w[0]->eligible(t))add(t);}
        else throw std::logic_error("seed size");w[0]->borders.bound_memory();
    }
    size_t source_cursor=cur;I nodes=0,above=0,kept=0;std::ifstream checkpoint(out/"cursor.txt");if(checkpoint)checkpoint>>cur>>nodes>>above>>kept;
    if(cur<source_cursor||cur>pool.size())throw std::logic_error("cursor");
    auto save=[&](){cores.flush();sq.flush();std::ofstream f(out/"cursor.tmp");f<<cur<<' '<<nodes<<' '<<above<<' '<<kept<<' '<<pool.size()<<' '<<squares.size()<<'\n';f.close();fs::rename(out/"cursor.tmp",out/"cursor.txt");};
    auto last=C::now();save();std::cerr<<"loaded ";pool.stats(std::cerr);std::cerr<<std::endl;
    while(cur<pool.size()&&C::now()<end&&!fs::exists(out/"STOP")){
        size_t batch=std::min<size_t>(2048,pool.size()-cur);std::vector<Output> res(batch);std::atomic<size_t> idx{0};
        auto work=[&](int id){auto& a=*w[id];for(;;){auto j=idx.fetch_add(1);if(j>=batch)break;Key k=pool.key(cur+j);Graph g(22,k);auto& o=res[j];a.borders.bound_memory();
            if(forced.count(k))Search(a.borders,g,cut,true,o);
            else{
                auto [h,m]=a.profiles.core_minimum(g);int level=a.depth(h,m,g.weighted_pair);
                if(level==3){I gap=h-5*m,ceiling=I(5*W(h)+5*W(gap)-(3*W(gap)+16)/17);
#ifdef MAXDET_DIRECTED_BOUND
                    directed::Border(a.borders,g,cut,o,ceiling,a.derivatives,h);
#else
                    Search(a.borders,g,cut,false,o,ceiling);
#endif
                }
                else if(level)a.sparse(g,level,o);
            }
            o.core.erase(std::remove_if(o.core.begin(),o.core.end(),[&](auto& t){return pool.contains(t)||!a.eligible(t);}),o.core.end());
        }};
        std::vector<std::thread> team;for(int i=1;i<threads;i++)team.emplace_back(work,i);work(0);for(auto& t:team)t.join();
        for(auto& o:res){for(auto& k:o.core)add(k);for(auto& p:o.squares)square(p.first,p.second);nodes+=o.nodes;above+=o.above;kept+=o.kept;}
        cur+=batch;if(C::now()-last>std::chrono::seconds(5)){save();last=C::now();}
    }
    save();std::cerr<<"end "<<cur<<' ';pool.stats(std::cerr);std::cerr<<std::endl;
}
#endif
