// Restartable monotone-energy closure. Packed keys are persisted before their committed cursor.
#define MAXDET_RANKED
#define MAXDET_MONOTONE
#define MAXDET_PACKED_ROWS
#include "resume_frontier.cpp"
int main(int argc,char**argv){
    if(argc!=6)return 2;fs::path dir=argv[3];I cut=std::stoll(argv[1]),cap=std::stoll(argv[2]);
    int threads=std::stoi(argv[4]),seconds=std::stoi(argv[5]);using C=std::chrono::steady_clock;
    auto end=C::now()+std::chrono::seconds(seconds);size_t cur=0,committed=0,nsq=0;
    I nodes=0,above=0,kept=0;std::ifstream check(dir/"cursor.txt");bool existing=bool(check>>cur>>nodes>>above>>kept>>committed>>nsq);
    Interned pool(committed);std::unordered_set<Key,Hash> squares,forced;
    fs::path journal=dir/"cores.bin",list=dir/"squares.txt";
    if(existing){std::ifstream src(journal,std::ios::binary);Key k;
        for(size_t i=0;i<committed;i++){if(!src.read((char*)&k,sizeof(k))||!pool.add(k))throw std::logic_error("invalid core log");}
        if(cur>committed)throw std::logic_error("invalid cursor");
        std::ifstream ss(list);std::string key;I score;for(size_t i=0;i<nsq;i++){if(!(ss>>score>>key)||!squares.insert(decode(key)).second)throw std::logic_error("invalid square log");}
        if(fs::file_size(journal)!=committed*sizeof(k))throw std::logic_error("uncommitted core suffix");
        if(ss>>score>>key)throw std::logic_error("uncommitted square suffix");
    }else if((fs::exists(journal)&&fs::file_size(journal))||(fs::exists(list)&&fs::file_size(list)))throw std::logic_error("missing checkpoint");
    std::ofstream cores(journal,std::ios::binary|std::ios::app),out(list,std::ios::app);
    std::vector<std::unique_ptr<Worker>> w;for(int i=0;i<threads;i++)w.emplace_back(std::make_unique<Worker>(cut,cap));
    auto add=[&](const Key& k){if(pool.add(k))cores.write((const char*)&k,sizeof(k));};
    auto square=[&](const Key& k,I v){if(squares.insert(k).second)out<<v<<' '<<encode(k)<<'\n';};
    int n;I score;std::string key;
    while(std::cin>>n>>score>>key){
        auto parts=w[0]->borders.split(Graph(n,decode(key)));auto k=pack(parts);
        if(n==22){forced.insert(k);add(k);}else if(n==23){
            I r=sqrt_int(score);if(W(r)*r==score)square(k,score);Output o;successors(w[0]->borders,parts,o,score);
            for(auto& z:o.core)if(w[0]->eligible(z))add(z);
        }else return 3;
        w[0]->borders.bound_memory();
    }
    auto save=[&](){cores.flush();out.flush();std::ofstream f(dir/"cursor.tmp");
        f<<cur<<' '<<nodes<<' '<<above<<' '<<kept<<' '<<pool.size()<<' '<<squares.size()<<'\n';f.close();fs::rename(dir/"cursor.tmp",dir/"cursor.txt");};
    auto last=C::now();save();
    while(cur<pool.size()&&C::now()<end&&!fs::exists(dir/"STOP")){
        size_t batch=std::min<size_t>(2048,pool.size()-cur);std::vector<Output> rows(batch);std::atomic<size_t> next{0};
        auto work=[&](int j){for(;;){size_t x=next.fetch_add(8);if(x>=batch)break;
            for(size_t pos=x;pos<std::min(batch,x+8);pos++){auto k=pool.key(cur+pos);w[j]->expand(k,forced.count(k),rows[pos]);}}};
        std::vector<std::thread> crew;for(int t=1;t<threads;t++)crew.emplace_back(work,t);work(0);for(auto& t:crew)t.join();
        for(auto& o:rows){for(auto& k:o.core)add(k);for(auto& [k,v]:o.squares)square(k,v);nodes+=o.nodes;above+=o.above;kept+=o.kept;}
        cur+=batch;if(C::now()-last>std::chrono::seconds(5)){save();last=C::now();}
    }
    save();std::cout<<cur<<' '<<pool.size()<<' '<<squares.size()<<'\n';
}
