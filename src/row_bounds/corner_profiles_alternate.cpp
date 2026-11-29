// Alternative fixed-corner root enumeration in reverse block order, with a subset determinant.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using I=std::int64_t;using W=__int128_t;using Mat=std::array<std::array<I,5>,5>;
std::string digits(W v){if(v<0)throw std::logic_error("negative root");std::string s;
    do{s.push_back(char('0'+v%10));v/=10;}while(v);std::reverse(s.begin(),s.end());return s;}
W determinant(const Mat& a,int n){
    std::array<W,32> dp{};dp[0]=1;
    for(int mask=1;mask<(1<<n);mask++){
        int i=__builtin_popcount(unsigned(mask))-1;
        for(int bits=mask;bits;bits&=bits-1){
            int j=__builtin_ctz(unsigned(bits));W term=W(a[i][j])*dp[mask^(1<<j)];
            dp[mask]+=(__builtin_popcount(unsigned(mask>>(j+1)))&1)?-term:term;
        }
    }return dp[(1<<n)-1];
}
int main(){
    int dim,blocks,choices,metrics;I L;std::string target;std::cin>>dim>>blocks>>choices>>metrics>>L>>target;
    if(dim<2||dim>5||choices>16||metrics>20||blocks>23)throw std::logic_error("unsupported test");
    W cut=0;for(char c:target)cut=cut*10+c-'0';Mat root{};
    for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){std::cin>>root[i][j];root[i][j]*=L;}
    std::vector<std::array<I,5>> vectors(choices);for(auto& v:vectors)for(int i=0;i<dim;i++)std::cin>>v[i];
    std::vector<int> sizes(blocks),picks(blocks);std::vector<I> weights(blocks);
    for(int i=0;i<blocks;i++)std::cin>>sizes[i]>>weights[i];
    std::vector<I> caps(metrics);std::vector<std::vector<I>> penalty(metrics,std::vector<I>(choices));
    for(int i=0;i<metrics;i++){std::cin>>caps[i];for(I& x:penalty[i])std::cin>>x;}
    if(!std::cin)throw std::logic_error("truncated input");
    I nodes=0,leaves=0,hi=0;
    auto visit=[&](auto rec,int level,const Mat& a,const std::vector<I>& used)->void{
        nodes++;if(level<0){
            leaves++;W v=determinant(a,dim);if(v<cut)return;
            for(int i=1;i<dim;i++)if(determinant(a,i)<=0)return;
            std::cout<<"root "<<digits(v);for(int j:picks)std::cout<<' '<<j;std::cout<<'\n';hi++;return;
        }
        int last=level+1<blocks&&sizes[level]==sizes[level+1]?picks[level+1]:choices-1;
        for(int j=last;j>=0;j--){
            auto next=used;bool feasible=true;
            for(int i=0;i<metrics;i++){W new_cost=W(next[i])+W(weights[level])*penalty[i][j];if(new_cost>caps[i]){feasible=false;break;}next[i]=I(new_cost);}
            if(!feasible)continue;
            Mat m=a;for(int i=0;i<dim;i++)for(int k=0;k<=i;k++)m[i][k]=m[k][i]=a[i][k]-weights[level]*vectors[j][i]*vectors[j][k];
            picks[level]=j;rec(rec,level-1,m,next);
        }
    };visit(visit,blocks-1,root,std::vector<I>(metrics));std::cout<<"count "<<nodes<<' '<<leaves<<' '<<hi<<'\n';
}
