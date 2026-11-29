// Compare the actual boundary search with all 2^22 labelled borders of one minor.
#define MAXDET_PACKED_ROWS
#include "src/row_bounds/component_border.hpp"
#include <iostream>
#include <set>
using namespace comp;
using SquareKey = std::pair<I, Key>;
struct Census {
    std::set<I> scores;
    std::set<SquareKey> squares;
    Cache cache{0,1};  // Used only for canonical labelling of surviving squares.
};
bool square(I value) {
    I root = I(std::sqrt(double(value)));
    while (W(root+1)*(root+1)<=value) ++root;
    while (W(root)*root>value) --root;
    return W(root)*root==value;
}
void record(const Graph& changed, const Parts& remaining, I score, I, void* state) {
    auto& census = *static_cast<Census*>(state);
    census.scores.insert(score);
    if (square(score)) {
        auto parts=remaining;
        parts.push_back(census.cache.get(changed));
        census.squares.emplace(score,pack(parts));
    }
}
int main() {
    I cutoff, h;
    std::string key;
    if (!(std::cin>>cutoff>>h>>key)) return 2;
    Graph minor(22,decode(key));
    std::array<std::array<I,22>,22> metric{};
    for (auto& row:metric) for (I& x:row) if (!(std::cin>>x)) return 2;
    // metric = 4*h*H^{-1}. A border x has score (92*h - x^T metric x)/16.
    std::array<W,22> product{};
    W quadratic=0;
    for (int i=0;i<22;i++) for (int j=0;j<22;j++) {
        product[i]-=metric[i][j];
        quadratic+=metric[i][j];
    }
    Census direct, production;
    std::uint32_t labeled_hits=0, labeled_squares=0, mask=0;
    for (std::uint32_t step=0;step<(1u<<22);step++) {
        if (step) {
            const int j=__builtin_ctz(step);
            mask^=1u<<j;
            const int change=(mask & (1u<<j))?4:-4;
            quadratic+=2*change*product[j]+16*W(metric[j][j]);
            for (int i=0;i<22;i++) product[i]+=change*W(metric[i][j]);
        }
        const W raw=92*W(h)-quadratic;
        if (raw%16) throw std::logic_error("nonintegral border score");
        if (raw<=16*W(cutoff)) continue;
        if (raw/16>INT64_MAX) throw std::overflow_error("score");
        const I value=I(raw/16);
        ++labeled_hits;
        direct.scores.insert(value);
        if (!square(value)) continue;
        ++labeled_squares;
        Graph g=minor;
        g.n=23;
        for (int i=0;i<22;i++) if (mask & (1u<<i)) g.set(22,i,true);
        direct.squares.emplace(value,pack(direct.cache.split(g)));
    }
    const I cap=94328613281250000LL;
    Cache cache(6*cap-cutoff,cap);
    Output output;
    Search optimized(cache,minor,cutoff,true,output,INT64_MAX,record,&production);
    if (direct.scores.empty() || direct.scores!=production.scores ||
        direct.squares!=production.squares) throw std::logic_error("boundary census mismatch or empty spectrum");
    std::cout<<labeled_hits<<' '<<labeled_squares<<' '<<direct.scores.size()<<' '<<direct.squares.size()<<'\n';
    for (const auto& item:direct.squares) std::cout<<item.first<<' '<<encode(item.second)<<'\n';
}
