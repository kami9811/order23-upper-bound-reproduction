// Store each 256-bit graph key once. Open-addressed index slots refer to segmented storage;
// both hash collisions and equality always use all 256 bits.
#pragma once
#include "graph23.hpp"
#include <memory>
namespace g23 {
class KeyIndex {
    static constexpr std::size_t shift=15,block=std::size_t(1)<<shift;
    std::vector<std::unique_ptr<Key[]>> chunks;
    std::vector<std::uint32_t> slots;
    std::size_t used=0;
    void grow(){
        std::vector<std::uint32_t> fresh(slots.empty()?1024:2*slots.size(),0);
        for(std::size_t i=0;i<used;i++){
            auto p=Hash{}((*this)[i])&(fresh.size()-1);
            while(fresh[p])p=(p+1)&(fresh.size()-1);
            fresh[p]=std::uint32_t(i+1);
        }
        fresh.swap(slots);
    }
public:
    std::size_t size()const{return used;}
    const Key& operator[](std::size_t i)const{return chunks[i>>shift][i&(block-1)];}
    bool contains(const Key& k)const{
        if(slots.empty())return false;
        std::size_t p=Hash{}(k)&(slots.size()-1);
        while(slots[p]){if((*this)[slots[p]-1]==k)return true;p=(p+1)&(slots.size()-1);}return false;
    }
    bool insert(const Key& k){
        if(used+1>=UINT32_MAX)throw std::overflow_error("more than 32-bit graph indices");
        if(slots.empty()||4*(used+1)>3*slots.size())grow();
        std::size_t p=Hash{}(k)&(slots.size()-1);
        while(slots[p]){
            if((*this)[slots[p]-1]==k)return false;
            p=(p+1)&(slots.size()-1);
        }
        if(!(used&(block-1)))chunks.push_back(std::make_unique<Key[]>(block));
        chunks[used>>shift][used&(block-1)]=k;
        slots[p]=std::uint32_t(++used);
        return true;
    }
};
}
