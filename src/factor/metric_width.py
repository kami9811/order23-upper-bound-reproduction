from collections import Counter
import os
import subprocess
from threading import Lock
BUILD_LOCK = Lock()

def linear_count(metric,scale,d):
    modulus=scale//__import__('math').gcd(scale,2*d)
    if modulus==1:return 2**22
    columns=list(zip(*metric))
    def sums(start):
        rows=[(0,)*23]
        for v in columns[start:start+11]:
            delta=tuple((-2*a)%modulus for a in v)
            rows+= [tuple((x+y)%modulus for x,y in zip(row,delta)) for row in rows]
        return rows
    right=Counter(sums(12))
    offset=tuple(sum(r) for r in metric)
    return sum(right[tuple((-x-y)%modulus for x,y in zip(offset,v))] for v in sums(1))

def wide_binary(base,source):
    out=base.with_name(base.name+'-wide')
    with BUILD_LOCK:
        if out.exists():return out
        s=source.read_text()
        anchor='using I=int64_t;'
        assert s.count(anchor)==1
        replacement=r"""
using I=__int128_t;
std::ostream& operator<<(std::ostream& s,I a){
    if(a<0){s.put('-');a=-a;}
    char digits[48];int n=0;do{digits[n++]=char('0'+a%10);a/=10;}while(a);
    while(n)s.put(digits[--n]);return s;
}
std::istream& operator>>(std::istream& s,I& a){
    std::string text;if(!(s>>text))return s;
    size_t i=0;bool neg=!text.empty()&&text[0]=='-';if(neg)++i;a=0;
    if(i==text.size())throw std::invalid_argument("empty integer");
    for(;i<text.size();i++){char c=text[i];if(c<'0'||c>'9'||a>(I(1)<<110))throw std::overflow_error("wide decimal input");a=a*10+c-'0';}
    if(neg)a=-a;return s;
}
"""
        s=s.replace(anchor,replacement)
        old='if(v>INT64_MAX/1024||v<-INT64_MAX/1024||sumabs>INT64_MAX/8-abs(v))throw overflow_error("quadratic form");\n        sumabs+=abs(v);'
        assert s.count(old)==1
        s=s.replace(old,'I av=v<0?-v:v; if(av>(I(1)<<105)||sumabs>(I(1)<<108)-av)throw overflow_error("wide metric bound"); sumabs+=av;')
        generated=out.with_suffix('.cpp');generated.write_text(s)
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',str(generated),'-o',str(out)],check=True)
    return out
