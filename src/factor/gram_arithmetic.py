from itertools import combinations
from search23 import determinant


def prime_divisors(d):
    result=[];p=2
    while p*p<=d:
        if d%p==0:
            result.append(p)
            while d%p==0:d//=p
        p=3 if p==2 else p+2
    if d>1:result.append(d)
    return result

def local_class(x,p):
    odd_val=0
    while x%p==0:x//=p;odd_val^=1
    if p==2:return odd_val,x%8
    return odd_val,int(pow(x%p,(p-1)//2,p)!=1)

def obstruction(g,norm):
    minors=[1]+[determinant([r[:i] for r in g[:i]]) for i in range(1,len(g)+1)]
    if any(x<=0 for x in minors):raise ValueError('Gram must be positive definite')
    # Delta_i / Delta_{i-1} and their product represent the same rational square class.
    coeff=[u*v for u,v in zip(minors,minors[1:])]
    bad=[]
    for p in sorted(set([2,*prime_divisors(norm)])):
        cs=[local_class(x,p) for x in coeff];parity=0
        for (a,u),(b,v) in combinations(cs,2):
            if p==2:parity^=(((u-1)//2)*((v-1)//2)+a*((v*v-1)//8)+b*((u*u-1)//8))&1
            else:parity^=(a*b*((p-1)//2)+b*u+a*v)&1
        if parity:bad.append(p)
    return bad
