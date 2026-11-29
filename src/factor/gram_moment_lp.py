import math
from fractions import Fraction as F


def separator(rows,b):
    n=len(rows);m=len(b)
    # Phase I minimizes the sum of artificial variables. Bland pivots avoid cycling.
    sign=[1 if x>=0 else -1 for x in b]
    rhs=[float(abs(v)) for v in b]
    table=[[float(s*r[i]) for r in rows]+[float(i==j) for j in range(m)] for i,s in enumerate(sign)]
    basic=list(range(n,n+m));tot=n+m
    for _ in range(2000):
        arts=[i for i,z in enumerate(basic) if z>=n]
        if sum(rhs[i] for i in arts)<1e-7:return None
        q=next((j for j in range(tot) if j not in basic and sum(table[i][j] for i in arts)>(j>=n)+1e-8),None)
        if q is None:
            y=[sum(table[i][n+j] for i in arts)*sign[j] for j in range(m)]
            for cap in (20,100,1000,10000,1000000):
                v=[F(x).limit_denominator(cap) for x in y];den=math.lcm(*(x.denominator for x in v));v=[int(x*den) for x in v]
                dot=lambda row:sum(x*z for x,z in zip(row,v))
                if dot(b)>0 and all(dot(r)<=0 for r in rows):return {'weights':v,'required':dot(b)}
            return None
        possible=[i for i in range(m) if table[i][q]>1e-9]
        if not possible:return None
        minratio=min(rhs[i]/table[i][q] for i in possible)
        chosen=min((i for i in possible if rhs[i]/table[i][q]<=minratio+1e-9),key=basic.__getitem__)
        fac=table[chosen][q];pivot=[v/fac for v in table[chosen]];target=rhs[chosen]/fac
        for i,line in enumerate(table):
            if i==chosen:continue
            coef=line[q]
            if abs(coef)>1e-12:
                table[i]=[v-coef*w for v,w in zip(line,pivot)]
                rhs[i]-=coef*target
        table[chosen]=pivot;rhs[chosen]=target;basic[chosen]=q
    return None
