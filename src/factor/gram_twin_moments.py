import itertools, math
from search23 import inverse_columns


def types(g):
    n=len(g)
    groups=sorted({tuple(j for j in range(n) if j==i or all(g[i][k]==g[j][k] for k in range(n) if k not in (i,j))) for i in range(n)})
    assert sorted(i for r in groups for i in r)==list(range(n))
    den,v=inverse_columns(g);scale=math.lcm(*den);a=[[x*(scale//d) for x,d in zip(row,den)] for row in v]
    pairs=list(itertools.combinations_with_replacement(range(len(groups)),2))
    coef=[];target=[23];constant=0
    for i,j in pairs:
        ri,rj=groups[i],groups[j]
        if i==j:
            off=a[ri[0]][ri[1]] if len(ri)>1 else 0
            constant+=len(ri)*(a[ri[0]][ri[0]]-off);coef.append(off)
        else:coef.append(2*a[ri[0]][rj[0]])
        target.append(sum(g[k][l] for k in ri for l in rj))
    options=[]
    for w in itertools.product(*(range(-len(s),len(s)+1,2) for s in groups)):
        if next((x for x in w if x),0)<0:continue
        f=[w[i]*w[j] for i,j in pairs]
        if constant+sum(x*y for x,y in zip(coef,f))==scale:options.append(([1,*f],w))
    return groups,pairs,target,options

def witness(rows,b,p):
    basis={}
    for source in rows:
        v=[x%p for x in source]
        for i in sorted(basis):
            if v[i]:
                f=v[i];v=[(x-f*y)%p for x,y in zip(v,basis[i])]
        i=next((i for i,x in enumerate(v) if x),None)
        if i is not None:
            iv=pow(v[i],-1,p);basis[i]=[x*iv%p for x in v]
    for free in set(range(len(b)))-set(basis):
        y=[0]*len(b);y[free]=1
        for i in sorted(basis,reverse=True):
            y[i]=-sum(basis[i][j]*y[j] for j in range(i+1,len(y)))%p
        residue=sum(v*w for v,w in zip(y,b))%p
        if residue:
            assert all(sum(x*z for x,z in zip(row,y))%p==0 for row in rows)
            return y,residue
    return None

def normalize(rows,target):
    # Each design uses exactly 23 columns. Remove a reference column before testing the difference lattice.
    base=rows[0];a=[[x-y for x,y in zip(row,base)] for row in rows]
    b=[x-23*y for x,y in zip(target,base)]
    for i in range(len(b)):
        div=math.gcd(*(v[i] for v in a))
        if (div and b[i]%div) or (not div and b[i]):return None,{'coordinate':i,'gcd':div,'required':b[i]}
        if div:
            for v in a:v[i]//=div
            b[i]//=div
    return (a,b),None

def certificate(g,expected_columns):
    groups,pairs,target,opts=types(g)
    found=sum(math.prod(math.comb(len(group),(len(group)+x)//2) for group,x in zip(groups,w)) for _,w in opts)
    assert found==expected_columns
    common={'twin_groups':groups,'column_types':len(opts),'eligible_checked':found}
    if not opts:return {**common,'obstruction':'no columns'}
    rows=[row for row,_ in opts];ab,fail=normalize(rows,target)
    if fail:return {**common,'obstruction':'divisibility',**fail}
    for p in (2,3,5,7,11,13,17,19,23,29,31):
        y=witness(*ab,p)
        if y:return {**common,'obstruction':'modular moments','modulus':p,'witness':y[0],'target_residue':y[1]}
    return None
