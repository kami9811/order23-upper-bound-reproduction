import math
import subprocess
from gram_moment_lp import separator
from gram_twin_moments import types, witness
from search23 import inverse_columns


def proof(g,exe,do_lp):
    groups,pairs,b,opts=types(g);options={tuple(w):r for r,w in opts}
    den,nums=inverse_columns(g);m=math.lcm(*den)
    ctl=[' '.join(str(v*(m//d)) for v,d in zip(row,den)) for row in nums]
    text='\n'.join([str(m),*ctl,str(len(groups)),' '.join(str(sum(1<<k for k in block)) for block in groups)])
    raw=subprocess.check_output([exe,'0','relations'],input=text,text=True).splitlines()
    values=[];links=[]
    for line in raw[1:]:
        key,index,*data=line.split();x=list(map(int,data))
        if key=='type':assert int(index)==len(values);values.append(x)
        else:assert key=='links' and int(index)==len(links);links.append(x)
    assert len(values)==len(links)==len(options)
    rows=[options[tuple(x)] for x in values]
    active=set(range(len(rows)));events=[]
    def test(choices,target):
        if sum(cap for _,cap in choices)<target[0]:return {'rule':'column count'}
        for i,b0 in enumerate(target):
            smallest=[]
            for row,cap in choices:
                smallest.extend([row[i]]*min(cap,target[0]))
            smallest.sort()
            if b0<sum(smallest[:target[0]]) or b0>sum(smallest[-target[0]:]):return {'rule':'coordinate range','coordinate':i}
        # Each remaining column adds one moment vector, even after one column has been removed.
        vals=[row for row,cap in choices];ref=vals[0]
        a=[[x-y for x,y in zip(s,ref)] for s in vals];b0=[x-target[0]*y for x,y in zip(target,ref)]
        for i,t in enumerate(b0):
            h=math.gcd(*(row[i] for row in a))
            if (not h and t) or (h and t%h):return {'rule':'gcd','coordinate':i}
            if h:
                b0[i]//=h
                for row in a:row[i]//=h
        for p in (2,3,5,7,11,13):
            y=witness(a,b0,p)
            if y:return {'rule':'modular','modulus':p,'vector':y[0],'required':y[1]}
        if do_lp:
            y=separator(vals,target)
            if y:return {'rule':'linear',**y}
        return None
    for _ in range(len(rows)+1):
        initial=len(active);removed=[]
        for i in sorted(active):
            choices=[(rows[j],links[i][j]) for j in sorted(active) if links[i][j]]
            target=[x-y for x,y in zip(b,rows[i])];why=test(choices,target)
            if why:removed.append({'type':i,**why})
        active-=set(r['type'] for r in removed);events.extend(removed)
        choices=[(rows[j],23) for j in sorted(active)]
        final=test(choices,b)
        if final:return {'excluded':True,'types':values,'eliminations':events,'final':final}
        if len(active)==initial:break
    return {'excluded':False,'type_count':len(rows),'remaining':len(active),'eliminations':events}
