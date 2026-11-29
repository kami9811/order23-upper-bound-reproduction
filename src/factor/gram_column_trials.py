import math
import subprocess
from gram_twin_moments import certificate
from search23 import determinant, inverse_columns, verified_determinant


def lift(g,exe,limit=2000000,fast=False,inverse_metric=None):
    if inverse_metric is None:
        den,nums=inverse_columns(g);scale=math.lcm(*den)
        metric=[[v*(scale//d) for v,d in zip(r,den)] for r in nums]
    else:scale,metric=inverse_metric
    data='\n'.join([' '.join(map(str,[scale])),*[' '.join(map(str,r)) for r in metric]])
    if fast:
        groups=sorted({tuple(j for j in range(23) if j==i or all(g[i][k]==g[j][k] for k in range(23) if k not in (i,j))) for i in range(23)})
        assert sorted(i for r in groups for i in r)==list(range(23))
        encoded=' '.join(str(sum(1<<j for j in group)) for group in groups)
        msg=data+'\n'+str(len(groups))+'\n'+encoded
        tag,num=subprocess.check_output([exe,'0','typecount'],input=msg,text=True).split()
        assert tag=='typecount';num=int(num)
        if num<23:return {'eligible_columns_modulo_sign':num,'status':'excluded_by_twin_type_count'}
    raw=subprocess.check_output([exe,str(limit)],input=data,text=True).splitlines()
    tag,num,tested=raw[0].split();assert tag=='eligible' and int(tested)==2**22
    tag,status,nodes,edges,*words=raw[1].split();assert tag=='result'
    out={'eligible_columns_modulo_sign':int(num),'tested':int(tested),'status':status,'clique_nodes':int(nodes),'orthogonal_pairs':int(edges)}
    if status=='incomplete':
        proof=certificate(g,int(num))
        if proof:out.update(status='excluded_moments',moment_certificate=proof)
    if status=='realized':
        masks=list(map(int,words));x=[[1-2*(m>>i&1) for m in masks] for i in range(23)]
        assert len(masks)==23 and [[sum(a*b for a,b in zip(r,s)) for s in x] for r in x]==g
        value=verified_determinant(x);assert value**2==determinant(g)
        out.update(column_masks=masks,normalized=value//2**22)
    return out
