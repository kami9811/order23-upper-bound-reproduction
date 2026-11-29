import math
from gram_column_trials import lift
from gram_compatible_types import proof as compatible
from search23 import determinant, verified_determinant, inverse_columns
from metric_width import linear_count, wide_binary
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
SCALE = 2**22

def verify_row(g,score,exe,quick=False):
    assert determinant(g)==score*score*SCALE*SCALE
    den,nums=inverse_columns(g);scale=math.lcm(*den)
    metric=[[v*(scale//q) for v,q in zip(row,den)] for row in nums]
    maxint=2**63-1;entries=[abs(v) for row in metric for v in row]
    if scale>maxint or max(entries)>maxint//1024 or sum(entries)>maxint//8:
        count=linear_count(metric,scale,score)
        if count<23:return {'status':'excluded_jacobi_integrality','integral_directions_modulo_sign':count}
        exe=wide_binary(exe,ROOT/'gram_columns.cpp')
    out=lift(g,exe,fast=quick,inverse_metric=(scale,metric))
    if out['status']=='incomplete':
        p=compatible(g,exe,False)
        if not p['excluded']:p=compatible(g,exe,True)
        if p['excluded']:
            out.update(status='excluded_compatible',compatibility=p)
    if out['status']=='realized':
        x=[[1-2*((mask>>i)&1) for mask in out['column_masks']] for i in range(23)]
        assert verified_determinant(x)==score*SCALE
    return out
