"""Check the first order-22 boundary minor of each case by exhaustive labelled bordering."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from replay import CASES, HERE, archive, leading_minors
from reverse_trials import key_graph
from search23 import inverse_columns


def check(case, work, temporary):
    threshold, _ = CASES[case]
    path = work / 'seeds.txt'
    inputs = json.loads((work/'inputs.json').read_text())
    if inputs['case'] != case or sha256(path.read_bytes()).hexdigest() != inputs['seeds_sha256']:
        raise ValueError('Incorrect seed catalogue')
    row = next(line for line in path.read_text().splitlines() if line.startswith('22 '))
    _, h, key = row.split()
    h = int(h)
    matrix = key_graph(key,22)
    if case == 'negative':
        matrix[0][1] = matrix[1][0] = -5
    assert leading_minors(matrix)[-1] == h*4**21
    den, num = inverse_columns(matrix)
    assert all((4*h) % d == 0 for d in den)
    metric = [[n*((4*h)//d) for n,d in zip(v,den)] for v in num]
    assert all(abs(n)<2**63 for v in metric for n in v)
    exe=temporary/case
    flags=['-DMAXDET_WEIGHTED_EDGE=-5'] if case=='negative' else []
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',*flags,
                    HERE/'boundary_control.cpp','-o',exe],check=True)
    payload=[f'{threshold**2-1} {h} {key}',*[' '.join(map(str,v)) for v in metric]]
    lines=subprocess.check_output([exe],input='\n'.join(payload)+'\n',text=True).splitlines()
    hits, labelled_squares, scores, squares = map(int,lines[0].split())
    baseline,_=archive(case)
    assert len(lines)-1==squares
    for line in lines[1:]:
        val,code=line.split()
        assert baseline[code]==int(val)
    return dict(case=case,minor_key=key,minor_score=h,labelled_borders=2**22,
                labelled_above_threshold=hits,labelled_square_borders=labelled_squares,
                distinct_scores=scores,distinct_square_grams=squares)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:
        sys.exit('Use python3 -B boundary_control.py ORDINARY_WORK NEGATIVE_WORK')
    with TemporaryDirectory() as temp:
        rows=[check(case,Path(path),Path(temp)) for case,path in zip(CASES,sys.argv[1:])]
    print(json.dumps(rows,indent=2))
