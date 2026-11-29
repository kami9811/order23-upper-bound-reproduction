"""Replay the order-23 finite computations. Use Python without -O."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from math import isqrt
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from enumeration import make_seeds, ordinary_score, partitions

HERE = Path(__file__).resolve().parent
SRC = HERE/'src'
sys.path.insert(0,str(SRC/'factor'))
from gram_arithmetic import local_class, prime_divisors
from reverse_trials import key_graph
from square_lifts import verify_row

CASES = {'ordinary': (679_500_000,6456), 'negative': (668_500_000,5266)}
def entries(path):
    result={}
    for line in path.read_text().splitlines():
        value,key=line.split()
        if not re.fullmatch('[0-9a-f]{64}',key) or key in result:
            raise ValueError(f'invalid or duplicate key in {path}')
        result[key]=int(value)
    return result

def archive(case):
    threshold,count=CASES[case]
    data=HERE/'records'
    rows=entries(data/(case+'.txt'))
    decisions=json.loads((data/(case+'-decisions.json')).read_text())
    journal=json.loads((data/(case+'-journal.json')).read_text())
    last=journal[-1]
    assert set(rows)==set(decisions) and len(rows)==last['squares']==count
    assert last['finished'] and last['expanded']==last.get('cores',last.get('total'))
    for key,value in rows.items():
        score=isqrt(value)
        assert score*score==value and score>=threshold
        assert score==decisions[key]['normalized']
        reserved=int(key[-16:],16)>>61
        assert reserved==(4 if case=='negative' else 0)
        if case=='negative':assert int(key[:16],16)&1
    return rows,decisions

def ready_compiler(source,target,*flags):
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-pthread',
                    *flags,source,'-o',target],check=True)
    return target

def leading_minors(g):
    # A single fraction-free elimination gives every leading minor. Positive
    # pivots certify positive definiteness as well as the exact determinant.
    a=[r[:] for r in g]
    last=1
    out=[1]
    for k in range(len(a)):
        pivot=a[k][k]
        assert pivot>0
        out.append(pivot)
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                val,rem=divmod(pivot*a[i][j]-a[i][k]*a[k][j],last)
                assert rem==0
                a[i][j]=a[j][i]=val
        last=pivot
    return out

def obstructed(minors,score):
    diagonal=[u*v for u,v in zip(minors,minors[1:])]
    for p in {2,*prime_divisors(score)}:
        parity=0
        seen=[]
        for d in diagonal:
            a,u=local_class(d,p)
            for b,v in seen:
                if p==2:
                    parity^=(((u-1)//2)*((v-1)//2)+a*((v*v-1)//8)+b*((u*u-1)//8))&1
                else:
                    parity^=(a*b*((p-1)//2)+a*v+b*u)&1
            seen.append((a,u))
        if parity:
            return True
    return False

def decide(args):
    case,key,value,saved,exe=args
    matrix=key_graph(key,23)
    if case=='negative':matrix[0][1]=matrix[1][0]=-5
    minors=leading_minors(matrix)
    assert minors[-1]==4**22*value
    score=isqrt(value)
    if saved == 'excluded_hasse':
        if not obstructed(minors,score):
            raise ValueError(f'{key}: archived Hasse obstruction missing')
        status='excluded_hasse'
    elif exe is None:
        return 'needs_sign_test'
    else:
        # Some early sign searches predate the rational filter. Repeat the
        # archived sign proof even when a Hilbert symbol would exclude the key.
        status=verify_row(matrix,score,exe)['status']
    if not status.startswith('excluded') or status!=saved:
        raise ValueError(f'{key}: archived {saved}, fresh {status}')
    return status

def check(case,workers,full):
    rows,decisions=archive(case)
    with TemporaryDirectory() as tmp:
        exe=None
        if full:
            exe=ready_compiler(SRC/'gram_columns.cpp',Path(tmp)/'columns')
            # Build the wide variant serially before starting worker processes.
            control = [[23 if i==j else 19 for j in range(23)] for i in range(23)]
            result = verify_row(control,21,exe)
            assert result['status']=='realized' and result['eligible_columns_modulo_sign']==23
            from metric_width import wide_binary
            wide_binary(exe,SRC/'gram_columns.cpp')
        jobs=((case,k,v,decisions[k]['status'],exe) for k,v in rows.items())
        with ProcessPoolExecutor(max_workers=workers) as pool:
            tally=Counter(pool.map(decide,jobs,chunksize=16))
    archive_tally=Counter(r['status'] for r in decisions.values())
    if full:assert tally==archive_tally
    else:assert tally['excluded_hasse']==archive_tally['excluded_hasse']
    return dict(candidates=len(rows),decisions=dict(tally))

def build_seeds(case,work):
    work.mkdir(parents=True,exist_ok=False)
    threshold,_=CASES[case]
    root=ready_compiler(SRC/'row_bounds/corner_profiles_alternate.cpp',work/'profiles')
    minor=ready_compiler(SRC/'row_bounds/reverse_marked.cpp',work/'minor',
                         '-fsanitize=undefined','-fno-sanitize-recover=all')
    counts=make_seeds(work,case=='negative',threshold,root,minor)
    assert counts==((671,453) if case=='ordinary' else (51805,1)),counts
    state=dict(case=case,threshold=threshold,roots=counts[0],boundary=counts[1],
               seeds_sha256=sha256((work/'seeds.txt').read_bytes()).hexdigest())
    (work/'inputs.json').write_text(json.dumps(state,indent=2)+'\n')
    return state

def traverse(case,work,workers,seconds):
    threshold,count=CASES[case]
    state=json.loads((work/'inputs.json').read_text())
    assert state['case']==case and state['threshold']==threshold
    assert state['seeds_sha256']==sha256((work/'seeds.txt').read_bytes()).hexdigest()
    out=work/'closure'
    out.mkdir(exist_ok=True)
    cap=max(map(ordinary_score,partitions(22)))
    assert cap==94_328_613_281_250_000
    flags=['-DMAXDET_STRONG_ORIENTATION']
    if case=='negative':flags.append('-DMAXDET_WEIGHTED_EDGE=-5')
    exe=ready_compiler(SRC/'sixhour_20261128/monotone_engine.cpp',work/'traverse',*flags)
    with (work/'seeds.txt').open() as f:
        line=subprocess.check_output([exe,str(threshold**2-1),str(cap),out,str(workers),str(seconds)],
                                      stdin=f,text=True)
    expanded,total,squares=map(int,line.split())
    assert (out/'cores.bin').stat().st_size==32*total
    fresh=entries(out/'squares.txt')
    assert len(fresh)==squares
    state=dict(expanded=expanded,discovered=total,squares=squares,finished=expanded==total)
    expected,_=archive(case)
    unexpected = fresh.items() - expected.items()
    if unexpected:
        raise ValueError(f'{len(unexpected)} unexpected keyed square candidates')
    if expanded==total:
        if len(fresh)!=count:
            raise ValueError(f'{count-len(fresh)} missing keyed square candidates')
        state['matched_keys']=count
    return state

if __name__=='__main__':
    if not __debug__:sys.exit('Python -O disables proof checks')
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('stage',choices=['audit','signs','seeds','closure'])
    a.add_argument('case',choices=CASES)
    a.add_argument('work',nargs='?',type=Path)
    a.add_argument('--workers',type=int,default=2)
    a.add_argument('--seconds',type=int,default=3600)
    args=a.parse_args()
    if args.workers<1 or args.seconds<1:a.error('workers and seconds must be positive')
    if args.stage in ('audit','signs'):
        report=check(args.case,args.workers,args.stage=='signs')
    else:
        if args.work is None:a.error('seeds and closure require a working directory')
        dest=args.work.resolve()
        if args.stage=='seeds':report=build_seeds(args.case,dest)
        else:report=traverse(args.case,dest,args.workers,args.seconds)
    print(json.dumps(report,sort_keys=True),flush=True)
    if report.get('finished') is False:sys.exit(2)
