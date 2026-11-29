"""Generate the root and boundary catalogues from the block determinant formula."""
from fractions import Fraction
from itertools import product
from math import lcm, prod
from pathlib import Path
import subprocess

def partitions(n, smallest=1):
    if n == 0:
        yield ()
    for size in range(smallest, n + 1):
        for rest in partitions(n - size, size):
            yield (size, *rest)

def block_data(sizes):
    weights = [Fraction(s, 20 + 4*s) for s in sizes]
    prefactor = 20**(sum(sizes)-len(sizes)) * prod(20+4*s for s in sizes)
    return weights, prefactor

def ordinary_score(sizes):
    weights, prefactor = block_data(sizes)
    value = prefactor * (1-sum(weights)) / 4**(sum(sizes)-1)
    if value.denominator != 1:
        raise ArithmeticError('nonintegral block score')
    return int(value)

def graph_key(sizes, labels, marked):
    """Return packed binary and four-colour encodings of the same Gram."""
    groups = [i for i, s in enumerate(sizes) for _ in range(s)]
    starts = 2 if marked else 0
    words = [0]*4
    for i in range(starts, len(groups)+starts):
        block = groups[i-starts]
        for j in range(i):
            edge = labels[block][j] == 3 if j < starts else block == groups[j-starts]
            if edge:
                pos = i*(i-1)//2+j
                words[pos//64] |= 1 << (pos%64)
    encode = lambda seq: ''.join(f'{word:016x}' for word in seq)
    four_colour = encode(words + [int(marked),0,0,0])
    if marked:
        words[0] |= 1
        words[3] |= 1 << 63
    return encode(words), four_colour

def roots(n, cutoff, marked, kernel):
    """Yield all block profiles with score strictly above the given cutoff."""
    if not marked:
        for sizes in partitions(n):
            score = ordinary_score(sizes)
            if score > cutoff:
                yield score, *graph_key(sizes, (), False)
        return
    labels = list(product((-1,3), repeat=2))
    vectors = [(*pair,1) for pair in labels]
    augmented_corner = [[23,-5,0],[-5,23,0],[0,0,1]]
    for sizes in partitions(n-2):
        weights, factor = block_data(sizes)
        # Hadamard-Fischer first bounds the contribution of the two marked rows.
        free_det = factor * (1 - sum(weights))
        if free_det * (23**2-5**2) <= cutoff * 4**(n-1):
            continue
        scale = lcm(*(w.denominator for w in weights))
        target = ((cutoff+1)*4**(n-1)*scale**3 + factor-1)//factor
        assert 6*(32*scale)**3 < 2**126 and target < 2**126
        # The reference C++ evaluator allows zero dual inequalities. This version
        # tests every four-colouring of the blocks modulo equal-size permutations.
        rows = [[3,len(sizes),4,0,scale,target], *augmented_corner,*vectors,
                *[(s,int(scale*w)) for s,w in zip(sizes,weights)]]
        payload = '\n'.join(' '.join(map(str,row)) for row in rows)+'\n'
        output = subprocess.check_output([kernel],input=payload,text=True)
        for line in output.splitlines():
            tag,*values = line.split()
            if tag == 'count':
                continue
            if tag != 'root':
                raise ValueError(line)
            determinant,*colors = map(int,values)
            score, rem = divmod(factor*determinant,scale**3*4**(n-1))
            assert rem == 0 and score > cutoff
            yield score,*graph_key(sizes,[labels[i] for i in colors],True)

def make_seeds(dest, marked, threshold, root_binary, minor_binary):
    cut = threshold**2-1
    minor_cut = cut//5
    assert 5*max(map(ordinary_score,partitions(21))) <= minor_cut
    # At order 22 every qualifying matrix therefore has strictly positive
    # lowered diagonals. Its reverse search needs only block roots.
    minors = dest/'minors'
    minors.mkdir()
    roots22 = ''.join(f'{s} {four}\n' for s,_,four in roots(22,minor_cut,marked,root_binary))
    protected = 2 if marked else 0
    result=subprocess.check_output([minor_binary,'22',str(minor_cut),minors,'86400','2',str(protected)],
                                   input=roots22,text=True).split()
    if len(result)!=4 or result[0]!=result[1]:
        raise RuntimeError('minor traversal incomplete')
    with (dest/'seeds.txt').open('w') as out:
        root_count=0
        for score,key,_ in roots(23,cut,marked,root_binary):
            root_count+=1
            print(23,score,key,file=out)
        count=0
        for row in (minors/'graphs.txt').read_text().splitlines():
            score, code = row.split()
            words=[int(code[i:i+16],16) for i in range(0,128,16)]
            assert len(code)==128 and words[4:]==[int(marked),0,0,0]
            if marked:
                words[0]|=1
                words[3]|=1<<63
            key=''.join(f'{x:016x}' for x in words[:4])
            print(22,score,key,file=out)
            count+=1
    if count!=int(result[1]):raise RuntimeError('minor key count disagrees with traversal')
    return root_count,count
