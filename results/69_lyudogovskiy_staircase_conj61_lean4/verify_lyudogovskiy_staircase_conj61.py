"""Independent small raw-graph oracle. No theorem is imported from this file."""
import ast
from functools import lru_cache
from itertools import combinations, groupby, zip_longest
from math import isqrt
from pathlib import Path
import sys


class CheckError(Exception):
    pass


def need(ok, name):
    if not ok:
        raise CheckError(name)


def rho(q):
    return isqrt(4 * q + 1) - 1


@lru_cache(None)
def parts(w, d, lo=1):
    if d == 0:
        return ((),) if w == 0 else ()
    if w < d * lo + d * (d - 1) // 2:
        return ()
    out = []
    for z in range(lo, w + 1):
        for m in range(1, w // z + 1):
            for tail in parts(w - m*z, d-1, z+1):
                out.append(tail + (z,)*m)
    return tuple(out)


def vertices(q):
    res = []
    t = rho(q)
    for d in range(t+1):
        for w in range(q+1):
            for p in parts(w, d):
                for r in parts(q-w, t-d):
                    res.append((p, r))
    return tuple(res)


def dist(p, r):
    return sum(abs(a-b) for a, b in zip_longest(p, r, fillvalue=0))


def decode(p):
    runs = [(x, len(tuple(g))) for x, g in groupby(p)]
    s = len(runs)
    a, b = [], []
    for i, (x, m) in enumerate(runs):
        y = runs[i+1][0] if i+1 < s else 0
        a += [i+1] * (x-y-1)
        b += [s-i] * (m-1)
    return tuple(reversed(a)), tuple(b)


def label(k, v):
    a, b = v
    return (len(set(a))-k,) + decode(a) + decode(b)


def rawgraph(q, k):
    vs = vertices(q)
    labs = tuple(label(k, v) for v in vs)
    need(len(set(labs)) == len(vs), "noninjective labels")
    edges = set()
    for i, j in combinations(range(len(vs)), 2):
        p, r = vs[i]
        s, t = vs[j]
        if dist(p, s) + dist(r, t) == 2:
            edges.add(tuple(sorted((labs[i], labs[j]))))
    return frozenset(labs), frozenset(edges)


def splitdiff(h, square):
    return 2*h*h+h+1 if square else 4*h*h-2*h+2


def smoke():
    need([rho(n) for n in [0, 1, 2, 3, 4, 7, 9]] == [0, 1, 2, 2, 3, 4, 5], "rho")
    need(set(parts(6, 2)) == {(5,1), (4,2), (4,1,1), (3,1,1,1), (2,2,1,1), (2,1,1,1,1)}, "parts")
    need(set(vertices(2)) == {((1,), (1,))}, "vertices")
    need(dist((4,2,1), (3,3)) == 3, "dist")
    need(decode((5,3,2,1,1)) == ((1,), (1,)), "decode")
    need(label(2, ((3,1),(1,))) == (0,(1,),(),(),()), "label")
    need(len(rawgraph(3, 1)[1]) == 10, "rawgraph")
    need(splitdiff(3,True) == 22 and splitdiff(3,False) == 32, "splitdiff")


MUTATIONS = {
    'rho': [('4 * q + 1','4 * q'), ('- 1','+ 1')],
    'parts': [('z+1','z+2'), ('(z,)*m','(z,)*(m+1)')],
    'vertices': [('range(t+1)','range(t)'), ('t-d','d')],
    'dist': [('abs(a-b)','a-b'), ('fillvalue=0','fillvalue=1')],
    'decode': [('x-y-1','x-y'), ('m-1','m')],
    'label': [('len(set(a))-k','len(set(a))+k'), ('decode(a) + decode(b)','decode(b) + decode(a)')],
    'rawgraph': [('== 2:', '== 3:'), ('dist(r, t)', 'dist(r, r)')],
    'splitdiff': [('h+1 if','h-1 if'), ('-2*h+2','+2*h+2')],
}


def mutate(src):
    nodes = {n.name:n for n in ast.parse(src).body if isinstance(n,ast.FunctionDef)}
    need(set(nodes) == set(MUTATIONS) | {'need','smoke','mutate','main'}, 'incomplete production AST inventory')
    count = 0
    for name, edits in MUTATIONS.items():
        node = nodes[name]
        old = ast.get_source_segment(src, node)
        for anchor, replacement in edits:
            need(old.count(anchor)==1, 'mutation anchor '+name)
            alt = old.replace(anchor, replacement)
            ns = {'__name__':'finite_variant'}
            exec(compile(src.replace(old, alt, 1), 'variant.py', 'exec'), ns)
            try:
                ns['smoke']()
            except ns['CheckError']:
                count += 1
            else:
                raise CheckError('surviving mutation '+name+': '+anchor)
    return count


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    need(sys.version_info[:2] >= (3, 9), 'Python >=3.9 required')
    smoke()
    nmut = mutate(Path(__file__).read_text(encoding='utf-8'))
    cases = 0
    for h in range(4):
        for sq in (False,True):
            got = []
            for k in range(h+1 if sq else max(1,h), h+4 if sq else h+3):
                q = k*k+h if sq else k*(k+1)+h
                got.append(rawgraph(q,k)); cases+=1
            need(got[-1] == got[-2], 'stable graph including nonedges')
            if h or sq:
                need(got[0][0] == got[1][0], 'endpoint vertices')
                need(got[1][1] <= got[0][1], 'lost baseline edge')
                need(len(got[0][1]-got[1][1]) == splitdiff(h,sq), 'edge difference')
    print('Raw finite oracle cases=%s h=0..3 production=8 mutations=%s/16' % (cases,nmut))


if __name__=='__main__':
    main()
