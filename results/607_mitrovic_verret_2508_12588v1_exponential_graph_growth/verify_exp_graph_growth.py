import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from math import factorial
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(b):
    if not b:
        raise ValueError("certificate")


def mul(a, b):
    return tuple(b[i] for i in a)


def group(gens):
    e = tuple(range(len(gens[0])))
    seen = {e}
    todo = [e]
    while todo:
        a = todo.pop()
        for b in gens:
            h = mul(a, b)
            if h not in seen:
                seen.add(h)
                todo.append(h)
    return seen


def cosets():
    e = (0, 1, 2, 3)
    swap = (1, 0, 2, 3)
    rot = (1, 2, 3, 0)
    dbl = (1, 0, 3, 2)
    cyc = (1, 2, 0, 3)
    A = group([dbl, cyc])
    S = group([swap, rot])
    need(len(A) == 12 and len(S) == 24)
    for gs, hs in [(A, [dbl]), (S, [swap, mul(dbl, swap)]), (S, [rot])]:
        h = group(hs)
        cs = {frozenset(mul(k, g) for k in h) for g in gs}
        cs = sorted(cs, key=lambda x: sorted(x))
        perms = {tuple(cs.index(frozenset(mul(a, g) for a in k)) for k in cs) for g in gs}
        need(len(cs) == 6 and len(perms) == len(gs))
        witnesses = []
        for size in (2, 3):
            for b in itertools.combinations(range(6), size):
                if b[0] != 0:
                    continue
                blocks = {frozenset(g[i] for i in b) for g in perms}
                if len(blocks) * size != 6:
                    continue
                ker = [g for g in perms if all(frozenset(g[i] for i in p) == p for p in blocks)]
                weak = sum(all(g[i] == i for i in b) for g in ker)
                strong = sum(all(g[i] == i for i in range(6) if i not in b) for g in perms)
                need(strong == 1)
                if weak > 1:
                    witnesses.append((size, len(ker), weak))
        need((2, 4, 2) in witnesses)
        need(e in gs)


def ternary(p):
    return {tuple(((i // p + r) % 3) * p + ((i % p + (a, b, -a-b)[i // p]) % p)
                  for i in range(3*p)) for a in range(p) for b in range(p) for r in range(3)}


def voltage(i, j):
    if i == 0 or j == 0:
        return 0
    return 1 << ((i-1)*2 + j-1)


def base():
    verts = [(e, j, v) for e in (0, 1) for j in range(3) for v in range(16)]
    adj = {}
    for e, j, v in verts:
        adj[e, j, v] = [(1-e, i, v ^ (voltage(i, j) if e else voltage(j, i))) for i in range(3)]
    need(all(x in adj[y] for x in verts for y in adj[x]))
    return verts, adj


def comps(adj, allowed):
    rest = set(allowed)
    ans = []
    while rest:
        first = rest.pop()
        c = {first}
        todo = [first]
        while todo:
            x = todo.pop()
            for y in adj[x]:
                if y in rest:
                    rest.remove(y)
                    c.add(y)
                    todo.append(y)
        ans.append(c)
    return ans


def lift(adj, swap, rotations):
    root = (0, 0, 0)
    perm = {root: (swap, rotations[0], 0)}
    todo = [root]
    while todo:
        x = todo.pop()
        for j, y in enumerate(adj[x]):
            ny = adj[perm[x]][(j + rotations[y[0]]) % 3]
            if y in perm:
                need(perm[y] == ny)
            else:
                perm[y] = ny
                todo.append(y)
    need(len(set(perm.values())) == 96)
    return perm


def sample():
    vs, adj = base()
    need(len(comps(adj, vs)) == 1)
    for e in (0, 1):
        for i in range(3):
            cc = comps(adj, [v for v in vs if v[:2] != (e, i)])
            need(sorted(map(len, cc)) == [20]*4)
    cc = comps(adj, [v for v in vs if v[:2] != (0, 2)])
    for c in cc:
        def val(x):
            return (1, -1, 0)[x[1]] if x in c and x[0] == 0 else 0
        need(all(sum(val(y) for y in adj[x]) == 0 for x in vs))
        need(sum(abs(val(x)) for x in vs) == 8)
    vs2 = [(v, k) for v in vs for k in range(2)]
    idx = {x: i for i, x in enumerate(vs2)}
    nb = {x: [(y, l) for y in adj[x[0]] for l in range(2)] for x in vs2}
    loc = ternary(2)
    need(len(loc) == 12)
    maps = []
    for c in cc:
        maps.append({(v, k): (v, k ^ int(v[0] == 0 and v in c)) for v, k in vs2})
    for shift in (1, 2, 4, 8):
        maps.append({(v, k): ((v[0], v[1], v[2] ^ shift), k) for v, k in vs2})
    fixedgens = []
    root = ((1, 0, 0), 0)
    for e in (0, 1):
        for g in sorted(loc):
            shift = g[0] // 2
            rots = [0, 0]
            rots[e] = shift
            f = lift(adj, 0, rots)
            fix = f[root[0]][2] if e == 0 else 0
            h = {}
            for v, k in vs2:
                w = f[v]
                h[v, k] = ((w[0], w[1], w[2] ^ fix), g[2*v[1]+k] % 2 if v[0] == e else k)
            maps.append(h)
            if e == 0:
                need(h[root] == root)
                fixedgens.append(tuple(nb[root].index(h[y]) for y in nb[root]))
    need(set(fixedgens) == loc)
    flip = lift(adj, 1, [0, 0])
    maps.append({(v, k): (flip[v], k) for v, k in vs2})
    for h in maps:
        need(len(set(h.values())) == 192)
        for x in vs2:
            pi = tuple(nb[h[x]].index(h[y]) for y in nb[x])
            need(pi in loc)
    todo = [root]
    seen = {root}
    while todo:
        x = todo.pop()
        for h in maps:
            y = h[x]
            if y not in seen:
                seen.add(y)
                todo.append(y)
    need(len(seen) == 192)
    perms = [tuple(idx[h[x]] for x in vs2) for h in maps[:4]]
    E = group(perms)
    need(len(E) == 16 and all(h[idx[root]] == idx[root] for h in E))
    return len(maps)


def arithmetic():
    for b in range(3, 18):
        d = (b-1)**2
        h = (b-1)*(b-2)
        need(d == b*b - 2*b + 1)
        need(h == b*(b-1) - (2*b-1) + 1)
        t = F(2, d+h)
        need(h*t < 1 < d*t)
        a = 1
        while 4*b*h*t**(2**a) >= d*t-1:
            a += 1
        j = 2
        while 4*b*(h*t)**j >= d*t-1:
            j += 1
        cost = 2*b*(h*t**(2**a) + (h*t)**j)
        need(1-d*t+cost < 0)
    need(6*(2*F(1, 3)**8 + F(2, 3)**10) < F(1, 3))
    for p in (5, 7, 11):
        local = ternary(p)
        need(len(local) == 3*p*p)
        ker = [g for g in local if all(i//p == g[i]//p for i in range(3*p))]
        need(len(ker) == p*p)
        need(sum(all(i == g[i] for i in range(p)) for g in ker) == p)
        need(min(sum(i != a for i, a in enumerate(g)) for g in local if g != tuple(range(3*p))) == 2*p)
    for q in range(2, 100):
        for p in (2, 3, 5, 7):
            a = factorial(q)
            v = 0
            while a % p == 0:
                a //= p
                v += 1
            j = p
            w = 0
            while j <= q:
                w += q // j
                j *= p
            need(v == w and (p-1)*w <= q)
    for n in range(2, 600):
        for b in range(2, n+1):
            if n % b or b**3 <= n**2:
                continue
            need((n//b)**3 < n)
            for a in (1, b):
                need(n**2 <= (a*b)**3)


def run():
    cosets()
    arithmetic()
    need(sample() == 33)


CONTROLS = [
    ('(2, 4, 2) in witnesses', '(2, 4, 3) in witnesses'),
    ('len(A) == 12', 'len(A) == 24'),
    ('len(S) == 24', 'len(S) == 12'),
    ('strong == 1', 'strong == 2'),
    ('len(cs) == 6', 'len(cs) == 4'),
    ('len(ker) == p*p', 'len(ker) == p'),
    ('== 2*p)', '== 2*p-1)'),
    ('3*p*p)', '3*p*p+1)'),
    ('for g in ker) == p)', 'for g in ker) == p-1)'),
    ('1 << ((i-1)*2 + j-1)', '1 << (j-1)'),
    ('(v[0], v[1], v[2] ^ shift)', '(v[0], v[1], 0)'),
    ('[20]*4', '[20]*5'),
    ('(1, -1, 0)[x[1]]', '(1, 1, 0)[x[1]]'),
    ('for x in vs) == 8', 'for x in vs) == 9'),
    ('len(loc) == 12', 'len(loc) == 6'),
    ('len(set(h.values())) == 192', 'len(set(h.values())) == 191'),
    ('set(fixedgens) == loc', 'len(set(fixedgens)) == 11'),
    ('need(pi in loc)', 'need(pi not in loc)'),
    ('len(seen) == 192', 'len(seen) == 96'),
    ('len(E) == 16', 'len(E) == 8'),
    ('h[idx[root]] == idx[root]', 'h[idx[root]] != idx[root]'),
    ('(b-1)**2', 'b**2'),
    ('h = (b-1)*(b-2)', 'h = (b-1)*(b-1)'),
    ('h*t < 1 < d*t', 'd*t < 1 < h*t'),
    ('1-d*t+cost < 0', '1-d*t+cost > 0'),
    ('F(2, 3)**10', 'F(3, 2)**10'),
    ('w += q // j', 'w += q // j + 1'),
    ('j *= p', 'j *= p+1'),
    ('(n//b)**3 < n', '(n//b)**3 > n'),
    ('n**2 <= (a*b)**3', 'n**2 > (a*b)**3'),
    ('sample() == 33', 'sample() == 34'),
    ('len(set(perm.values())) == 96', 'len(set(perm.values())) == 95'),
]


def mutate():
    p = Path(__file__)
    src = p.read_text(encoding="ascii")
    body, tail = src.split("\nCONTROLS = ", 1)
    with tempfile.TemporaryDirectory() as d:
        name = os.path.join(d, "sample.py")
        for a, b in CONTROLS:
            need(body.count(a) == 1)
            with open(name, "wb") as f:
                f.write((body.replace(a, b) + "\nCONTROLS = " + tail).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [name]
            r = subprocess.run(cmd, capture_output=True)
            need(r.returncode != 0 and not r.stderr and not r.stdout)


if __name__ == "__main__":
    try:
        run()
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif sys.argv[1:]:
            raise ValueError("arguments")
        print("Degree six: three faithful coset actions; weak kernel 2, complement kernel 1.")
        print("Cover: 96 base vertices; four independent puncture switches; 192 inflated vertices.")
        print("Three odd-prime families sampled. Weighted relator and order estimates passed.")
        print("Physical mathematical controls: 32.")
    except (ValueError, KeyError, IndexError, ZeroDivisionError):
        sys.exit(1)
