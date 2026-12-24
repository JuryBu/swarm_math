"""Finite exact F5 polynomial model; not a field-generic proof."""
import sys
from pathlib import Path
from fractions import Fraction
from math import lcm

class CheckError(Exception):
    pass

def ck(test, name):
    if not test:
        raise CheckError(name)

def poly(items):
    ans = {}
    for key, c in items:
        ans[key] = (ans.get(key, 0) + c) % 5
    return {key: c for key, c in ans.items() if c != 0}

O = (0, 0, 0)
ONE = {O: 1}
V = tuple({tuple(int(j == i) for j in range(3)): 1} for i in range(3))

def plus(p, q):
    return poly(list(p.items()) + list(q.items()))

def scale(a, p):
    return poly((k, a * c) for k, c in p.items())

def times(p, q):
    return poly((tuple(i + j for i, j in zip(k, l)), c * d) for k, c in p.items() for l, d in q.items())

def power(p, n):
    r = ONE
    for _ in range(n):
        r = times(r, p)
    return r

def ev(p, F):
    ans = {}
    for k, c in p.items():
        v = {O: c}
        for i, n in enumerate(k):
            v = times(v, power(F[i], n))
        ans = plus(ans, v)
    return ans

def apply(F, letter):
    i, a, p = letter
    out = list(F)
    out[i] = plus(scale(a, F[i]), ev(p, F))
    return tuple(out)

def execute(F, word):
    for b in word:
        F = apply(F, b)
    return F

def inv(b):
    i, a, p = b
    u = pow(a, 3, 5)
    return i, u, scale(-u, p)

def read(p, i):
    return any(k[i] > 0 for k in p)

def first(word, i):
    for j, (k, a, p) in enumerate(word):
        if k == i:
            return j, "write"
        if read(p, i):
            return j, "read"
    return len(word), "clear"

def pull(a, b):
    return a[0], a[1], ev(a[2], apply(V, inv(b)))

def carry(a, word):
    for b in word:
        a = pull(a, b)
    return a

def back(a, b):
    return b[0], b[1], ev(b[2], apply(V, a))

def merge(a, c):
    return a[0], (c[1] * a[1]) % 5, plus(scale(c[1], a[2]), c[2])

def rank(F):
    return sum(max((sum(k) for k in p), default=0) for p in F)

def profile(F, word):
    vals = [rank(F)]
    for b in word:
        F = apply(F, b)
        vals.append(rank(F))
    return len(word), max(vals), vals.count(max(vals))

def sweep(a, mid):
    out = []
    modes = []
    for b in mid:
        if a[0] == b[0]:
            return None
        if not read(b[2], a[0]):
            out.append(b)
            a = pull(a, b)
            modes.append("clean")
        elif not read(a[2], b[0]):
            out.append(back(a, b))
            modes.append("read")
        else:
            return None
    return out, a, modes

def trace(F, word):
    path = [F]
    for b in word:
        path.append(apply(path[-1], b))
    return path

def degrees(F):
    return tuple(max((sum(k) for k in v), default=0) for v in F)

def face(p, n):
    return {k: c for k, c in p.items() if sum(k) == n}

def scalar_test(P, Q, R, S):
    return times(power(Q, 2), power(R, 3)) == times(power(S, 2), power(P, 3))

def lin(a, b):
    return sum(x * y for x, y in zip(a, b))

def fmsolve(rows, n):
    # Each non-strict integer constraint is a*x >= b. Strict homogeneous
    # inequalities get RHS 1; equalities are represented in both directions.
    if n == 0:
        ck(all(b <= 0 for a, b in rows), "empty-dimensional feasibility")
        return ()
    hi = [(a, b) for a, b in rows if a[0] < 0]
    lo = [(a, b) for a, b in rows if a[0] > 0]
    proj = [(a[1:], b) for a, b in rows if a[0] == 0]
    for a, b in lo:
        for c, d in hi:
            proj.append((tuple(-c[0]*i + a[0]*j for i,j in zip(a[1:], c[1:])), -c[0]*b + a[0]*d))
    # Domination by an identical left side keeps the finite eliminator small.
    merged = {}
    for v, t in proj:
        if v not in merged or t > merged[v]:
            merged[v] = t
    tail = fmsolve(merged.items(), n-1)
    def bound(row):
        a, b = row
        return (b - lin(a[1:], tail)) * Fraction(1, a[0])
    lower = max(map(bound, lo), default=None)
    upper = min(map(bound, hi), default=None)
    ck(lower is None or upper is None or lower <= upper, "interval lift")
    head = lower if lower is not None else upper if upper is not None else 0
    answer = (head,) + tail
    ck(all(lin(a, answer) >= b for a, b in rows), "recover rows")
    return answer

def compress(W, support):
    constraints = {(v, 1) for v in ((1,0,0), (0,1,0), (0,0,1))}
    for a in support:
        for b in support:
            if W(a) <= W(b):
                v = tuple(y-x for x,y in zip(a,b))
                constraints.add((v, int(W(a) < W(b))))
    raw = fmsolve(sorted(constraints), 3)
    den = 1
    for r in raw:
        den = lcm(den, r.denominator)
    return tuple(int(x * den) for x in raw)

def checks():
    x, y, z = V
    ck(degrees(V) == (1,1,1), "initial degrees")
    ck(degrees((times(x,y),z,ONE)) == (2,1,0), "mixed coordinate degree")
    ck(compress(lambda k:lin((3,2,2),k),[(2,0,0),(0,3,0)]) == (3,2,2), "common denominator")
    ck(face(plus(x, ONE), 1) == x and face(plus(x, ONE), 0) == ONE, "exact layer")
    ck(lin((2,3,7),(7,5,2)) == 43, "weighted dot")
    ck(fmsolve([((2,), 3), ((-1,), -2)], 1) == (Fraction(3,2),), "rational endpoint")
    ck(fmsolve([((-3,), 1)], 1) == (Fraction(-1,3),), "upper endpoint")
    ck(fmsolve([((0,1),2),((2,-1),0),((-3,0),-6)], 2) == (1,2), "two-dimensional lift")
    yshift, zshift = (1,1,ONE), (2,1,ONE)
    swap = [(1,1,z), (2,1,scale(-1,y)), (1,1,z)]
    ck(execute(V, swap) == (x,z,scale(-1,y)), "passive swap")
    count = 0
    for n in (8,10,11):
        for rep in (1,3,9):
            a = (0,2,power(z,n))
            b = (1,1,plus(x,scale(-1,power(z,n))))
            c = (2,1,plus(x,scale(-1,power(y,n))))
            end = (0,3,scale(-3,power(y,n)))
            mid = [yshift]*rep + [b] + swap + [c] + [zshift]*rep
            answer = sweep(a, mid)
            ck(answer is not None, "two reads admissible")
            moved, boundary, modes = answer
            ck(modes == ["clean"]*rep+["read"]+["clean"]*3+["read"]+["clean"]*rep, "two distinct live reads")
            ck(boundary[2] == power(y,n), "transported support")
            ck(moved[rep][2] == scale(2,x) and moved[-rep-1][2] == scale(2,x), "both reverse signs")
            ck(sweep(a, [c]) is None and sweep(a, [a]) is None, "blocked feedback")
            old = [a]+mid+[end]
            new = moved+[merge(boundary,end)]
            oldtrace = trace(V,old)
            ck(execute(V,old) == execute(V,new), "all coordinates")
            ck([rank(g) for g in oldtrace] == [3]+[n+2]*(len(old)-1)+[3], "reachable roof")
            ck(len(new) + 1 == len(old) and rank(execute(V,new)) == 3, "exact length")
            ck(all(degrees(g) == (n,1,1) for g in oldtrace[1:-1]), "degree plateau")
            count += 1
    # Distinct endpoints, common spectator z. Nonadjacent x-letters fuse
    # after a true y-read; an initially high y permits a real right y-drop.
    for rep in (1,4,12):
        y0 = (1,1,power(z,8))
        a = (0,1,power(z,11))
        b = (1,1,plus(x,scale(-1,power(z,11))))
        x1 = (0,1,ONE)
        e = (1,1,scale(-1,power(z,8)))
        pre = [y0]
        mid = [b] + [yshift]*rep
        emitted, car, modes = sweep(a, mid)
        old = pre+[a]+mid+[x1,e]
        new = pre+emitted+[merge(car,x1),e]
        frames = trace(V, old)
        ck([rank(g) for g in frames] == [3,10]+[20]*(len(old)-2)+[13], "cross peak")
        ck(all(face(g[2],1) == z for g in frames), "spectator face")
        ck(execute(V,new) == execute(V,old) and len(old) == len(new)+1, "cross shortening")
    ck(scalar_test(power(x,2),power(x,3),power(z,2),power(z,3)), "matching scalar")
    ck(not scalar_test(power(x,2),power(x,3),power(z,2),scale(2,power(z,3))), "nonmatching scalar")
    W = lambda k: (lin((1,1,0),k),lin((-2,1,1),k))
    s = [(0,0,0),(1,0,0),(0,1,0),(0,0,1),(2,1,0),(3,0,3)]
    totals = [tuple(a[i]+b[i]+c[i] for i in range(3)) for a,b,c in zip(s,s[1:]+s[:1],s[2:]+s[:2])]
    window = s + totals
    w = compress(W, window)
    ck(min(w) > 0 and all((W(a)<=W(b)) == (lin(w,a)<=lin(w,b)) for a in window for b in window), "window transfer")
    ck(W((2,1,0)) == W((3,0,3)) and lin(w,(2,1,0)) == lin(w,(3,0,3)), "rank tie")
    ck(compress(lambda k:(k[0],k[1],k[2]),[(1,0,0),(0,3,0),(0,0,8)]) == (10,3,1), "strict rows")
    return count

def controls(src):
    table = [
        ('out.append(' + 'back(a, b))', 'out.append(b)'),
        ('            a' + ' = pull(a, b)', '            a = a'),
        ('if a[0] ' + '== b[0]:', 'if a[0] != b[0]:'),
        ('elif not read' + '(a[2], b[0]):', 'elif read(a[2], b[0]):'),
        ('path.append(app' + 'ly(path[-1], b))', 'path.append(apply(F, b))'),
        ('sum(k) f' + 'or k in v', 'max(k) for k in v'),
        ('if sum(' + 'k) == n', 'if sum(k) != n'),
        ('power(S, 2),' + ' power(P, 3)', 'power(S, 3), power(P, 3)'),
        ('sum(x * y for x,' + ' y in zip(a, b))', 'sum(x + y for x, y in zip(a, b))'),
        ('if a[0' + '] < 0]', 'if a[0] > 0]'),
        ('if a[0' + '] > 0]', 'if a[0] < 0]'),
        ('for a, b in ro' + 'ws if a[0] == 0', 'for a, b in rows if a[0] != 0'),
        ('-c[0]*b ' + '+ a[0]*d', 'c[0]*b + a[0]*d'),
        ('b - lin(a[' + '1:], tail)', 'b + lin(a[1:], tail)'),
        ('tuple(y-x for x' + ',y in zip(a,b))', 'tuple(x-y for x,y in zip(a,b))'),
        ('int(W(a)' + ' < W(b))', 'int(W(a) <= W(b))'),
        ('den = lcm(den,' + ' r.denominator)', 'den = 1'),
        ('ev(b[2], a' + 'pply(V, a))', 'ev(b[2], apply(V, inv(a)))'),
    ]
    for a, b in table:
        body, tail = src.split("def " + "checks():", 1)
        ck(body.count(a) == 1, "ambiguous anchor")
        ns = {"__name__": "model_mutant"}
        exec(compile(body.replace(a, b) + "def checks():" + tail, "<model>", "exec"), ns)
        try:
            ns["checks"]()
        except ns["CheckError"]:
            continue
        raise CheckError("survivor: " + a)
    return len(table)

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    ck(sys.version_info[:2] >= (3, 9), "Python 3.9+")
    n = checks()
    m = controls(Path(__file__).read_text(encoding="utf-8"))
    print("double_read_roofs={} cross_roofs=3 window_tests=2 controls={}".format(n, m))

if __name__ == "__main__":
    main()
