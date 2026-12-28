from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import ast
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathFail(Exception):
    pass


def ck(ok, name):
    if not ok:
        raise MathFail(name)


def q(a, b=0, c=0, d=0):
    return tuple(map(F, (a, b, c, d)))


ZERO = q(0)
ONE = q(1)
I = q(0, 1)
J = q(0, 0, 1)
K = q(0, 0, 0, 1)


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def mul(x, y):
    a, b, c, d = x
    w, u, v, t = y
    s0 = a*w-b*u-c*v-d*t
    s1 = a*u+b*w+c*t-d*v
    s2 = a*v-b*t+c*w+d*u
    s3 = a*t+b*v-c*u+d*w
    return s0, s1, s2, s3


def inv(x):
    a, b, c, d = x
    norm = a*a+b*b+c*c+d*d
    ck(norm != 0, "inverse of zero")
    scale = norm ** (-1)
    return tuple(z*scale for z in (a, -b, -c, -d))


def rank(m):
    a = [list(row) for row in m]
    r = 0
    for j in range(len(a[0])):
        i = next((i for i in range(r, len(a)) if a[i][j] != ZERO), None)
        if i is None:
            continue
        a[r], a[i] = a[i], a[r]
        scale = inv(a[r][j])
        a[r] = [mul(scale, x) for x in a[r]]
        for i in range(r+1, len(a)):
            scale = a[i][j]
            a[i] = [sub(x, mul(scale, y)) for x, y in zip(a[i], a[r])]
        r += 1
    return r


def raw(a, b, twist):
    A = inv(a)
    B = inv(b)
    e = ONE
    if twist:
        return [[e, a, a, e], [e, B, B, e], [e, a, e, b], [e, B, e, A]]
    return [[e, e, e, b], [e, B, e, e], [a, a, e, b], [e, B, A, A]]


def vert(x, y, twist):
    wrap, y = divmod(y, 4)
    x = (x+2*wrap*twist) % 4
    if x % 2:
        return (x-1)//2+2*(y//2)
    return 4+x//2+2*(y//2)


def rot(f):
    return f[f.index(min(f)):] + f[:f.index(min(f))]


def grid(twist):
    faces = []
    for x, y in product(range(4), repeat=2):
        if x % 2 != y % 2:
            continue
        face = tuple(vert(u, v, twist) for u, v in ((x-1,y), (x,y-1), (x+1,y), (x,y+1)))
        faces.append(rot(face))
    return faces


def edge(p, w):
    return tuple(sorted((p, w)))


def stats(faces):
    ev = Counter()
    nbr = defaultdict(set)
    links = defaultdict(list)
    for f in faces:
        ck(len(set(f)) == 4, "embedded face")
        for j, v in enumerate(f):
            prev, nex = f[j-1], f[(j+1) % 4]
            ev[v, nex] += 1
            nbr[v].add(nex)
            links[v].append(edge(prev, nex))
    ck(all(i == 1 and ev[y, x] == 1 for (x, y), i in ev.items()), "oriented surface")
    for v, pairs in links.items():
        nc = Counter(t for pair in pairs for t in pair)
        ck(set(nc) == nbr[v] and set(nc.values()) == {2}, "link degrees")
        seen = {next(iter(nc))}
        for _ in nc:
            for pair in pairs:
                if seen.intersection(pair):
                    seen.update(pair)
        ck(seen == set(nc), "link connected")
    deg = 0
    g = {v: set(n) for v, n in nbr.items()}
    while g:
        v = min(g, key=lambda t: (len(g[t]), t))
        deg = max(deg, len(g[v]))
        for t in g.pop(v):
            g[t].remove(v)
    return len(nbr), len(ev)//2, len(faces), deg, max(map(len, nbr.values()))


def free_inv(w):
    return tuple(-t for t in reversed(w))


def reduce_word(w):
    s = []
    for t in w:
        if s and s[-1] == -t:
            s.pop()
        else:
            s.append(t)
    return tuple(s)


def free_mat(t):
    a, b, A, B, e = (1,), (2,), (-1,), (-2,), ()
    if t:
        return [[e,a,a,e],[e,B,B,e],[e,a,e,b],[e,B,e,A]]
    return [[e,e,e,b],[e,B,e,e],[a,a,e,b],[e,B,A,A]]


def hol(f, bw, ix, op, identity):
    val = identity
    for i, x in enumerate(f):
        y = f[(i+1) % 4]
        z = bw(x,y) if i % 2 == 0 else ix(bw(y,x))
        val = op(val, z)
    return val


def defects(fs, bw):
    return [i for i, f in enumerate(fs) if hol(f, bw, inv, mul, ONE) != ONE]


def dot(x, y):
    z = ZERO
    for u, v in zip(x, y):
        z = add(z, mul(u, v))
    return z


def lifts(m):
    pts = {i: [ONE if j == i else ZERO for j in range(4)] for i in range(4)}
    hyp = {4+j: [r[j] for r in m] for j in range(4)}
    return pts, hyp


def split(fs, k, new, labels, black):
    f = fs[k]
    if not black:
        f = f[1:] + f[:1]
    p, w, b, z = f
    labels[new] = labels[p]
    g = (p, w, new, z)
    h = (new, w, b, z)
    if not black:
        g, h = g[1:] + g[:1], h[1:] + h[:1]
    return fs[:k]+[g,h]+fs[k+1:]


def joined(fs, index, pts, hyp):
    rim = fs[index]
    copied = {x: 8+x for x in range(8)}
    for j, v in enumerate(rim):
        copied[v] = rim[-j % 4]
    for x in range(8):
        y = copied[x]
        if y < 8:
            continue
        if x < 4:
            pts[y] = pts[rim[0]]
        else:
            hyp[y] = hyp[rim[1]]
    disk = fs[:index]+fs[index+1:]
    return disk + [tuple(copied[x] for x in f) for f in disk]


def witness(t):
    fs = grid(t)
    ck(stats(fs) == (8, 16, 8, 4, 4), "torus topology")
    m = raw(I, J, t)
    p, h = lifts(m)
    bw = lambda i, j: dot(p[i], h[j])
    ck(all(bw(i,j+4) == m[i][j] != ZERO for i,j in product(range(4), repeat=2)), "rank four lifts")
    bad = defects(fs, bw)
    ck(len(bad) == 1 and hol(fs[bad[0]], bw, inv, mul, ONE) == q(-1), "single defect")
    fm = free_mat(t)
    words = [hol(f, lambda i,j: fm[i][j-4], free_inv, lambda x,y: reduce_word(x+y), ()) for f in fs]
    target = words[bad[0]]
    ck(all(not w for i,w in enumerate(words) if i != bad[0]), "symbolic flatness")
    ck(target == (1,2,-1,-2), "free commutator")
    ix = next(i for i in range(8) if i not in bad)
    merged = joined(fs, ix, p, h)
    ck(stats(merged) == (12, 28, 14, 4, 6), "genus two topology")
    ck(len(defects(merged, bw)) == 1, "genus two defect")
    enlarged = split(fs, ix, 20, p, True)
    enlarged = split(enlarged, len(enlarged)-1, 21, h, False)
    ck(stats(enlarged) == (10, 20, 10, 4, 5) or stats(enlarged) == (10, 20, 10, 4, 6), "splits")
    ck(len(defects(enlarged, bw)) == 1, "split defect")
    return target


def suite():
    a, b = q(1,2,3,4), q(4,3,2,1)
    ck(mul(a,b) == q(-12,6,24,12), "Hamilton product")
    ck(mul(I,J) == K and mul(J,I) == q(0,0,0,-1), "order")
    ck(inv(a) == q(F(1,30), F(-1,15), F(-1,10), F(-2,15)), "rational inverse")
    ck(dot([a,b],[b,a]) == add(mul(a,b),mul(b,a)), "bilinear pairing")
    ck(rank([[I,J],[mul(K,I),mul(K,J)]]) == 1, "left row dependency")
    for t in (0,1):
        for x,y in ((I,J),(a,b),(J,I),(ONE,I),(J,ONE),(a,a),(a,inv(a)),(q(2),q(3))):
            singular = (x == y or x == inv(y)) if t else (x == ONE or y == ONE)
            ck((rank(raw(x,y,t)) < 4) == singular, "planar rank criterion")
        witness(t)


def factors(m):
    a = [list(row) for row in m]
    piv = []
    for j in range(len(a[0])):
        r = len(piv)
        i = next((i for i in range(r,len(a)) if a[i][j] != ZERO), None)
        if i is None:
            continue
        a[i], a[r] = a[r], a[i]
        invp = inv(a[r][j])
        a[r] = [mul(invp,x) for x in a[r]]
        for i in range(len(a)):
            if i != r:
                s = a[i][j]
                a[i] = [sub(x,mul(s,y)) for x,y in zip(a[i],a[r])]
        piv.append(j)
    pts = [[row[j] for j in piv] for row in m]
    hyp = [[row[j] for row in a[:len(piv)]] for j in range(len(a[0]))]
    ck(all(dot(pts[i],hyp[j]) == x for i,row in enumerate(m) for j,x in enumerate(row)), "factorization")
    return pts,hyp


def expansion(fs):
    p = 3
    nxt = {}
    for f in fs:
        if p in f:
            j = f.index(p)
            nxt[f[j-1]] = f[(j+1) % 4]
    ring = [min(nxt)]
    while len(ring) < 4:
        ring.append(nxt[ring[-1]])
    for k in range(2):
        w,mid,z = (ring[(k+j) % 4] for j in range(3))
        out = []
        for f in fs:
            out.append(tuple(8 if u == p and mid in f else u for u in f))
        yield out + [(p,z,8,w)]


def balanced(t):
    fs = grid(t)
    a, b = q(2,1,2,3), q(3,-1,1,2)
    m = raw(a,b,t)
    if t:
        j = mul(inv(sub(a,ONE)),sub(b,ONE))
        ker = [q(-1), sub(ZERO,j), j, ONE]
    else:
        ker = [b, sub(ZERO,b), sub(ZERO,b), ONE]
    ck(all(dot(r,ker) == ZERO for r in m[:3]), "kernel")
    for fs2 in expansion(fs):
        ck(stats(fs2) == (9,18,9,3,5), "balanced map")
        mat = m[:3] + [m[3][:],m[3][:]]
        for row,v in ((3,3),(4,8)):
            seen = {x-4 for f in fs2 if v in f for x in (f[1],f[3])}
            miss, = set(range(4))-seen
            alt = mat[row][:]
            alt[miss] = ZERO
            mat[row][miss] = mul(sub(ZERO,dot(alt,ker)),inv(ker[miss]))
        ck(rank(mat) == 3, "completion")
        pts,hyp = factors(mat)
        bw = lambda i,j: dot(pts[4 if i == 8 else i], hyp[j-4])
        ck(all(bw(i,j) != ZERO for f in fs2 for i in f[::2] for j in f[1::2]), "edge nonincidence")
        ck(len(defects(fs2, bw)) == 1, "balanced defect")
    for x,y in ((a,a if t else ONE),(a,inv(a)) if t else (ONE,b)):
        pts,hyp = factors(raw(x,y,t))
        ck(len(pts[0]) <= 3 and not defects(fs,lambda i,j: dot(pts[i],hyp[j-4])), "planar control")


def more():
    ck(len(factors([[ONE,I],[J,mul(J,I)]])[0][0]) == 1, "rank-one factor size")
    factors([[I,J]])
    factors([[I,J,K],[J,I,ONE],[mul(K,I),mul(K,J),mul(K,K)]])
    for t in (0,1):
        balanced(t)
    for x in (ZERO, ONE, I, J, q(2), q(2,1,2,3)):
        m = [[ONE,ONE,ONE,ONE],[ONE,ONE,q(2),ONE],[ONE,ONE,ONE,q(2)],[ONE,q(2),ONE,x]]
        ck(rank(m) == 4, "arbitrary labels wall")
    # Rows: top-left, top-right, west middle, upper interior, lower interior black vertices.
    crown = [(0,1,2,3),(0,1,2,4),(1,2,3,4),(0,1,3,4),(0,2,3,4)]
    ck(all(sum(i in s for s in crown) == 4 for i in range(5)), "crown degrees")


def validate_mode(opt):
    return sys.flags.dont_write_bytecode == 1 and sys.flags.no_site == 1 and sys.flags.optimize == opt


def run_checks():
    suite()
    more()


def mutations():
    return [
        ("s0 =", "-b*u", "+b*u"),
        ("s1 =", "+b*w", "-b*w"),
        ("s2 =", "+c*w", "-c*w"),
        ("s3 =", "+d*w", "-d*w"),
        ("norm =", "+d*d", "-d*d"),
        ("scale = norm", "(-1)", "(1)"),
        ("return tuple(z*scale", "-b", "b"),
        ("return tuple(a-b", "a-b", "a+b"),
        ("return tuple(a+b", "a+b", "a-b"),
        ("a[r] = [mul(scale,", "mul(scale, x)", "mul(x, scale)"),
        ("a[i] = [sub(x, mul(scale,", "mul(scale, y)", "mul(y, scale)"),
        ("return [[e, a,", "[e, a, e, b]", "[e, a, a, b]"),
        ("return [[e, e, e, b]", "[a, a, e, b]", "[a, e, e, b]"),
        ("x = (x+2*wrap", "2*wrap", "0*wrap"),
        ("return 4+x//2", "2*(y//2)", "0*(y//2)"),
        ("return (x-1)//2", "(x-1)//2", "(x+1)//2"),
        ("deg = max(deg", "max", "min"),
        ("return len(nbr)", "len(ev)//2", "len(ev)"),
        ("return tuple(-t", "-t", "t"),
        ("if s and s[-1]", "== -t", "== t"),
        ("return [[e,a,a,e]", "[e,B,e,A]", "[e,B,e,a]"),
        ("return [[e,e,e,b]", "[e,B,A,A]", "[e,B,a,A]"),
        ("val = op(val, z)", "op(val, z)", "op(z, val)"),
        ("z = add(z, mul(u, v))", "mul(u, v)", "mul(v, u)"),
        ("pts = {i: [ONE", "j == i", "j != i"),
        ("hyp = {4+j", "r[j]", "r[0]"),
        ("h = (new, w, b, z)", "b, z", "new, z"),
        ("copied[v] = rim", "-j % 4", "j % 4"),
        ("disk = fs[:index]", "index+1:", "index:"),
        ("a[r] = [mul(invp", "mul(invp,x)", "mul(x,invp)"),
        ("a[i] = [sub(x,mul(s,y))", "mul(s,y)", "mul(y,s)"),
        ("ker = [q(-1)", "sub(ZERO,j)", "j"),
        ("ker = [b,", "sub(ZERO,b), ONE", "b, ONE"),
        ("j = mul(inv(sub(a,ONE))", "inv(sub(a,ONE)),sub(b,ONE)", "sub(b,ONE),inv(sub(a,ONE))"),
        ("mat[row][miss] = mul(", "sub(ZERO,dot(alt,ker))", "dot(alt,ker)"),
    ]


def physical(source):
    p = source.index("def mutations():")
    lines = source[:p].splitlines(keepends=True)
    opt = sys.flags.optimize
    flags = ["-B", "-S"] + (["-O"] if opt else [])
    kills = 0
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder).joinpath("mut.py")
        for start, before, after in mutations():
            pos = [i for i,s in enumerate(lines) if s.lstrip().startswith(start)]
            if len(pos) != 1 or before not in lines[pos[0]]:
                raise ValueError("unguarded mutation "+start)
            changed = lines.copy()
            changed[pos[0]] = changed[pos[0]].replace(before,after,1)
            path.write_bytes(("".join(changed)+source[p:]).encode("ascii"))
            cp = subprocess.run([sys.executable]+flags+[str(path),"--trial",str(opt)],capture_output=True)
            if cp.returncode != 17 or cp.stderr or not cp.stdout.startswith(b"MATH_FAIL "):
                raise ValueError("invalid mutation outcome "+start+" "+repr((cp.returncode,cp.stdout,cp.stderr)))
            kills += 1
    return kills


def main():
    if sys.argv[1:2] == ["--trial"]:
        if not validate_mode(int(sys.argv[2])):
            return 18
        try:
            run_checks()
        except MathFail as exc:
            print("MATH_FAIL "+str(exc))
            return 17
        return 0
    if not validate_mode(sys.flags.optimize) or sys.flags.optimize not in (0,1):
        raise ValueError("use -B -S with optional -O")
    data = Path(__file__).read_bytes()
    source = data.decode("ascii")
    if b"\r" in data or not data.endswith(b"\n") or max(map(len,source.splitlines())) > 115:
        raise ValueError("source format")
    if any(isinstance(n,(ast.Div,ast.Assert)) or isinstance(n,ast.Constant) and isinstance(n.value,float)
           for n in ast.walk(ast.parse(source))):
        raise ValueError("source operations")
    run_checks()
    killed = physical(source)
    print("Two torus maps: each 7 flat, 1 free commutator; rational quaternion defect -1.")
    print("Both genus-two sums: 12 vertices, 28 edges, 14 faces; degeneracy 4, max degree 6.")
    print("Four balanced splits: rank 3; 8 flat faces and 1 defective face each.")
    print("Planar singular controls realized; noncommuting samples rank 4 on both unsplit maps.")
    print("Mathematical source mutants killed: %d/%d" % (killed,len(mutations())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
