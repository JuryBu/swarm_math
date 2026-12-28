"""Exact five-peg arithmetic; also checks the signed-colour obstruction."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
D = 5
X = tuple(range(D))
BASIS = (22, 41, 75, 131, 271, 519)


def ck(ok, msg):
    if not ok:
        raise ValueError(msg)


def red(word):
    a = []
    for j in word:
        if a and a[-1] == j:
            a.pop()
        else:
            a.append(j)
    return tuple(a)


def portrait(word):
    perm = list(X)
    sec = [[] for _ in X]
    for j in word:
        for i, x in enumerate(perm):
            if x == j:
                sec[i].append(j)
            perm[i] = (2*j-x) % D
    return tuple(perm), tuple(red(s) for s in sec)


def ident(word):
    word = red(word)
    if not word:
        return True
    p, s = portrait(word)
    return p == X and all(len(v) < len(word) and ident(v) for v in s)


def comm(a, b):
    return red(a[::-1] + b[::-1] + a + b)


def parity(w):
    return sum((w.count(i) % 2) << i for i in X)


def area(w):
    par = 0
    out = 0
    for j in w:
        for i in range(j+1, D):
            if par >> i & 1:
                out ^= 1 << (i*(i-1)//2+j)
        par ^= 1 << j
    return out


def pc(w):
    return parity(w) | (area(w) << 5)


def prod(x, y):
    v = x ^ y
    for j in X:
        if y >> j & 1:
            for i in range(j+1, D):
                if x >> i & 1:
                    v ^= 1 << (5+i*(i-1)//2+j)
    return v


def times(x, y):
    return tuple(prod(a, b) for a, b in zip(x, y))


def pack(x, off, size):
    return sum(((t >> off) & ((1 << size)-1)) << (i*size) for i, t in enumerate(x))


def ins(v, basis):
    while v:
        k = v.bit_length()-1
        if k not in basis:
            basis[k] = v
            return
        v ^= basis[k]


def rem(v, basis):
    for k in sorted(basis, reverse=True):
        if v >> k & 1:
            v ^= basis[k]
    return v


def canon(basis):
    b = basis.copy()
    for k in sorted(b):
        v = b.pop(k)
        b[k] = rem(v, b)
    return tuple(b[k] for k in sorted(b))


def root_schreier():
    reps = {X: ()}
    queue = [()]
    for w in queue:
        for j in X:
            v = w + (j,)
            p = portrait(v)[0]
            if p not in reps:
                reps[p] = v
                queue.append(v)
    ck(len(queue) == 10, "root order")
    words = set()
    for w in queue:
        for j in X:
            v = w + (j,)
            t = reps[portrait(v)[0]]
            words.add(red(v+t[::-1]))
    ck(len(words) == 33 and all(portrait(w)[0] == X for w in words), "root Schreier")
    return sorted(words)


def centre(words):
    us = []
    for w in words:
        us.append(tuple(pc(v) for v in (w,)+portrait(w)[1]))
    c, t = {}, {}
    for u in us:
        ins(pack(times(u, u), 5, 10), c)
        for v in us:
            mixed = tuple(x ^ y for x, y in zip(times(u, v), times(v, u)))
            ins(pack(mixed, 5, 10), c)
        x = u
        while True:
            f = pack(x, 0, 5)
            if not f:
                ins(pack(x, 5, 10), c)
                break
            k = f.bit_length()-1
            if k not in t:
                t[k] = x
                break
            x = times(x, t[k])
    ck(len(t) == 16 and len(c) == 56, "portrait parity and centre ranks")
    return c


def closure(c, r):
    space = {}
    for z in c.values():
        v = z & 1023
        for j in range(1, 6):
            child = (z >> (10*j)) & 1023
            v |= rem(child, r) << (10*j)
        ins(v, space)
    return {k: v for k, v in space.items() if k < 10}


def colours(d):
    good = []
    for bits in range(1 << (d-1)):
        v = tuple((bits >> i) & 1 for i in range(d))
        sig = []
        for j in range(d):
            signs = {v[(j+i) % d] ^ v[(j-i) % d] for i in range(1, (d+1)//2)}
            if len(signs) != 1:
                break
            sig.append(next(iter(signs)))
        if len(sig) == d:
            good.append(tuple(sig))
    return good


def paths():
    seen = {(0, 0)}
    walk = [(0, 0)]
    for x, p in walk:
        for j in X:
            if x == j:
                continue
            out = ((2*j-x) % D, p ^ (1 << j))
            if out not in seen:
                seen.add(out)
                walk.append(out)
    ck(len(seen) == 160, "all off-spine labels and endpoints")


def rank5(rows):
    b = {}
    for row in rows:
        v = list(row)
        for k in range(D):
            if not v[k]:
                continue
            if k not in b:
                inv = pow(v[k], -1, D)
                b[k] = [(x*inv) % D for x in v]
                break
            a = v[k]
            v = [(x-a*y) % D for x, y in zip(v, b[k])]
    return len(b)


def lev2(words):
    roots, sign = [], {}
    for w in words:
        s = portrait(w)[1]
        row = tuple(portrait(v)[0] for v in s)
        roots.append(row)
        ins(sum((len(v) % 2) << j for j, v in enumerate(s)), sign)
    rows = []
    for a in roots:
        for b in roots:
            v = []
            for p, q in zip(a, b):
                h = tuple(q[p[q.index(p.index(x))]] for x in X)
                ck(all(h[i] == (i+h[0]) % D for i in X), "rotation commutator")
                v.append(h[0])
            rows.append(v)
    r, s = rank5(rows), len(sign)
    ck((r, s) == (5, 4), "translation and reflection ranks")
    ck(10*(D**r)*(1 << s) == 500000, "level two quotient")


def parity_system(sections):
    a = [parity(w) for w in sections]
    return tuple(sum((a[i] >> ((r+t*i) % D)) & 1 for i in X) % 2 for r in X for t in (-1, 1))


def samples(words):
    ck(red((0, 1, 1, 0, 2)) == (2,), "free cancellation")
    ck(area((4, 0, 2, 1)) == 452, "oriented inversions")
    ck(pc((0, 3, 3, 4)) == 17, "collected parity")
    ck(prod(pc((1, 3)), pc((0, 4))) == pc((1, 3, 0, 4)), "central multiplication")
    for w in itertools.product(X, repeat=3):
        for z in ((2, 3), (1, 0), (4,)):
            ck(prod(pc(w), pc(z)) == pc(w+z), "product cross-term")
    for w in words:
        ck(not any(parity_system(portrait(w)[1])), "stabilizer portrait")
    for p, q in itertools.combinations(X, 2):
        for j in X:
            s = tuple((j,) if x in (p, q) else () for x in X)
            ck(sum(parity_system(s)) == 4, "two-slot obstruction")
    for i, j in itertools.permutations(X, 2):
        h = (2*i-j) % D
        w = (h, i, j, i)
        p, s = portrait(w+w)
        target = comm((h,), (j,))
        ck(p == X and s[h] in (target, target[::-1]), "branch commutator")
        ck(all(not s[x] for x in X if x != h), "rigid support")
    ck(ident((0, 1, 3, 2)*2), "full-tree torsion relation")
    ck(not ident((0, 1)*5), "root identity not tree identity")
    for w in itertools.product(X, repeat=4):
        z = red(w)
        ck(all(2*len(v) <= len(z)+1 for v in portrait(z)[1]), "contraction")


def certificate(c):
    words = [(0, i, (i+j) % D, j) for i in range(1, 5) for j in range(1, 5)]
    masks = [tuple(parity(v) for v in (w,)+portrait(w)[1]) for w in words]
    rows = [pack(times(p, p), 5, 10) for p in masks]
    for k, p in enumerate(masks):
        for q in masks[k+1:]:
            diff = tuple(u ^ v for u, v in zip(times(p, q), times(q, p)))
            rows.append(pack(diff, 5, 10))
    b = {}
    for z in rows:
        ins(z, b)
        for h in (0x3e1, 0x3d2, 0x314, 0x168):
            dual = sum(h << (10*j) for j in range(6))
            ck(bin(z & dual).count("1") % 2 == 0, "sum of all six area blocks")
    ck(len(rows) == 136 and canon(b) == canon(c), "independent sixteen-loop calculation")
    ck(sorted(b) == list(range(4, 60)), "binary certificate pivot columns")


def core():
    words = root_schreier()
    samples(words)
    lev2(words)
    paths()
    ck(len(colours(3)) == 4, "ternary contrast")
    for d in (5, 7, 9):
        ck(colours(d) == [(0,)*d], "odd reflection colours")
    c = centre(words)
    certificate(c)
    r = closure(c, {})
    ck(canon(r) == BASIS, "zero-child fibre")
    ck(canon(closure(c, r)) == BASIS, "invariant relation subspace")
    ck(5*(1 << (10-len(r))) == 80, "derived index")
    print("D5: root=10 level2=500000 pathstates=160 J-obstructions=50")
    print("class2 parity=16 centre=56 rel=6 stable=6 central-quotient-rank=4")
    print("K_ab=C5 x C2^4; order 80; finite arithmetic PASS")

# MUTANTS
MUT = {
    1: ("a[-1] == j",
         "a[-1] != j"),
    2: ("a.append(j)",
         "a.append((j+1) % D)"),
    3: ("if x == j:\n                sec",
         "if x != j:\n                sec"),
    4: ("sec[i].append(j)",
         "sec[(i+1) % D].append(j)"),
    5: ("perm[i] = (2*j-x) % D",
         "perm[i] = (2*j+x) % D"),
    6: ("return p == X and all",
         "return p != X and all"),
    7: ("a[::-1] + b[::-1] + a + b",
         "a + a[::-1] + b + b[::-1]"),
    8: ("(w.count(i) % 2) << i",
         "(w.count(i) % 2) << ((i+1) % D)"),
    9: ("if par >> i & 1:",
         "if par >> j & 1:"),
    10: ("out ^= 1 << (i*(i-1)//2+j)",
         "out ^= 1 << (i*(i-1)//2+(j+1))"),
    11: ("par ^= 1 << j",
         "par |= 1 << j"),
    12: ("(area(w) << 5)",
         "(area(w) << 4)"),
    13: ("v = x ^ y",
         "v = x | y"),
    14: ("if y >> j & 1:",
         "if y >> (j+1) & 1:"),
    15: ("if x >> i & 1:",
         "if x >> j & 1:"),
    16: ("v ^= 1 << (5+i*(i-1)//2+j)",
         "v ^= 1 << (6+i*(i-1)//2+j)"),
    17: ("tuple(prod(a, b) for a, b in zip(x, y))",
         "tuple(prod(a, a) for a, b in zip(x, y))"),
    18: ("((1 << size)-1)",
         "((1 << size)-2)"),
    19: ("basis[k] = v",
         "basis[k] = 1 << k"),
    20: ("if v >> k & 1:",
         "if not (v >> k & 1):"),
    21: ("b[k] = rem(v, b)",
         "b[k] = v"),
    22: ("queue.append(v)",
         "pass  # skip new transversal"),
    23: ("words.add(red(v+t[::-1]))",
         "words.add(red(v+t))"),
    24: ("tuple(pc(v) for v in (w,)+portrait(w)[1])",
         "tuple(pc(v) for v in ((),)+portrait(w)[1])"),
    25: ("f = pack(x, 0, 5)",
         "f = pack(x, 1, 5)"),
    26: ("ins(pack(x, 5, 10), c)",
         "ins(pack(x, 6, 10), c)"),
    27: ("v = z & 1023",
         "v = z & 511"),
    28: ("(z >> (10*j))",
         "(z >> (9*j))"),
    29: ("v |= rem(child, r) << (10*j)",
         "v |= rem(child, r) << (9*j)"),
    30: ("if k < 10}",
         "if k < 9}"),
    31: ("v[(j-i) % d]",
         "v[(j+i) % d]"),
    32: ("if len(signs) != 1:",
         "if len(signs) == 1:"),
    33: ("out = ((2*j-x) % D, p ^ (1 << j))",
         "out = ((2*j-x) % D, p & (1 << j))"),
    34: ("rows.append(v)",
         "rows.append([v[0]]*5)"),
    35: ("(len(v) % 2) << j",
         "(len(v) % 2) << 0"),
    36: ("q[p[q.index(p.index(x))]]",
         "q[p[p.index(q.index(x))]]"),
    37: ("(r+t*i) % D",
         "(r+t*0) % D"),
    38: ("x in (p, q)",
         "x in (p,)"),
    39: ("h = (2*i-j) % D",
         "h = (i-j) % D"),
    40: ("w = (h, i, j, i)",
         "w = (h, i, j, h)"),
    41: ("ck(ident((0, 1, 3, 2)*2)",
         "ck(ident((0, 1, 4, 2)*2)"),
    42: ("colours(3)",
         "colours(5)"),
    43: ("len(r))) == 80",
         "len(c))) == 80"),
    44: ("ck(not ident((0, 1)*5)",
         "ck(not ident((0, 0)*5)"),
}


def mutations(src):
    marker = "\n# MUTANTS\n"
    head, tail = src.split(marker)
    target = os.environ.get("HANOI_MUTATION_DIR")
    if target is None:
        target = str(Path(__file__).resolve().parent)
    with tempfile.TemporaryDirectory(dir=target) as folder:
        for n, (old, new) in MUT.items():
            ck(head.count(old) == 1 and old != new, "bad mutation location %d" % n)
            f = Path(folder).joinpath("mutant_%02d.py" % n)
            f.write_bytes((head.replace(old, new, 1)+marker+tail).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if not __debug__:
                cmd.append("-O")
            run = subprocess.run(cmd+[str(f), "--core"], capture_output=True, timeout=8)
            ck(run.returncode == 7 and run.stdout.startswith(b"REJECT:"), "uncaught mutant %d" % n)
    print("physical single-line mutants rejected: %d/%d" % (len(MUT), len(MUT)))


def main():
    src = Path(__file__).read_bytes()
    s = src.decode("ascii")
    ck(b"\r" not in src and max(map(len, src.splitlines())) <= 115, "source format")
    tree = ast.parse(s)
    ck(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(tree)), "source tokens")
    ck(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(tree)), "float")
    core()
    if "--mutations" in sys.argv[1:]:
        mutations(s)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, IndexError, KeyError, OverflowError) as exc:
        print("REJECT:", exc)
        sys.exit(7)

