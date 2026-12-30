"""Exact rational augmented chain verification for an inflated building set."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

INNER = (1, 2, 4, 8, 12, 13, 16, 32, 48, 64, 96, 112, 120, 124, 125, 126, 127)
TARGET = (1, 18, 123, 333, 444, 433, 488)


def need(ok, tag):
    if not ok:
        raise ValueError(tag)


def weight(x):
    return bin(x).count("1")


def consistent(b, n):
    top = (1 << n) - 1
    need(top in b and all(1 << i in b for i in range(n)), "BUILD")
    need(all(0 < x <= top for x in b), "GROUND")
    need(all((x | y) in b for x in b for y in b if x & y), "UNION")
    need(all((x & (x - 1)) in b for x in b if weight(x) > 1), "SUFFIX")


def families():
    inner = set(INNER)
    consistent(inner, 7)
    outer = set(range(1, 128))
    b = {s << 6 for s in inner} | {(s & 63) | (8128 if s & 64 else 0) for s in outer}
    consistent(b, 13)
    return inner, outer, b


def subs(x):
    y = x
    while True:
        yield y
        if not y:
            break
        y = (y - 1) & x


def mobius(b, n):
    good = []
    mu = {}
    for x in range(1 << n):
        part = [a for a in b if (a & x) == a]
        maximal = []
        for a in sorted(part, key=weight, reverse=True):
            if not any((a & c) == a for c in maximal):
                maximal.append(a)
        if any(weight(c) % 2 for c in maximal):
            continue
        m = -sum(mu.get(y, 0) for y in subs(x) if y != x) if x else 1
        mu[x] = m
        good.append(x)
    return mu


def check_seed():
    b = set(INNER)
    seed = {1 << i for i in range(7)} | {13, 48, 127}
    while True:
        new = seed | {a | c for a in seed for c in seed if a & c} | {a & (a - 1) for a in seed if weight(a) > 1}
        if new == seed:
            break
        seed = new
    need(seed == b, "SEED")
    expected = {0: 1, 12: -1, 48: -1, 96: -1, 60: 1, 108: 1, 120: 1, 125: -1, 126: -1}
    need(mobius(b, 7) == expected, "MOBIUS")


def compatible(x, y, b):
    return (x & y) in (x, y) or (not (x & y) and (x | y) not in b)


def nested_faces(b, top):
    # Full disjoint-antichain union condition, not just the flag test.
    def visit(face, candidates):
        yield face
        for i, x in enumerate(candidates):
            if any(not compatible(x, y, b) for y in face):
                continue
            unions = {0}
            for y in face:
                if not (x & y):
                    unions |= {u | y for u in unions if not (u & y)}
            if any((x | u) in b for u in unions if u):
                continue
            yield from visit(face + (x,), candidates[i + 1:])
    return list(visit((), sorted(b - {top})))


def chains(faces, char):
    layers = {}
    for f in faces:
        if all(weight(x & char) % 2 for x in f):
            layers.setdefault(len(f), []).append(f)
    return layers


def rational_rank(cols):
    # Fraction-free sparse rational elimination. Normalize by positive gcd.
    basis = {}
    for w in cols:
        while w:
            p = max(w)
            if p not in basis:
                basis[p] = w
                break
            v = basis[p]
            a, c = v[p], w[p]
            w = {j: a * w.get(j, 0) - c * v.get(j, 0) for j in w.keys() | v.keys()}
            w = {j: x for j, x in w.items() if x}
            if w:
                g = math.gcd(*w.values())
                w = {j: x // g for j, x in w.items()}
    return len(basis)


def hom(layers):
    # Index chain groups by cardinality: the empty simplex has index zero.
    top = max(layers)
    ranks = [0] * (top + 2)
    for k in range(1, top + 1):
        rows = {f: j for j, f in enumerate(layers[k - 1])}
        def columns():
            for f in layers[k]:
                yield {rows[f[:j] + f[j + 1:]]: (-1) ** j for j in range(k)}
        ranks[k] = rational_rank(columns())
    return {k: v for k in range(top + 1) if (v := len(layers[k]) - ranks[k] - ranks[k + 1])}


def conv(a, b):
    c = {}
    for i, x in a.items():
        for j, y in b.items():
            c[i+j] = c.get(i+j, 0) + x*y
    return c


def verify():
    check_seed()
    b, c, big = families()
    bf = nested_faces(b, 127)
    # In the complete block system, nested faces are precisely strict chains.
    def oc(x):
        yield ()
        for a in range(1, x):
            if (a & x) == a:
                for face in oc(a):
                    yield face + (a,)
    cf = list(oc(127))
    hs = [hom(chains(bf, i)) for i in range(128)]
    out = {k: hom(chains(cf, (1 << k) - 1)) for k in range(8)}
    need([out[k] for k in range(8)] == [{0: 1}, {}, {1: 1}, {}, {2: 5}, {}, {3: 61}, {3: 272}], "BOOLEAN")
    need(hs[-1] == {3: 1} and all(not hs[i] for i in range(127) if weight(i) % 2), "ODD")
    mu = mobius(big, 13)
    ans = [0] * 7
    counts = [0] * 7
    for i in range(128):
        for j in range(64):
            w = weight(i) + weight(j)
            if w % 2:
                continue
            a = weight(j) + weight(i) % 2
            h = conv(hs[i], out[a])
            need(all(2 * k == w for k in h), "OFF_DEGREE")
            z = h.get(w // 2, 0)
            need(z == abs(mu.get((i << 6) | j, 0)), "CROSS_CHECK")
            ans[w // 2] += z
            counts[w // 2] += 1
    need(counts == [math.comb(13, 2*k) for k in range(7)], "CHARACTERS")
    need(tuple(ans) == TARGET and ans[4] > ans[5] < ans[6], "VALLEY")
    odd = [(s, j, h) for s in range(128) for j in range(64) if (weight(s) + weight(j)) % 2
           if (h := conv(hs[s], out[weight(j) + weight(s) % 2]))]
    need(odd == [(127, 63, {6: 272})], "EXTENSION")
    print("blocks", len(big), "inner faces", len(bf), "outer faces", len(cf))
    print("characters", sum(counts), "rational Betti", *ans)


def mutate():
    p = Path(__file__)
    raw = p.read_bytes()
    need(raw.isascii() and b"\r" not in raw and max(map(len, raw.splitlines())) <= 115, "FORMAT")
    need(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(ast.parse(raw))), "AST")
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        f = Path(td, "variant.py")
        for a in INNER:
            for bit in (1, 2):
                vals = tuple((v ^ bit) if v == a else v for v in INNER)
                before = b"INNER = " + repr(INNER).encode()
                after = b"INNER = " + repr(vals).encode()
                need(raw.count(before) == 1 and set(vals) != set(INNER), "MUTATION")
                altered = raw.replace(before, after)
                need(sum(x != y for x, y in zip(raw.splitlines(), altered.splitlines())) == 1, "PHYSICAL")
                f.write_bytes(altered)
                flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
                r = subprocess.run([sys.executable] + flags + [str(f), "--seed"], capture_output=True)
                need((r.returncode, r.stdout, r.stderr) == (3, b"REJECT SEED\n", b""), "SURVIVOR")
                killed += 1
        base = b"    expected = " + raw.split(b"    expected = ", 1)[1].split(b"\n", 1)[0]
        signed = ast.literal_eval(base.split(b" = ", 1)[1].decode("ascii"))
        for key in signed:
            for delta in (1, -1, 2):
                wrong = dict(signed)
                wrong[key] += delta
                repl = b"    expected = " + repr(wrong).encode("ascii")
                need(raw.count(base) == 1, "SOURCE")
                altered = raw.replace(base, repl)
                need(sum(x != y for x, y in zip(raw.splitlines(), altered.splitlines())) == 1, "PHYSICAL")
                f.write_bytes(altered)
                r = subprocess.run([sys.executable] + flags + [str(f), "--seed"], capture_output=True)
                need((r.returncode, r.stdout, r.stderr) == (3, b"REJECT MOBIUS\n", b""), "MU_SURVIVOR")
                killed += 1
    print("single-line mutations rejected", killed)


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--seed"]:
            check_seed()
        elif sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            need(not sys.argv[1:], "ARGS")
            verify()
    except ValueError as exc:
        print("REJECT", exc)
        sys.exit(3)
