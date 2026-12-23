"""Exact sparse calculations over the prime field. No computer algebra dependencies."""
O = (0, 0, 0)
I = {O: 1}
X = {(1, 0, 0): 1}
Y = {(0, 1, 0): 1}
Z = {(0, 0, 1): 1}


def add(p, q, a=1):
    z = dict(p)
    for k, v in q.items():
        z[k] = (z.get(k, 0) + a*v) % 5
    return {k: v for k, v in z.items() if v}


def mul(p, q):
    z = {}
    for i, a in p.items():
        for j, b in q.items():
            k = tuple(u+v for u, v in zip(i, j))
            z[k] = (z.get(k, 0) + a*b) % 5
    return {k: c for k, c in z.items() if c}


def power(p, n):
    r = I
    for bit in bin(n)[2:]:
        r = mul(r, r)
        if bit == "1":
            r = mul(r, p)
    return r


def face(p, w):
    tags = {k: sum(i*j for i, j in zip(w, k)) for k in p}
    height = max(tags.values(), default=-1)
    return height, {k: p[k] for k in p if tags[k] == height}


def profile(heights):
    peak = max(heights)
    return len(heights)-1, peak, heights.count(peak)


# END CORE
import ast
import itertools
import json
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


def need(ok, why):
    if not ok:
        raise CheckError(why)


def test(g, full):
    plus, times, pw, top, rank = (g[s] for s in ("add", "mul", "power", "face", "profile"))
    w = (1, 1, 1)
    need(plus(X, X, 4) == {} and plus(Y, X, 3) == {(1, 0, 0): 3, (0, 1, 0): 1}, "field sum")
    need(times(plus(I, Y, 2), plus(X, Y, 3)) == {(1, 0, 0): 1, (0, 1, 0): 3, (1, 1, 0): 2, (0, 2, 0): 1}, "convolution")
    need(pw(X, 0) == I and pw(Y, 5) == {(0, 5, 0): 1} and pw(plus(I, Y), 2) == {O: 1, (0, 1, 0): 2, (0, 2, 0): 1}, "power")
    need(top({}, w) == (-1, {}) and top(plus(X, Y, 2), (3, 1, 1)) == (3, X), "weight face")
    need(rank([3, 8, 8, 4]) == (3, 8, 2) and rank([3]) == (0, 3, 1), "peak profile")
    f = pw(X, 2)
    g0 = plus(plus(pw(X, 3), pw(X, 2)), Y)
    c = plus(pw(g0, 2), pw(f, 3), -1)
    fg = times(f, g0)
    need(top(c, w) == (5, {(5, 0, 0): 2}) and top(plus(c, fg, -2), w)[0] == 4, "collinear collision")
    orders = (1, 4, 5, 6, 10, 15, 25, 26, 50, 125) if full else (5,)
    faces = collisions = 0
    for m in orders:
        p, q = pw(c, m), pw(fg, m)
        results = [top(plus(p, q, a), w)[0] for a in range(5)]
        exceptional = (-pow(2, m, 5)) % 5
        need(sum(h < 5*m for h in results) == 1 and results[exceptional] < 5*m, "one pencil pivot vanishes")
        need(min(results) >= 4*m and results[0] == 5*m, "all member degrees in this example")
        combo = times(p, plus(f, I, 2))
        need(top(combo, w)[0] == 5*m+2 and 6*m >= 4*m+2 and top(combo, w)[0] >= 4*m+2, "common cusp power without former gap")
        if m in (1, 5, 25, 125):
            need(results[exceptional] == 4*m, "exceptional coefficient can still attain the bound")
        faces += 5
        collisions += 1
    f0, g1 = plus(Y, pw(X, 2)), plus(Z, pw(X, 3))
    inner = plus(pw(g1, 2), pw(f0, 3), -1)
    h = plus(X, inner)
    need(top(h, w) == (5, {(4, 1, 0): 2}) and plus(h, inner, -1) == X, "outer cancellation outside the leading subalgebra")
    need(top(plus(X, pw(Y, 2)), (3, 1, 1))[0] == 3, "inactive weighted profile")
    need(rank([3, 4]) == (1, 4, 1), "growing endpoint")
    frame_degrees = []
    delta = plus(times(X, Z), pw(Y, 2))
    nz = plus(plus(X, times(Y, delta), -2), times(Z, pw(delta, 2)), -1)
    ny = plus(Y, times(Z, delta))
    for a, b, c in itertools.product(range(1, 5) if full else (1,), repeat=3):
        w0 = (a, b, c)
        d = max(a+c, 2*b)
        got = tuple(top(p, w0)[0] for p in (nz, ny, Z))
        need(got == (c+2*d, c+d, c), "actual three coordinates")
        frame_degrees.append(got)
    return len(orders), faces, collisions, len(frame_degrees)


CHANGES = {
    "add": (("z = dict(p)", "z = {}"), ("+ a*v) % 5", "+ a+v) % 5")),
    "mul": (("u+v for u, v", "u+v+1 for u, v"), ("+ a*b) % 5", "+ a+b) % 5")),
    "power": (("r = I", "r = {}"), ('bit == "1"', 'bit == "0"')),
    "face": (("i*j for i, j", "i+j for i, j"), ("default=-1", "default=0")),
    "profile": (("len(heights)-1", "len(heights)"), ("heights.count(peak)", "heights.count(peak)+1")),
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    core = Path(__file__).read_text(encoding="ascii").split("# END CORE")[0]
    defs = [n for n in ast.parse(core).body if isinstance(n, ast.FunctionDef)]
    need([n.name for n in defs] == list(CHANGES), "production function inventory")
    orders, faces, collisions, weights = test(globals(), True)
    killed = 0
    for node in defs:
        sites = CHANGES[node.name]
        need(len(set(a for a, b in sites)) >= 2, "independent mutations")
        for before, after in sites:
            frag = ast.get_source_segment(core, node)
            need(before in frag and core.count(before) == 1 and before != after, "unique source anchor")
            env = {}
            exec(compile(core.replace(before, after), "<mutation>", "exec"), env)
            try:
                test(env, False)
            except CheckError:
                killed += 1
            else:
                raise CheckError("surviving mutation")
    print(json.dumps(dict(functions=len(defs), mutants=killed, orders=orders, pencil_members=faces, collisions=collisions, positive_weights=weights), sort_keys=True))


if __name__ == "__main__":
    main()
