# -*- coding: utf-8 -*-
"""GGV finite coefficient and weighted homogeneous rank certificates."""
import ast
import json
import sys
from collections import defaultdict


class CheckError(RuntimeError):
    pass


def require(ok, msg):
    if not ok:
        raise CheckError(msg)


# CORE
def reciprocal(a, mod):
    x, y, b, c = a % mod, mod, 1, 0
    while y:
        k, r = divmod(x, y)
        x, y, b, c = y, r, c, b - k * c
    require(x == 1, "nonunit denominator")
    return b % mod


def jet(ts, mod):
    out = [-1]
    for n in range(1, len(ts)):
        s = (3 if n == 1 else 0) - 3 * ts[n]
        for i in range(1, n):
            j = n - i
            s += (n - 1) * out[i] * out[j] + 6 * ts[i] * out[j] - 3 * ts[i] * ts[j]
        out.append((s * reciprocal(2 * n - 1, mod)) % mod)
    return out


def response4(tt, base):
    # S = (U-U0)/2 modulo two; G0(0)=0 includes the constant correction.
    ans = []
    for n in range(len(tt)):
        z = 0
        for i in range(n + 1):
            j = n - i
            z += tt[i] * ((j + 1) * base[j] + int(j == 0))
            z += (base[i] + tt[i]) * (j + 1) * tt[j]
        ans.append(z % 2)
    return ans


def parity_detail(pp, tt):
    u = [x - y for x, y in zip(tt, pp)]
    g = [(i + 1) * y + int(i == 0) for i, y in enumerate(pp)]
    out = []
    for n in range(1, 2 * len(pp), 2):
        v = -3 * int(n == 1)
        if n < len(u):
            v -= 3 * u[n]
        for i in range(max(0, n + 1 - len(pp)), min(n + 1, len(pp))):
            j = n - i
            v += 3 * u[i] * u[j] - 2 * pp[i] * g[j]
        out.append(v)
    return out


def generators(q, p, g):
    d = 2 * q + 1
    require((g * g * (2 * d - 1) + 6 * g - 3) % p == 0, "root")
    la = 3 * (g - 1) * reciprocal((2 - 2 * d) * g - 3, p) % p
    pp, tt, gen = [{0: -1}], [{}], {}
    for n in range(1, 2 * d - 1):
        s = defaultdict(int)
        if n == 1:
            s[0] = 3
        for i in range(max(1, n - d), min(n, d + 1)):
            j = n - i
            for a, b, w in ((pp[i], pp[j], n - 1), (tt[i], pp[j], 6), (tt[i], tt[j], -3)):
                for x, v in a.items():
                    for y, u in b.items():
                        s[x + y] += w * v * u
        if n > d:
            gen[n] = {x: v % p for x, v in s.items() if v % p}
        elif n >= d - 1:
            h = g if n == d else la
            k = reciprocal((2 * n - 1) * h + 3, p)
            tt.append({x: v * k % p for x, v in s.items() if v % p})
            pp.append({x: v * h % p for x, v in tt[-1].items()})
        else:
            if n >= q:
                key = 1 << (4 * (n - q))
                tt.append({key: 1})
                s[key] -= 3
            else:
                tt.append({})
            k = reciprocal(2 * n - 1, p)
            pp.append({x: v * k % p for x, v in s.items() if v % p})
    return pp, tt, gen


def monomials(q, limit):
    ans = [[] for _ in range(limit + 1)]
    ans[0].append(0)
    for i in range(q):
        w = q + i
        for j in range(w, limit + 1):
            ans[j].extend(x + (1 << (4 * i)) for x in ans[j - w])
    return [sorted(a) for a in ans]


def lane(x, mask, p):
    # 64-bit slots, input per slot < 2^32. Truncated reciprocal gives q or q-1.
    quo = (x * ((1 << 32) // p) >> 32) & (mask * 4294967295)
    r = x - p * quo
    correction = ((r + (32768 - p) * mask) >> 15) & mask
    return r - p * correction


def addrow(row, pivots, ones, p):
    while row:
        w = (row.bit_length() - 1) // 64
        shift = 64 * w
        raw = row >> shift
        c = raw % p
        row ^= raw << shift
        if c:
            tail = pivots[w]
            if tail is None:
                pivots[w] = lane(lane(row, ones, p) * reciprocal(c, p), ones, p)
                return 1
            row += (p - c) * tail
    return 0


def remap(co, runs, holes, step, p, neg):
    raw = b"".join(co[start:end] for start, end in runs if start < len(co))
    direct = int.from_bytes(raw, "little")
    if neg:
        direct *= p - 1
    for j in holes:
        if 8 * j >= len(co):
            break
        b = co[8 * j]
        if b:
            direct += step[j] * (p - b if neg else b)
    return direct


def quotient(q, p, g, limit):
    require(limit < 16 * q and 2 <= q and p < 128, "width")
    require(all(p % j for j in range(2, p) if j * j <= p), "prime")
    _, _, gen = generators(q, p, g)
    bins = monomials(q, limit)
    prev, free, total, hist = {}, 0, 0, []
    for w, new in enumerate(bins):
        dim = free + len(new)
        require(dim * p * p < (1 << 32), "accumulator")
        ones = ((1 << (64 * dim)) - 1) // ((1 << 64) - 1)
        local = {a: (1 << (64 * (free + j))) for j, a in enumerate(new)}
        total += len(new)
        piv, rank = [None] * dim, 0
        table = dict(prev)
        table.update(local)
        for n in range(2 * q + 2, min(w, 4 * q) + 1):
            for mon in bins[w - n]:
                val = sum(c * table[k + mon] for k, c in gen[n].items())
                rank += addrow(lane(val, ones, p), piv, ones, p)
                if rank == dim:
                    break
            if rank == dim:
                break
        rem = dim - rank
        hist.append((total, dim, rank, rem))
        if rem == 0:
            return hist
        if not rank:
            prev = table
            free = rem
            continue
        sm = ((1 << (64 * rem)) - 1) // ((1 << 64) - 1)
        step = [0] * dim
        fj = 0
        holes = [j for j, v in enumerate(piv) if v is not None]
        runs = [(8 * (a + 1), 8 * b) for a, b in zip([-1] + holes, holes + [dim]) if b > a + 1]
        keep = 0
        while keep < free and piv[keep] is None:
            keep += 1
        for j in range(dim):
            if piv[j] is None:
                step[j] = 1 << (64 * fj)
                fj += 1
            else:
                co = piv[j].to_bytes(8 * j, "little")
                v = remap(co, runs, holes, step, p, True)
                step[j] = lane(v, sm, p)
        nxt = {a: step[free + j] for j, a in enumerate(new)}
        # Re-use the same projected coordinate vector once per layer.
        cache = {0: 0}
        for j in range(free):
            cache[1 << (64 * j)] = step[j]
        for a, val in prev.items():
            if val.bit_length() <= keep * 64:
                nxt[a] = val
                continue
            if val not in cache:
                co = val.to_bytes(8 * free, "little")
                v = remap(co, runs, holes, step, p, False)
                cache[val] = lane(v, sm, p)
            nxt[a] = cache[val]
        prev, free = nxt, rem
    return hist
# END CORE

def check_math():
    mod = 4096
    for q in (3, 4, 5, 6, 9):
        for b1, b2 in ((0, 0), (2, 0), (4, 12), (8, 4), (4, 0), (0, 4)):
            ts = [0] * (2 * q + 5)
            ts[1:3] = [b1, b2]
            for i in range(q, 2 * q + 2):
                ts[i] = ((7 * i * i + 3 * q) % 29) - 14
            pp = jet(ts, mod)
            require((pp[1] - 3 + 3 * b1) % mod == 0, "first coefficient")
            require((pp[2] - 3 + 4 * b1 * b1 + b2) % mod == 0, "fixed second coefficient")
            zero = jet([0] * len(ts), mod)
            require(all((a - b - t) % 2 == 0 for a, b, t in zip(pp, zero, ts)), "mod two")
            rr = response4(ts, zero)
            require(all((a - b - t + 2 * z) % 4 == 0 for a, b, t, z in zip(pp, zero, ts, rr)), "mod four jet")
            for n in range(1, len(ts)):
                sq = sum(pp[i] * pp[n - i] for i in range(n + 1))
                vt = sum(pp[i] * ts[n - i] for i in range(n + 1))
                tt = sum(ts[i] * ts[n - i] for i in range(n + 1))
                require(((1 - n) * sq + pp[n] - 3 * int(n == 1) - 6 * vt + 3 * tt - 3 * ts[n]) % mod == 0, "GGV")
            odd = parity_detail(pp, ts)
            require(all(a % mod == 0 for a in odd[:len(ts) // 2]), "odd original")
            for k, a in enumerate(odd):
                n = 2 * k + 1
                s = sum((3 * ts[i] * ts[n - i] - 6 * ts[i] * pp[n - i] + (1 - n) * pp[i] * pp[n - i])
                        for i in range(max(0, n + 1 - len(pp)), min(n + 1, len(pp))))
                if n < len(pp):
                    s += pp[n] - 3 * ts[n]
                require(a == s - 3 * int(n == 1), "odd identity")
            for j in (q, q + 1):
                ff = [0] * (j + 2)
                ff[1:3] = [b1, b2]
                aa = jet(ff, mod)
                ff[j] += 1
                bb = jet(ff, mod)
                aa1 = bb[j + 1] - aa[j + 1]
                formula = 18 * (j - 1) - 6 * (5 * j - 1) * b1
                require((aa1 * (2 * j - 1) * (2 * j + 1) - formula) % mod == 0, "shift one")
    for p in (37, 97, 113):
        coeff = (0, 1, p, p + 1, 2 * p - 1, 65535, (1 << 32) - 1)
        ones = sum(1 << (64 * j) for j in range(len(coeff)))
        x = sum(c << (64 * j) for j, c in enumerate(coeff))
        expect = sum((c % p) << (64 * j) for j, c in enumerate(coeff))
        require(lane(x, ones, p) == expect, "packed residues")
        basis = [None] * 3
        piv_count = 0
        for vec in ((2, 4, 6), (1, 2, 3), (0, 2, 0), (2, 5, 6), (1, 0, 0)):
            row = sum(c << (64 * j) for j, c in enumerate(vec))
            piv_count += addrow(row, basis, ones, p)
        require(piv_count == 3 and basis[1] == 0, "packed echelon")


def check_small():
    q, p, g, lim = 2, 37, 25, 16
    pp, tt, forms = generators(q, p, g)
    d = 2 * q + 1
    def evaluate(poly):
        return sum(b * (3 ** (a % 16)) * (5 ** (a // 16)) for a, b in poly.items()) % p
    ppv = list(map(evaluate, pp))
    ttv = list(map(evaluate, tt))
    require(ttv[2:4] == [3, 5], "free source")
    require(ttv[-1] * g % p == ppv[-1], "top")
    for n in range(1, 2 * d - 1):
        s = 3 * int(n == 1)
        for i in range(max(1, n - d), min(n - 1, d) + 1):
            j = n - i
            s += (n - 1) * ppv[i] * ppv[j] + 6 * ttv[i] * ppv[j] - 3 * ttv[i] * ttv[j]
        if n <= d:
            require((s - (2 * n - 1) * ppv[n] - 3 * ttv[n]) % p == 0, "low interpolation")
        else:
            require(s % p == evaluate(forms[n]), "high interpolation")
    true_bins = [sorted(a + 16 * b for a in range(lim + 1) for b in range(lim + 1) if 2 * a + 3 * b == w) for w in range(lim + 1)]
    require(monomials(q, lim) == true_bins, "monomial enumeration")
    hist = quotient(q, p, g, lim)
    for w in range(lim + 1):
        cols = sum(true_bins[:w + 1], [])
        idx = {x: j for j, x in enumerate(cols)}
        basis = {}
        for n, f in forms.items():
            if n > w:
                continue
            for mon in sum(true_bins[:w - n + 1], []):
                row = [0] * len(cols)
                for k, v in f.items():
                    row[idx[mon + k]] = v
                for j, c in enumerate(row):
                    if not c:
                        continue
                    if j not in basis:
                        basis[j] = [a * reciprocal(c, p) % p for a in row]
                        break
                    row[:] = [(a - c * b) % p for a, b in zip(row, basis[j])]
        require(w < len(hist) and hist[w][0] == len(cols) and hist[w][3] == len(cols) - len(basis), "all-row quotient")
    require((hist[-1][0], hist[-1][3]) == (30, 0), "full rank")


def check_controls(src):
    # Function-local unique source changes; compile transformed production code alone.
    edits = {
        "reciprocal": [("b - k * c", "b + k * c"), ("return b % mod", "return (b + 1) % mod")],
        "jet": [("3 if n == 1", "6 if n == 1"), ("- 3 * ts[i] * ts[j]", "+ 3 * ts[i] * ts[j]")],
        "response4": [("base[j] + int(j == 0)", "base[j] + int(j == 1)"), ("(base[i] + tt[i])", "(base[i] - 2 * tt[i])")],
        "parity_detail": [("x - y for", "x + y for"), ("(i + 1) * y", "(i + 2) * y")],
        "generators": [("s[0] = 3", "s[0] = 4"), ("s[key] -= 3", "s[key] -= 1")],
        "monomials": [("w = q + i", "w = q + i + 1"), ("for i in range(q):", "for i in range(q - 1):")],
        "lane": [("r = x - p * quo", "r = x - (p - 1) * quo"), ("32768 - p", "32767 - p")],
        "addrow": [("row += (p - c) * tail", "row += c * tail"), ("lane(lane(row, ones, p) * reciprocal(c, p)", "lane(lane(row, ones, p) * c")],
        "remap": [("direct *= p - 1", "direct *= p - 2"), ("p - b if neg else b", "p - b if not neg else b")],
        "quotient": [("remap(co, runs, holes, step, p, True)", "remap(co, runs, holes, step, p, False)"), ("remap(co, runs, holes, step, p, False)", "remap(co, runs, holes, step, p, True)")],
    }
    core = src.split("# CORE\n", 1)[1].split("# END CORE\n", 1)[0]
    orig = ast.parse(core)
    require(set(edits) == {f.name for f in orig.body if isinstance(f, ast.FunctionDef)}, "production AST coverage")
    successes = 0
    for f in orig.body:
        if not isinstance(f, ast.FunctionDef):
            continue
        lines = core.splitlines(True)
        part = "".join(lines[f.lineno - 1:f.end_lineno])
        for a, b in edits[f.name]:
            require(core.count(a) == 1 and part.count(a) == 1, "mutation anchor " + f.name)
            env = dict(globals())
            exec(compile(core.replace(a, b), "<mutation>", "exec"), env)
            try:
                for test in (check_math, check_small):
                    type(test)(test.__code__, env)()
            except CheckError:
                successes += 1
                continue
            raise CheckError("surviving mutation " + f.name + ": " + a)
    return successes


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    with open(__file__, "rb") as reader:
        raw = reader.read()
    require(b"\r" not in raw and not raw.startswith(b"\xef\xbb\xbf") and max(map(len, raw.splitlines())) <= 240, "source hygiene")
    src = raw.decode("ascii")
    tree = ast.parse(src, feature_version=(3, 9))
    require(not any(isinstance(n, (ast.Assert, ast.Div)) or (isinstance(n, ast.Constant) and isinstance(n.value, float)) for n in ast.walk(tree)), "syntax")
    for n in ast.walk(tree):
        require(not (isinstance(n, ast.Attribute) and n.attr == "bit_count") and n.__class__.__name__ != "Match", "version")
        require(not (isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow) and isinstance(n.right, ast.UnaryOp)), "negative power")
    check_math()
    check_small()
    nmut = check_controls(src)
    rows = []
    configs = [(15, 97, (5, 76), 108, 10020, 27), (16, 113, (6, 93), 124, 21872, 3)]
    if sys.argv[1:] == ["--extended-rank"]:
        configs.append((17, 97, (29, 89), 134, 32111, 3))
    elif len(sys.argv) == 6 and sys.argv[1] == "--rank":
        q, p, g, w = map(int, sys.argv[2:])
        h = quotient(q, p, g, w)
        print(json.dumps({"q": q, "p": p, "g": g, "W": len(h) - 1, "last": h[-1], "mutations": nmut}, sort_keys=True))
        return
    elif sys.argv[1:]:
        raise CheckError("expected no options, --extended-rank or --rank q p g W")
    for q, p, roots, w, N, old in configs:
        for g in roots:
            h = quotient(q, p, g, w)
            require(len(h) == w + 1 and h[-1][0] == N and h[-1][3] == 0 and h[-2][3] == old, "full weighted rank")
            rows.append([q, p, g, w, N, h[-1][1], old])
    print(json.dumps({"rank": rows, "mutations": nmut, "status": "verified"}, sort_keys=True))


if __name__ == "__main__":
    main()
