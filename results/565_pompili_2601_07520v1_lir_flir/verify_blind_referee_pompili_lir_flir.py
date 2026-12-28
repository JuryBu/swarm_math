"""Independent sparse Laurent arithmetic and physical mutation tests; Python 3.9 stdlib."""
import hashlib
import math
import os
import subprocess
import sys
import tempfile


class Mismatch(Exception):
    pass


def need(condition, label):
    if not condition:
        raise Mismatch(label)


O = (0, 0, 0)
ONE = {O: 1}


def put(d, z, val, p):
    val = d.get(z, 0) + val  #@acc
    if p:
        val = val % p  #@mod
    if val:
        d[z] = val
    else:
        d.pop(z, None)


def term(z, val, p):
    out = {}
    put(out, z, val, p)
    return out


def add(f, g, p):
    out = dict(f)
    for z, val in g.items():
        put(out, z, val, p)
    return out


def shift(f, delta, s, p):
    out = {}
    for (h, a, b), n in f.items():
        z = (h + delta[0], a + delta[1], b + delta[2])  #@shift
        put(out, z, n * s, p)  #@scale
    return out


def mul(f, g, p):
    out = {}
    for z, val in g.items():
        out = add(out, shift(f, z, val, p), p)  #@prod
    return out


def power(f, n, p):
    out = ONE
    for _ in range(n):
        out = mul(out, f, p)  #@power
    return out


def uv(i):
    u = (i * i, -2 * i, 1)  #@u
    v = (i * (i - 1), 1 - 2 * i, 1)  #@v
    return u, v


def chart(z, j):
    h, a, b = z
    coeff = h + j * a + j * j * b  #@coeff
    left = (1 - 2 * j) * b - a  #@left
    right = a + 2 * j * b  #@right
    return (coeff, left, right)


def ambient(z, j):
    h, a, b = z
    u, v = uv(j)
    return tuple(h * t + a * q + b * r for t, q, r in zip((1, 0, 0), u, v))  #@inverse


def subst(f, j, p, forward=True):
    out = {}
    for z, n in f.items():
        key = chart(z, j) if forward else ambient(z, j)  #@subst
        put(out, key, n, p)
    return out


def integral(f):
    return all(h >= 0 for h, _, _ in f)  #@regular


def residue(f, p):
    need(integral(f), "residue of nonregular element")
    return {z: n for z, n in f.items() if z[0] == 0 and n % p} if p else {
        z: n for z, n in f.items() if z[0] == 0
    }


def reduce_coeff(f, p):
    out = {}
    for z, n in f.items():
        put(out, z, n, p)  #@red
    return out


def certificate(a, b, p):
    # ((1+t)-t)^(a+b-1), sorted by multiples of t^a and (1+t)^b.
    t = {(1, 0, 0): 1}
    s = add(ONE, t, p)  #@base
    if a == 0:
        return ONE, {}
    if b == 0:
        return {}, ONE
    n = a + b - 1
    l, r = {}, {}
    for k in range(n + 1):
        sign = (-1) ** k  #@sign
        coef = sign * math.comb(n, k)  #@binom
        if k >= a:
            exp = k - a  #@lt
            m = n - k  #@ls
            l = add(l, shift(power(s, m, p), (exp, 0, 0), coef, p), p)
        else:
            exp = k  #@rt
            m = n - k - b  #@rs
            r = add(r, shift(power(s, m, p), (exp, 0, 0), coef, p), p)
    return l, r


def eliminate(f, g, ta, sb, l, r, p):
    if mul(f, sb, p) != mul(g, ta, p):  #@cross
        return None
    return add(mul(l, f, p), mul(r, g, p), p)  #@clear


def checks():
    t = {(1, 0, 0): 1}
    f = {(2, -1, 3): 4, (0, 2, -2): -3, (1, 0, 0): 1}
    g = {(1, 2, 0): 5, (0, -1, 1): 2}
    for p in (0, 2, 3, 5, 7):
        ff, gg = reduce_coeff(f, p), reduce_coeff(g, p)
        ref = {}
        for z, nz in f.items():
            for w, nw in g.items():
                q = tuple(z[i] + w[i] for i in range(3))
                ref[q] = ref.get(q, 0) + nz * nw
        def canonical(d):
            ns = [(k, n % p if p else n) for k, n in d.items()]
            return {k: n for k, n in ns if n}
        need(ff == canonical(f) and gg == canonical(g), "coefficient quotient")
        need(mul(ff, gg, p) == canonical(ref), "mixed convolution")
        need(add(ff, ff, p) == canonical({k: 2 * n for k, n in f.items()}), "sum")
        need(power(add(ONE, t, p), 2, p) == canonical({O: 1, (1, 0, 0): 2, (2, 0, 0): 1}), "square")
        need(residue(ff, p) == canonical({(0, 2, -2): -3}), "evaluation")
        need(residue(mul(ff, gg, p), p) == mul(residue(ff, p), residue(gg, p), p), "quotient hom")
        if p:
            null = shift(ff, (1, 0, 0), 1, p)
            need(not residue(null, p), "kernel contains t")
            need(not reduce_coeff({z: p * n for z, n in f.items()}, p), "kernel contains p")
            v = {(0, -3, 4): 1, (0, 2, 7): 1}
            w = {(0, 5, -1): 1, (0, 3, 0): 1}
            need(bool(residue(mul(v, w, p), p)), "nonzero quotient product")
        s = add(t, ONE, p)
        for a in range(7):
            for b in range(7):
                aa, bb = power(t, a, p), power(s, b, p)
                l, r = certificate(a, b, p)
                need(integral(l) and integral(r), "Bezout over polynomial base")
                need(add(mul(l, aa, p), mul(r, bb, p), p) == ONE, "Bezout syzygy")
                numer = mul(ff, aa, p)
                denom = mul(ff, bb, p)
                need(eliminate(numer, denom, aa, bb, l, r, p) == ff, "elimination")
                need(eliminate(add(numer, ONE, p), denom, aa, bb, l, r, p) is None, "unequal fractions")
        for j in range(13):
            mixed = subst(ff, j, p)
            refmix = {}
            for z, n in f.items():
                h, a, b = z
                k = (h + j * (a + j * b), b - a - 2 * j * b, a + 2 * j * b)
                refmix[k] = n
            need(mixed == canonical(refmix) and subst(mixed, j, p, False) == ff, "Laurent substitution")
            need(subst(mul(ff, gg, p), j, p) == mul(mixed, subst(gg, j, p), p), "map preserves products")
        if p:
            # Specialize the coefficient variable t to the integer p^2. Modulo p,
            # this must give exactly the same special fiber as t=0 in F_p[t].
            for i in range(10):
                for j in range(10):
                    for item in uv(i):
                        m = chart(item, j)
                        h, a, b = m
                        need(h >= 0, "vertical specialization")
                        concrete = {(0, a, b): pow(p * p, h)}
                        need(reduce_coeff(concrete, p) == residue({m: 1}, p), "integer prime over p^2")
        for j in range(33):
            u, v = uv(j)
            need(chart((0, 1, 0), j) == (j, -1, 1), "x in charts")
            need(chart((0, 0, 1), j) == (j * j, 1 - 2 * j, 2 * j), "y in charts")
            product_inverse = tuple(-a - b for a, b in zip(u, v))
            for w, z in ((u, v), (v, u)):
                need(tuple(a + b for a, b in zip(w, product_inverse)) == tuple(-b for b in z),
                     "recover chart inverse by product localization")
        for i in range(33):
            u, v = uv(i)
            for j in range(33):
                delta = j - i
                su, sv = subst(term(u, 1, p), j, p), subst(term(v, 1, p), j, p)
                eu = (delta ** 2, 1 - 2 * delta, 2 * delta)
                ev = (delta * (delta + 1), -2 * delta, 1 + 2 * delta)
                need(su == {eu: 1} and sv == {ev: 1}, "mutual transition")
                need(integral(su) and integral(sv), "atlas")
                need(integral(shift(su, (-1, 0, 0), 1, p)) == (i != j), "irredundancy")
                need((not residue(su, p)) == (i != j) and not residue(t, p), "prime separation")
                need((not residue(sv, p)) == (delta not in (-1, 0)), "secant boundary")
    count = 0
    for j in range(18):
        for h in range(-2, 3):
            for a in range(-7, 8):
                for b in range(-5, 6):
                    z = (h, a, b)
                    need(ambient(chart(z, j), j) == z and chart(ambient(z, j), j) == z, "round trip")
                    count += 1
    return count


# Tag, old expression, new expression. Each replacement in the executable line is physical.
SPECS = (
    ("acc", "+ val", "- val"),
    ("mod", "val % p", "val % (p + 1)"),
    ("shift", "h + delta[0]", "h - delta[0]"),
    ("shift", "a + delta[1]", "a - delta[1]"),
    ("shift", "b + delta[2]", "b - delta[2]"),
    ("scale", "n * s", "n + s"),
    ("prod", "shift(f, z", "shift(f, O"),
    ("power", "mul(out, f", "mul(f, f"),
    ("u", "i * i", "i * (i + 1)"),
    ("u", "-2 * i", "-i"),
    ("u", "i, 1)", "i, 2)"),
    ("v", "i - 1", "i + 1"),
    ("v", "1 - 2", "1 + 2"),
    ("v", "i, 1)", "i, 0)"),
    ("coeff", "h + j", "h - j"),
    ("coeff", "j * j * b", "j * b"),
    ("left", "1 - 2", "1 + 2"),
    ("left", "b - a", "b + a"),
    ("right", "a + 2", "a - 2"),
    ("right", "j * b", "j * a"),
    ("inverse", "a * q", "a * r"),
    ("inverse", "b * r", "b * q"),
    ("subst", "if forward", "if not forward"),
    ("regular", ">= 0", "> 0"),
    ("red", "z, n, p", "z, n + 1, p"),
    ("base", "add(ONE, t", "add(t, t"),
    ("sign", "(-1) ** k", "1"),
    ("binom", "comb(n, k)", "comb(n + 1, k)"),
    ("lt", "k - a", "k + a"),
    ("ls", "n - k", "n"),
    ("rt", "= k", "= 0"),
    ("rs", "n - k - b", "n - k"),
    ("cross", "f, sb", "f, ta"),
    ("clear", "mul(l, f", "mul(l, g"),
)


def physical():
    with open(__file__, "rb") as inp:
        original = inp.read()
    lines = original.decode("ascii").splitlines(keepends=True)
    records = set()
    with tempfile.TemporaryDirectory() as temp:
        dest = os.path.join(temp, "trial.py")
        for tag, old, new in SPECS:
            indices = [i for i, line in enumerate(lines) if line.rstrip().endswith("  #@" + tag)]
            need(len(indices) == 1, "mutation site " + tag)
            i = indices[0]
            need(lines[i].count(old) == 1, "mutation match " + tag)
            changed = list(lines)
            changed[i] = changed[i].replace(old, new)
            data = "".join(changed).encode("ascii")
            digest = hashlib.sha256(data).digest()
            need(data != original and digest not in records, "duplicate mutant")
            records.add(digest)
            with open(dest, "wb") as out:
                out.write(data)
            for opts in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opts + [dest, "--check"]
                run = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=40)
                ok = run.returncode == 9 and run.stdout.startswith(b"MISMATCH: ") and not run.stderr
                need(ok, "survivor or invalid kill: " + tag + ":" + old + "->" + new)
    return len(records)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    need(args in ([], ["--check"], ["--mutate"]), "arguments")
    n = checks()
    print("OK rings=Z,F2,F3,F5,F7 atlas_pairs=5445 round_trips=%d bezout_pairs=245" % n)
    if args != ["--check"]:
        m = physical()
        print("OK distinct_physical_mutants=%d child_refusals=%d modes=normal,optimized" % (m, 2 * m))


if __name__ == "__main__":
    try:
        main()
    except Mismatch as err:
        print("MISMATCH: " + str(err))
        sys.exit(9)
