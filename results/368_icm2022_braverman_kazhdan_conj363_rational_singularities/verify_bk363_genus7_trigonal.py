"""Finite exact certificates for the genus-seven trigonal Petri calculations. Python >= 3.9."""

import ast
import hashlib
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, label):
    if not ok:
        raise ValueError("CERTIFICATE: " + label)


def add(a, b):
    out = dict(a)
    for k, x in b.items():
        out[k] = out.get(k, 0) + x
    return {k: v for k, v in out.items() if v}


def mul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            k = "".join(sorted(i + j))
            out[k] = out.get(k, 0) + x * y
    return {k: v for k, v in out.items() if v}


def neg(a):
    return {k: -v for k, v in a.items()}


def minus(a, b):
    return add(a, neg(b))


def mono(s, n=1):
    return {"".join(sorted(s)): n} if n else {}


def ext(a, b):
    return [minus(mul(a[i], b[j]), mul(a[j], b[i])) for i, j in itertools.combinations(range(len(a)), 2)]


one = mono("")
zero = {}


def scroll(e):
    twice_b = 9 + 3 * e
    if twice_b % 2:
        return None
    b = twice_b // 2
    hit = b - 3 * e
    if hit < 0:
        return None
    return b, hit, (b - 2 * e, b - e)


def windows(d):
    upper_h = 1 + int(d >= 3) + int(d == 6)
    upper_k = int(d >= 1) + int(d >= 4)
    return itertools.product(range(1, upper_h + 1), range(upper_k + 1))


def numbers(d, h, k):
    n = 7 - d + k
    m = 6 - d + h
    return n, m


def petri_image(n, kernel):
    return 2 * n - kernel


def bound(d, n, k, b):
    fixed = n - k
    return fixed, fixed - b


def geometry():
    # CS >= 0 gives 3e <= 9, so the finite range includes every possibility and excluded neighbors.
    geo = {e: scroll(e) for e in range(11) if scroll(e) is not None}
    ck(geo == {1: (6, 3, (4, 5)), 3: (9, 0, (3, 6))}, "scroll")
    for b, hit, (i, j) in geo.values():
        heights = [max(t + 1, 0) + max(t - i + 1, 0) + max(t - j + 1, 0) for t in range(5)]
        ck(heights[:3] == [1, 2, 3], "trigonal powers")
        ck(heights[3:] == ([4, 6] if hit else [5, 7]), "trace splitting")
    hs = ["1", "1", "1", "12", "12", "12", "123"]
    ks = ["0", "01", "01", "01", "012", "012", "012"]
    labels = []
    for d in range(7):
        seen = sorted(windows(d))
        reference = [(int(h), int(k)) for h in hs[d] for k in ks[d]]
        ck(seen == reference, "window")
        for h, k in seen:
            n, m = numbers(d, h, k)
            ck(n - k == 13 - d + 1 - 7 and h - m == d + 1 - 7, "RR")
            if k == 1:
                ck(h + n - 1 > m, "moving one-row surplus")
            for b in range(7 - d):
                fixed, moving = bound(d, n, k, b)
                ck((fixed, moving) == (7 - d, 7 - d - b), "discrepancy")
                ck(moving >= 1 and b + d <= 6, "center margin")
            labels.append("%d:%d:%d:%d:%d" % (d, h, k, n, m))
    ck(petri_image(5, 3) == 7 and petri_image(4, 2) == 6, "short pencils")
    ck([petri_image(3, t) for t in range(3)] == [6, 5, 4], "terminal pencil images")
    return labels


def collision(i, j, endpoint):
    codim = i + j - 1 + endpoint
    cross = i * j + i * endpoint
    ram = i * (i - 1) // 2 + j * (j - 1) // 2
    return codim - cross + ram


def cluster_test():
    count = 0
    for i, j, endpoint in itertools.product(range(3), range(3), range(2)):
        if i + j + endpoint < 2:
            continue
        val = collision(i, j, endpoint)
        diff = i - j
        oracle = diff * (diff - 1) if endpoint else diff * diff + i + j - 2
        ck(2 * val == oracle and val >= 0, "cluster formula")
        count += 1
    ck(collision(2, 2, 1) == 0 and collision(2, 1, 1) == 0, "endpoint equality")
    ck([2 - j for j in (1, 2)] == [1, 0], "coefficient vertex boundary")
    return count


def norm_mod(s, t, coefficients):
    # w*w = s*w+t; (a+b*w) is the remainder of the whole moving form.
    a, b = 0, 0
    for v in reversed(coefficients):
        a, b = v + b * t, a + b * s
    return a * (a + b * s) - t * b * b


def ev(q, w):
    out = 0
    for v in reversed(q):
        out = out * w + v
    return out


def resultant_test():
    tests = 0
    for x, y, r in itertools.product(range(-2, 3), repeat=3):
        for p in itertools.product(range(-1, 2), repeat=3):
            for j in (1, 2):
                q = list(p[:j + 1])
                for end in (False, True):
                    coeff = [0] * (len(q) + 1) if end else q[:]
                    if end:
                        for h, v in enumerate(q):
                            coeff[h] -= r * v
                            coeff[h + 1] += v
                    expect = ev(q, x) * ev(q, y)
                    if end:
                        expect *= (x - r) * (y - r)
                    ck(norm_mod(x + y, -x * y, coeff) == expect, "homogeneous norm")
                    tests += 1
    return tests


def active_norm():
    # Symbolic branch w*w=Delta, Delta=z or z*z, testing both moving discriminant orders.
    for delta in [mono("z"), mono("zz")]:
        a, b = mono("a"), mono("b")
        lvec = [a, b]
        rvec = [mul(b, delta), a]
        ref = minus(mono("aa"), mul(delta, mono("bb")))
        ck(ext(lvec, rvec) == [ref], "double-root norm")


def chinese():
    # Third-block unit lambda is retained symbolically as t, not put equal to the repeated root.
    a, b, c, z, t = map(mono, "abczt")
    col1 = [a, b, mul(z, c)]
    col2 = [zero, a, mul(t, mul(z, c))]
    minors = ext(col1, col2)
    ck(minors == [mono("aa"), mono("aczt"), minus(mono("bczt"), mono("acz"))], "CRT minors")
    ck(add(minors[2], mono("acz")) == mono("bczt"), "simple endpoint factor")
    return minors


def plane():
    x, y, z = map(mono, "xyz")
    w = mul(z, y)
    # Binary multiplication by x+zy*w0, in a frame in which the two linear forms are 1,w0.
    col1 = [x, w, zero]
    col2 = [zero, x, w]
    ck(ext(col1, col2) == [mono("xx"), mono("xyz"), mono("yyzz")], "moving-rank-one wedge")
    # Frozen matrix for e=1, s=a*l, l has affine root zero. R=u+v*w0, P(0)=p.
    r, v, p = map(mono, "uvp")
    col1 = [p, r, v, zero]
    col2 = [zero, zero, r, v]
    vals = ext(col1, col2)
    ck(vals == [zero, mono("pu"), mono("pv"), mono("uu"), mono("uv"), mono("vv")], "plane frozen")
    # Divided wedge for the rank-zero R(Q) branch and generated-pencil moving basis.
    k, g, t = map(mono, "kgt")
    first = [zero, mul(t, p), mul(t, k), mul(t, g)]
    second = [p, zero, zero, zero]
    ck(ext(first, second)[:3] == [mono("ppt", -1), mono("kpt", -1), mono("gpt", -1)], "plane factor")
    return vals


def full_plane():
    u, a, b, c, t = map(mono, "uabct")
    first = [u, a, b, zero]
    second = [mul(t, u), neg(mul(c, u)), a, b]
    oracle = [neg(add(mono("cuu"), mono("atu"))), minus(mono("au"), mono("btu")), mono("bu")]
    oracle += [add(mono("aa"), mono("bcu")), mono("ab"), mono("bb")]
    ck(ext(first, second) == oracle, "full moving six minors")
    # Remainder frame of (a*P+v*R)*w**i mod (a*(w-t)+c*v)*V2; all numbers exact.
    for r0, r1, p0, p1, p2, t, c in itertools.product((-1, 0, 1), repeat=7):
        value = p0 + p1 * t + p2 * t * t
        a0 = r0 - c * (p1 + p2 * t)
        b0 = r1 - c * p2
        for shift, vec in enumerate(((value, a0, b0, 0), (t * value, -c * value, a0, b0))):
            f = [0] * shift + [p0, p1, p2]
            g = [0] * shift + [r0, r1]
            for w0 in (-2, 2):
                restored = c * (ev(f, w0) - vec[0])
                correction = (w0 - t) * (ev(g, w0) - ev(vec[1:], w0))
                ck(restored == correction, "scroll division identity")


def fixed_system():
    # A full 2-dim pencil of quadrics even with a common linear factor.
    a, b, c = map(mono, "abc")
    cols = ([a, zero, zero], [zero, b, c])
    minors = ext(*cols)
    ck(minors == [mono("ab"), mono("ac"), {}], "common linear factor")
    # A single nonzero square is not a reduced certificate.
    ck(ext([a, zero], [b, a]) == [mono("aa")], "frozen square negative control")


def style(source):
    ck(source.isascii() and b"\r" not in source and source.endswith(b"\n"), "source encoding")
    ck(not source.startswith(b"#!") and max(map(len, source.splitlines())) <= 115, "source width")
    tree = ast.parse(source)
    ck(not any(isinstance(v, (ast.Div, ast.Assert)) for v in ast.walk(tree)), "source AST")
    ck(not any(isinstance(v, ast.Constant) and isinstance(v.value, float) for v in ast.walk(tree)), "float")


# MUTATION SPECIFICATIONS
MUTATIONS = [
    ("9 + 3 * e", "8 + 3 * e"),
    ("twice_b % 2", "twice_b % 3"),
    ("b - 3 * e", "b - 2 * e"),
    ("if hit < 0:", "if hit <= 0:"),
    ("b - 2 * e, b - e", "b - e, b - 2 * e"),
    ("int(d >= 3)", "int(d >= 4)"),
    ("int(d == 6)", "int(d == 5)"),
    ("int(d >= 1)", "int(d >= 2)"),
    ("int(d >= 4)", "int(d >= 5)"),
    ("7 - d + k", "6 - d + k"),
    ("6 - d + h", "7 - d + h"),
    ("2 * n - kernel", "2 * n + kernel"),
    ("fixed = n - k", "fixed = n + k"),
    ("return fixed, fixed - b", "return fixed, fixed + b"),
    ("i + j - 1 + endpoint", "i + j - 1"),
    ("i * j + i * endpoint", "i * j + j * endpoint"),
    ("i * (i - 1) // 2", "i * (i + 1) // 2"),
    ("j * (j - 1) // 2", "j * (j + 1) // 2"),
    ("v + b * t, a + b * s", "v - b * t, a + b * s"),
    ("a * (a + b * s) - t * b * b", "a * (a + b * s) + t * b * b"),
    ("coeff[h] -= r * v", "coeff[h] += r * v"),
    ("coeff[h + 1] += v", "coeff[h + 1] -= v"),
    ("rvec = [mul(b, delta), a]", "rvec = [b, a]"),
    ("col1 = [a, b, mul(z, c)]", "col1 = [a, b, c]"),
    ("col2 = [zero, a, mul(t, mul(z, c))]", "col2 = [zero, a, mul(z, c)]"),
    ("w = mul(z, y)", "w = y"),
    ("col2 = [zero, x, w]", "col2 = [zero, w, x]"),
    ("col1 = [p, r, v, zero]", "col1 = [zero, r, v, zero]"),
    ("first = [zero, mul(t, p), mul(t, k), mul(t, g)]", "first = [zero, p, k, g]"),
    ("cols = ([a, zero, zero], [zero, b, c])", "cols = ([a, zero, zero], [zero, b, b])"),
    ("r0 - c * (p1 + p2 * t)", "r0 - c * (p1 - p2 * t)"),
    ("r1 - c * p2", "r1 + c * p2"),
    ("-c * value, a0, b0", "c * value, a0, b0"),
    ("neg(mul(c, u)), a, b", "mul(c, u), a, b"),
    ("mul(a[j], b[i])", "mul(a[i], b[j])"),
]


def run_mutants(source):
    body, tail = source.decode("ascii").split("# MUTATION SPECIFICATIONS\n", 1)
    modes = [[], ["-O"]]
    with tempfile.TemporaryDirectory() as folder:
        for index, (target, replacement) in enumerate(MUTATIONS):
            ck(body.count(target) == 1 and target != replacement, "physical target " + str(index))
            path = Path(folder, "case_%02d.py" % index)
            data = (body.replace(target, replacement) + "# MUTATION SPECIFICATIONS\n" + tail).encode("ascii")
            path.write_bytes(data)
            ck(path.read_bytes() == data and data != source, "physical reread")
            for flags in modes:
                cmd = [sys.executable, "-B", "-S"] + flags + [os.fspath(path), "--child"]
                r = subprocess.run(cmd, capture_output=True, check=False)
                ck(r.returncode == 3 and b"CERTIFICATE:" in r.stderr, "survivor " + str(index))
                ck(b"source width" not in r.stderr and b"source AST" not in r.stderr, "spurious style kill")
    print("physical variants: %d; semantic kills in both modes: %d" % (len(MUTATIONS), len(MUTATIONS)))


def main():
    args = sys.argv[1:]
    ck(args in ([], ["--mutate"], ["--child"]), "usage")
    source = Path(__file__).read_bytes()
    style(source)
    labels = geometry()
    ncl = cluster_test()
    nres = resultant_test()
    active_norm()
    chinese()
    plane()
    full_plane()
    fixed_system()
    print("scrolls: (1,3),(3,0); windows: %d; sha256: %s" % (
        len(labels), hashlib.sha256(";".join(labels).encode("ascii")).hexdigest()))
    print("collision flats: %d; binary norm checks: %d; symbolic minors: PASS" % (ncl, nres))
    if args == ["--mutate"]:
        run_mutants(source)


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        sys.exit(3)
