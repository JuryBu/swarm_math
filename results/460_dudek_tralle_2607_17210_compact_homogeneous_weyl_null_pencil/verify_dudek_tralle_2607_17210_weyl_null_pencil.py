"""Exact local checks; the global two-plane obstruction is proved in the manuscript."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


class Rejected(Exception):
    pass


def check(flag, label):
    if not flag:
        raise Rejected(label)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(*vecs):
    return tuple(map(sum, zip(*vecs)))


def sc(c, x):
    return tuple(c * t for t in x)


def sub(x, y):
    return add(x, sc(-1, y))


def proj(x, v):
    return sub(x, sc(dot(x, v), v))


Z = (0, 0, 0)
B = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def mil(c):
    def br(x, y):
        return tuple(c[i] * (x[j] * y[k] - x[k] * y[j]) for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))
    return br


def hyp(x, y):
    return (0, y[0] * x[1] - x[0] * y[1], y[0] * x[2] - x[0] * y[2])


def metric(br):
    def lc(x, y):
        xy = br(x, y)
        return tuple(Q(1, 2) * (dot(xy, z) - dot(br(y, z), x) + dot(br(z, x), y)) for z in B)
    return lc


def weyl(lc, e):
    def d(x, y):
        return add(lc(x, y), sc(dot(e, y), x), sc(dot(e, x), y), sc(-dot(x, y), e))
    return d


def cur(d, br, x, y, z):
    return sub(sub(d(x, d(y, z)), d(y, d(x, z))), d(br(x, y), z))


def kform(lc, br, e, x, y):
    riem = dot(cur(lc, br, x, y, y), x)
    loss = dot(e, e) - dot(x, e) ** 2 - dot(y, e) ** 2
    div = dot(lc(x, e), x) + dot(lc(y, e), y)
    return riem - loss - div


def tables():
    c = (Q(1, 3), 2, Q(3, 2))
    e = (Q(-2, 5), Q(1, 7), 1)
    cnt = 0
    for br in (mil(c), hyp, mil(Z), mil((1, -1, 0)), mil((0, 0, 2))):
        lc = metric(br)
        d = weyl(lc, e)
        for x, y in itertools.permutations(B, 2):
            check(sub(d(x, y), d(y, x)) == br(x, y), "torsion")
            scalar = -dot(e, br(x, y))
            check(kform(lc, br, e, x, y) == dot(cur(d, br, x, y, y), x), "section")
            for z in B:
                check(dot(d(x, y), z) + dot(y, d(x, z)) == 2 * dot(e, x) * dot(y, z), "Lee")
                for w in B:
                    dual = dot(cur(d, br, x, y, z), w) + dot(cur(d, br, x, y, w), z)
                    check(dual == 2 * scalar * dot(z, w), "distance curvature")
            cnt += 1
    return cnt


def rotation(t, s):
    den = 1 + t * t + s * s
    return tuple(Q(k, den) for k in (2 * t, 2 * s, 1 - t * t - s * s))


def weighed(scales, v, a):
    check(dot(v, v) == 1, "unit")
    c = [scales[j] * scales[k] * Q(1, scales[i]) for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))]
    br = mil(c)
    lc = metric(br)
    accel = lc(v, v)
    e = add(accel, sc(a, v))
    check(sub(e, sc(dot(e, v), v)) == accel, "thermostat")
    check(dot(e, v) == a, "drift")
    d = weyl(lc, e)
    left, right = 0, 0
    for i, w in enumerate(B):
        b = sc(Q(1, scales[i]), w)
        x = proj(b, v)
        check(dot(x, v) == 0, "normal")
        l = dot(cur(d, br, x, v, v), x)
        dj = sub(d(v, b), br(v, b))
        xp = sub(proj(dj, v), sc(a, x))
        left += l
        right += dot(xp, xp)
    check(left == right and right >= 0, "trace squares")
    return right


def models():
    hyper = metric(hyp)
    for x, y in itertools.permutations(B, 2):
        check(dot(cur(hyper, hyp, x, y, y), x) == -1, "hyperbolic")
        val = kform(hyper, hyp, (0, Q(1, 4), 0), x, y)
        check(val <= Q(-1, 2), "nonclosed example")
    e = (0, Q(1, 4), 0)
    check(-dot(e, hyp(B[0], B[1])) == Q(1, 4), "nonclosed coefficient")
    flat = metric(mil(Z))
    check(kform(flat, mil(Z), B[2], B[0], B[1]) == -1, "torus negative")
    check(kform(flat, mil(Z), B[2], B[2], B[1]) == 0, "torus pencil")
    sol = mil((1, -1, 0))
    check(kform(metric(sol), sol, B[2], B[0], B[1]) == 0, "sol boundary")
    vals = []
    for s in ((1, 1, 1), (1, 2, 3), (4, 3, 2)):
        for t, u in ((0, 0), (1, 2), (2, -3), (-1, 4)):
            for a in (Q(-2, 3), 0, Q(5, 7)):
                vals.append(weighed(s, rotation(t, u), a))
    check(vals[0] == Q(1, 2), "round scale")
    return vals


def verify():
    n = tables()
    vals = models()
    return n, len(vals)


def styles(raw):
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "encoding")
    check(max(map(len, raw.splitlines())) <= 115 and not raw.startswith(b"#!"), "layout")
    nodes = tuple(ast.walk(ast.parse(raw)))
    check(not any(isinstance(n, (ast.Div, ast.Assert)) for n in nodes), "syntax")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in nodes), "float")


def mutations():
    # Mark fragments, not constants in a passive manifest. Every changed program must fail its own math checks.
    return (
        ("sum(a * b for a, b", "sum(a + b for a, b"),
        ("tuple(c * t for t", "tuple(c + t for t"),
        ("add(x, sc(-1, y))", "add(x, sc(1, y))"),
        ("sub(x, sc(dot(x, v), v))", "add(x, sc(dot(x, v), v))"),
        ("x[j] * y[k] - x[k] * y[j]", "x[j] * y[k] + x[k] * y[j]"),
        ("y[0] * x[1] - x[0] * y[1]", "y[0] * x[1] + x[0] * y[1]"),
        ("y[0] * x[2] - x[0] * y[2]", "x[0] * y[2] - y[0] * x[2]"),
        ("Q(1, 2) * (dot(xy", "Q(1, 3) * (dot(xy"),
        ("- dot(br(y, z), x)", "+ dot(br(y, z), x)"),
        ("+ dot(br(z, x), y)", "- dot(br(z, x), y)"),
        ("sc(dot(e, y), x)", "sc(-dot(e, y), x)"),
        ("sc(dot(e, x), y)", "sc(-dot(e, x), y)"),
        ("sc(-dot(x, y), e)", "sc(dot(x, y), e)"),
        ("sub(d(x, d(y, z)), d(y, d(x, z)))", "add(d(x, d(y, z)), d(y, d(x, z)))"),
        ("d(br(x, y), z))", "d(br(y, x), z))"),
        ("dot(x, e) ** 2 - dot(y, e)", "dot(x, e) ** 2 + dot(y, e)"),
        ("lc(x, e), x) + dot(lc(y", "lc(x, e), x) - dot(lc(y"),
        ("riem - loss - div", "riem + loss - div"),
        ("riem - loss - div", "riem - loss + div"),
        ("scalar = -dot(e, br", "scalar = dot(e, br"),
        ("2 * scalar * dot(z, w)", "scalar * dot(z, w)"),
        ("1 + t * t + s * s", "2 + t * t + s * s"),
        ("2 * t, 2 * s, 1 - t", "2 * t, 3 * s, 1 - t"),
        ("e = add(accel, sc(a, v))", "e = sub(accel, sc(a, v))"),
        ("b = sc(Q(1, scales[i]), w)", "b = sc(scales[i], w)"),
        ("dj = sub(d(v, b), br(v, b))", "dj = add(d(v, b), br(v, b))"),
        ("xp = sub(proj(dj, v), sc(a, x))", "xp = add(proj(dj, v), sc(a, x))"),
        ("left += l", "left -= l"),
        ("right += dot(xp, xp)", "right += dot(x, x)"),
        ("dot(cur(d, br, x, v, v), x)", "dot(cur(d, br, v, x, v), x)"),
    )


def physical():
    raw = pathlib.Path(__file__).read_bytes()
    styles(raw)
    code, tail = raw.decode("ascii").split("def mutations():", 1)
    count = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i, (source, wrong) in enumerate(mutations()):
            check(code.count(source) == 1, "anchor " + str(i))
            body = code.replace(source, wrong) + "def mutations():" + tail
            target = pathlib.Path(tmp, "mutant_" + str(i) + ".py")
            target.write_bytes(body.encode("ascii"))
            opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            res = subprocess.run([sys.executable] + opts + [str(target), "--core"], capture_output=True)
            refused = (res.returncode == 23 and res.stdout.startswith(b"REJECT ")
                       and res.stdout.count(b"\n") == 1 and not res.stderr)
            check(refused, "mutant " + str(i))
            count += 1
    return count


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    try:
        n, m = verify()
        if sys.argv[1:] == ["--core"]:
            print("CORE", n, m)
        else:
            check(not sys.argv[1:], "arguments")
            print("PASS ordered-planes", n, "compact-traces", m, "physical-refusals", physical())
    except Rejected as err:
        print("REJECT", str(err))
        return 23
    return 0


if __name__ == "__main__":
    sys.exit(main())
