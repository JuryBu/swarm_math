"""Independent exact verifier for Chen-Tang 2612.39269v1 standard-connection mixed curvature."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def mixed(m, scale, beta, x, y, b):
    u = x + y
    n = u + b
    ric = ((m + 1 - scale) * u + 2 * m * scale * b) * n
    h = 2 * (x * x + y * y) - scale * (x - y) * (x - y) + scale * b * u
    return ric + beta * h


def cc(z):
    return (z[0], -z[1])


def cm(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def gp(*zs):
    t = (1, 0)
    for z in zs:
        t = cm(t, z)
    return t


def csum(xs):
    u, v = 0, 0
    for a, b in xs:
        u += a
        v += b
    return u, v


def dot(x, y):
    return csum(cm(a, cc(b)) for a, b in zip(x, y))


def sq(z):
    return z[0] * z[0] + z[1] * z[1]


def verify_core():
    for m in range(1, 6):
        for n in range(1, 7):
            vals = set()
            for x in range(n + 1):
                for y in range(n - x + 1):
                    b = n - x - y
                    ck(mixed(m, 1, m, x, y, b) == 2 * m * n * n, "Standard metric constancy")
                    vals.add(mixed(m, 2, m, x, y, b))
            ck(len(vals) > 1, "Metric rescaling counterexample")
    for a, b, c, d in itertools.product(range(-2, 3), repeat=4):
        defect = a * a + b * b + c * c + d * d + 2 * (a * c + b * d)
        ck((defect == 0) == (a == -c and b == -d), "Gram opposite-vector rigidity")
    lamb = [[(1, 2), (0, 1)], [(2, -1), (3, 2)]]
    iz = range(2)
    zs = [(0, 0), (1, 0), (0, -1), (1, 2)]
    tcnt = 0
    for h0, h1, v0, v1 in itertools.product(zs, repeat=4):
        h, v = (h0, h1), (v0, v1)
        a = [sq(z) for z in h]
        base = 3 * a[0] * a[0] + 5 * a[1] * a[1]
        horiz = csum(
            gp(dot(lamb[i], lamb[r]), h[r], cc(h[i]), h[i], cc(h[r]))
            for r, i in itertools.product(iz, repeat=2)
        )
        vert = csum(
            gp(cc(lamb[r][u]), lamb[r][w], h[r], cc(h[r]), v[u], cc(v[w]))
            for r, u, w in itertools.product(iz, repeat=3)
        )
        mixed_lam = [csum(cm((a[i], 0), lamb[i][u]) for i in iz) for u in iz]
        scalar = base - sum(sq(z) for z in mixed_lam) + sum(a[i] * sq(dot(v, lamb[i])) for i in iz)
        ck(horiz[1] == vert[1] == 0 and base - horiz[0] + vert[0] == scalar, "Chern contraction")
        tcnt += 1
    return tcnt


def mutations():
    return [
        ("m + 1 - scale", "m + 1 + scale"),
        ("2 * m * scale * b", "m * scale * b"),
        ("scale * (x - y) * (x - y)", "scale * (x + y) * (x - y)"),
        ("+ 2 * (a * c + b * d)", "- 2 * (a * c + b * d)"),
        ("gp(cc(lamb[r][u]), lamb[r][w]", "gp(lamb[r][u], cc(lamb[r][w])"),
        ("sum(a[i] * sq(dot(v, lamb[i]))", "sum(a[i] * sq(dot(v, lamb[1 - i]))"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    tcnt = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Chen-Tang Chern tensor checks:", tcnt, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
