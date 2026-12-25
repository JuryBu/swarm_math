"""Independent exact verifier for Zhiyu Zhang 2612.25018v1 Q2 level-1 Gelfand converse (all primes)."""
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


def verify_core():
    for m in range(4, 50, 2):
        ck(8 * pow(m, 3) - 12 * m * m + 4 * m > 4 * pow(m, 3) + 4 * m * m, "Even m dihedral bound")
    for m in range(7, 51, 2):
        ck(8 * pow(m, 3) - 12 * m * m + 4 * m > 4 * pow(m, 3) + 12 * m * m, "Odd m dihedral bound")
    cases = [
        (11, 3, (1, 1, 4, 2), (0, 1, 9, 9), (0, 1, 1, 3)),
        (23, 4, (1, 1, 12, 15), (1, 4, 7, 1), (1, 15, 21, 3)),
        (59, 5, (1, 1, 14, 29), (0, 1, 1, 0), (1, 55, 32, 51)),
    ]
    cert = []
    for p, order, t, b, witness in cases:
        ident = (1, 0, 0, 1)
        s = (0, 1, p - 1, 0)
        a = (1, 1, 0, 1)

        def norm(u):
            z = pow(next(x for x in u if x % p), -1, p)
            return tuple(x * z % p for x in u)

        def mul(l, r):
            x0, x1, x2, x3 = l
            y0, y1, y2, y3 = r
            return norm((x0 * y0 + x1 * y2, x0 * y1 + x1 * y3, x2 * y0 + x3 * y2, x2 * y1 + x3 * y3))

        def inv(v):
            x0, x1, x2, x3 = v
            return norm((x3, -x1, -x2, x0))

        def power(v, n):
            r = ident
            for _ in range(n):
                r = mul(r, v)
            return r

        h = {ident}
        todo = [ident]
        while todo:
            x = todo.pop()
            for y in (s, t):
                z = mul(x, y)
                if z not in h:
                    h.add(z)
                    todo.append(z)
        ck(len(h) == p + 1, "Regular subgroup size")
        pts = {x * pow(z, -1, p) % p if z else p for x, _, z, _ in h}
        ck(len(pts) == p + 1, "Full P1 orbit")
        dc = {mul(mul(i, witness), j) for i, j in itertools.product(h, repeat=2)}
        left = {mul(mul(a, i), b) for i in h}
        right = {mul(mul(b, i), a) for i in h}
        ck(witness in left and not (dc & right), "Non-commuting double coset witness")
        candidates = set()
        for v in range(1, p):
            for d in range(p):
                if (1 + d) % p:
                    z = (d - (1 + d) * (1 + d)) * pow(v, -1, p) % p
                    candidates.add((1, v, z, d))
            candidates.add((0, 1, -v * v % p, v))
        good = {x for x in candidates if power(mul(s, x), order) == ident and power(mul(s, x), 2) != ident}
        cent = {norm((1, v, -e * v, e)) for v in range(p) for e in (-1, 1)} | {s, (0, 1, 1, 0)}
        ck(len(cent) == 2 * (p + 1), "Centralizer order")
        cover = {mul(mul(c, y), inv(c)) for c in cent for y in good & h}
        ck(good == cover and t in good, "Complete conjugacy coverage")
        cert.append((p, len(good), len(dc)))
    ck(cert == [(11, 24, 12), (23, 48, 288), (59, 240, 3600)], "Exact sporadic certificate")
    return cert


def mutations():
    return [
        ("(1, 15, 21, 3)", "(1, 16, 21, 3)"),
        ("(1, 55, 32, 51)", "(1, 54, 32, 51)"),
        ("for e in (-1, 1)", "for e in (1,)"),
        ("len(cent) == 2 * (p + 1)", "len(cent) == 2 * (p - 1)"),
        ("4 * pow(m, 3) + 12 * m * m", "8 * pow(m, 3) + 12 * m * m"),
        ("norm((x3, -x1, -x2, x0))", "norm((x3, x1, x2, x0))"),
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
    cert = verify_core()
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
    print("Zhiyu Zhang PGL2 all-primes sporadic cert:", cert, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
