"""Independent exact verifier for BGP 2609.36761v1 hypergraph abelian cover SNF and covolume."""
import itertools as it
import math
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


def determinant(mat):
    n = len(mat)
    m = [list(r) for r in mat]
    old, sign = 1, 1
    for b in range(n - 1):
        if not m[b][b]:
            q = next((i for i in range(b + 1, n) if m[i][b]), None)
            if q is None:
                return 0
            m[b], m[q] = m[q], m[b]
            sign = -sign
        piv = m[b][b]
        for i in range(b + 1, n):
            for j in range(b + 1, n):
                top = piv * m[i][j] - m[i][b] * m[b][j]
                m[i][j], rem = divmod(top, old)
                ck(rem == 0, "Bareiss exact division")
        old = piv
    return sign * m[-1][-1]


def verify_core():
    fano = [[int((i - j) % 7 in (0, 1, 3)) for j in range(7)] for i in range(7)]
    factors, prev = [], 1
    for k in range(1, 8):
        g = 0
        subs = list(it.combinations(range(7), k))
        for r in subs:
            for c in subs:
                g = math.gcd(g, determinant([[fano[i][j] for j in c] for i in r]))
        q, rem = divmod(g, prev)
        ck(rem == 0, "Determinantal divisors")
        factors.append(q)
        prev = g
    ck(factors == [1, 1, 1, 1, 2, 2, 6] and prev == 24, "Fano SNF")
    cols = [tuple(row[i] for row in fano) for i in range(7)]
    tested = 0
    for ix in it.combinations(range(7), 3):
        z = tuple(int(i in ix) for i in range(7))
        if z in cols:
            continue
        aug = cols + [z]
        signed = [pow(-1, i) * determinant(aug[:i] + aug[i + 1:]) for i in range(8)]
        common = math.gcd(*signed)
        ck(all(sum(signed[j] * aug[j][i] for j in range(8)) == 0 for i in range(7)), "Circuit nullspace")
        for i in range(8):
            base_mat = aug[:i] + aug[i + 1:]
            base = determinant(base_mat)
            ds = [determinant(base_mat[:j] + [aug[i]] + base_mat[j + 1:]) for j in range(7)]
            removable = bool(base) and all(v % base == 0 for v in ds)
            ck(removable == (abs(signed[i]) == common), "Target deletion criterion")
            tested += 1
    ck(tested == 224, "Deletion count")
    grams = 0
    for r in range(2, 6):
        for parts in it.product(range(1, 4), repeat=r):
            gram = [[parts[0] + int(i == j) * parts[i] for j in range(1, r)] for i in range(1, r)]
            cof = sum(math.prod(parts[:s] + parts[s + 1:]) for s in range(r))
            ck(determinant(gram) == cof, "Partite Gram covolume")
            grams += 1
    ck(grams == 360, "Gram tuple count")
    return factors, tested, grams


def mutations():
    return [
        ("abs(signed[i]) == common", "abs(signed[i]) == 1"),
        ("in (0, 1, 3)", "in (0, 1, 2)"),
        ("int(i == j) * parts[i]", "int(i == j) * parts[0]"),
        ("top = piv * m[i][j] -", "top = piv * m[i][j] +"),
        ("factors == [1, 1, 1, 1, 2, 2, 6]", "factors == [1, 1, 1, 1, 2, 2, 3]"),
        ("sign = -sign", "sign = sign"),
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
    factors, tested, grams = verify_core()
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
    print("BGP abelian cover Fano SNF:", factors, "deletions:", tested, "grams:", grams, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
