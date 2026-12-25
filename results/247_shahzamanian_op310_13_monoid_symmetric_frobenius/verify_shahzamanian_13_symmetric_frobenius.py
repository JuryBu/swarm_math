"""Independent exact verifier for Shahzamanian 2612.27017v1 OP 3.10 13-element symmetric Frobenius monoid."""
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


def divi(n, d):
    q, r = divmod(n, d)
    ck(r == 0, "Exact Bareiss division")
    return q


def det_bareiss(mat):
    a = [list(row) for row in mat]
    prev = sign = 1
    for k in range(len(a) - 1):
        j = next((j for j in range(k, len(a)) if a[j][k]), None)
        if j is None:
            return 0
        if j != k:
            a[k], a[j] = a[j], a[k]
            sign = -sign
        v = a[k][k]
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j] = divi(v * a[i][j] - a[i][k] * a[k][j], prev)
        prev = v
    return sign * a[-1][-1]


def verify_core():
    names = "1gaAxysecdfbz"
    prod = {}
    for a in names:
        prod["1" + a] = prod[a + "1"] = a
    prod["gg"] = "1"
    for a in "bsef":
        prod["g" + a] = prod[a + "g"] = a
    pairs = (
        ("a", "a", "A"), ("A", "A", "a"), ("x", "y", "x"),
        ("y", "x", "y"), ("c", "d", "d"), ("d", "c", "c"),
    )
    for a, l, r in pairs:
        prod["g" + a], prod[a + "g"] = l, r
    rules = "ax:b Ay:b xa:c ya:d xA:d yA:c as:e As:e sx:f sy:f af:b Af:b xe:b ye:b"
    rules += " sc:b sd:b cs:b ds:b ex:b ey:b fa:b fA:b"
    for term in rules.split():
        key, v = term.split(":")
        prod[key] = v

    def m(x, y):
        return prod.get(x + y, "z")

    ck(len(set(names)) == 13, "13 distinct elements")
    ck(all(m(m(i, j), k) == m(i, m(j, k)) for i, j, k in itertools.product(names, repeat=3)), "Associativity 2197")
    ck({x for x in names if m(x, x) == x} == set("z1"), "Only idempotents 1, z")
    t = set(names) - set("1g")
    h = t
    for want in ("zbcdef", "zb", "z"):
        h = {m(i, j) for i in h for j in t}
        ck(h == set(want), "Nilpotent radical powers")
    fix = {i for i in names if m("g", i) == i}
    ck(fix == set("zbsefaA") and m("x", "a") not in fix, "I_chi is not a left ideal")
    co = {"b": 1, "c": 1, "d": -1}
    gram = [[co.get(m(i, j), 0) for j in names[:-1]] for i in names[:-1]]
    d_asym = det_bareiss(gram)
    ck(d_asym == 128, "Asymmetric Frobenius det=128")
    co["d"] = 0
    sym = [[co.get(m(i, j), 0) for j in names[:-1]] for i in names[:-1]]
    d_sym = det_bareiss(sym)
    ck(sym == list(map(list, zip(*sym))) and d_sym == 16, "Symmetric Frobenius det=16")
    return 2197, d_asym, d_sym


def mutations():
    return [
        ("Ay:b xa:c", "Ay:z xa:c"),
        ("sc:b sd:b", "sc:b sd:z"),
        ('"d": -1', '"d": 0'),
        ('co["d"] = 0', 'co["d"] = -1'),
        ('("a", "a", "A")', '("a", "A", "A")'),
        ("v * a[i][j] - a[i][k] * a[k][j]", "v * a[i][j] + a[i][k] * a[k][j]"),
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
    res = verify_core()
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
    print("Shahzamanian 13-monoid triples_asym_sym:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
