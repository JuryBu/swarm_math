import ast
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path


class Reject(Exception):
    pass


def eq(a, b, tag):
    if a != b:
        raise Reject(tag)


def canon(seq):
    ids = {}
    return tuple(ids.setdefault(x, len(ids)) for x in seq)


def meet(a, b):
    return canon(zip(a, b))  # m15


def join(a, b):
    c = list(range(len(a)))
    for i in range(len(c)):
        for j in range(i):
            if a[i] == a[j] or b[i] == b[j]:  # m16
                u, v = c[i], c[j]
                c = [v if x == u else x for x in c]
    return canon(c)


def closure(gens):
    pool = set(gens)
    while True:
        more = set()
        for a, b in itertools.combinations(pool, 2):
            more.add(join(a, b))  # m17
            more.add(meet(a, b))  # m18
        if more <= pool:
            return pool
        pool |= more


def witness(blow, r):
    alpha = [0, 0, 2, 3]
    beta = [0, 1, 0, 1]  # m19
    delta = [0, 1, 2, 2]  # m20
    q = [0, 1, 2, 3] + ([0] if blow else [])

    def lift(row):
        return canon(row[x] for x in q)

    a, b, d = (lift(z) for z in (alpha, beta, delta))
    mu = canon(q)
    eq(meet(a, b), mu, "base")
    eq(meet(a, d), mu, "base")
    eq(len(closure([a, b, d])), 6, "base")
    dom = [x for x in itertools.product(range(len(q)), repeat=r) if len({a[i] for i in x}) == 1]  # m21
    rows = [canon(tuple(rel[i] for i in x) for x in dom) for rel in (b, d)]
    full = join(*rows)
    base = [len({mu[i] for i in x}) == 1 for x in dom]  # m22
    eq(base[dom.index((0,) * r)], True, "diagonal")
    eq(base[dom.index((0,) + (1,) * (r - 1))], False, "diagonal")
    kernel = canon(x[0] for x in dom)
    eq(all(base[i] == base[j] for i in range(len(dom)) for j in range(i) if full[i] == full[j]), True, "saturate")
    eq(meet(kernel, full) != kernel, True, "strict")
    pieces = [canon(tuple(b[i] for j, i in enumerate(x) if j != skip) for x in dom) for skip in range(r)]  # m23
    eq(pieces[0][dom.index((0,) * r)], pieces[0][dom.index((1,) + (0,) * (r - 1))], "hole")
    rel = pieces[0]
    for p in pieces[1:]:
        rel = join(rel, p)
    eq(meet(rel, kernel), kernel, "partial")
    if not blow and r == 2:
        eq(len(dom), 6, "domain")
        gens = [canon(x[j] for x in dom) for j in range(r)]
        gens += [canon(row[x[j]] for x in dom) for row in (a, b, d) for j in range(r)]
        eq(len(closure(gens)), 15, "closure")


def run():
    for blow in (False, True):
        for r in (2, 3):
            witness(blow, r)


MUT = [
    ("15", "zip(a, b)", "zip(a, a)"),
    ("16", " or ", " and "),
    ("17", "join(a, b)", "meet(a, b)"),
    ("18", "meet(a, b)", "join(a, b)"),
    ("19", "0, 1, 0, 1", "0, 1, 2, 1"),
    ("20", "0, 1, 2, 2", "0, 0, 2, 2"),
    ("21", "== 1", ">= 1"),
    ("22", "mu[i]", "a[i]"),
    ("23", "j != skip", "j == skip"),
]


def mutants():
    src = Path(__file__).read_bytes()
    eq(src.isascii() and 13 not in src and src.endswith(bytes([10])), True, "source-format")
    lines = src.decode("ascii").splitlines()
    eq(max(map(len, lines)) <= 115, True, "width")
    eq(all(c not in src for c in (bytes([47]), bytes([92]), bytes([42, 42]))), True, "punctuation")
    tree = ast.parse(src)
    eq(any(isinstance(t, ast.Assert) for t in ast.walk(tree)), False, "unguarded")
    eq(any(isinstance(t, ast.Constant) and isinstance(t.value, float) for t in ast.walk(tree)), False, "number")
    eq(b".bit" + b"_count" not in src, True, "api")
    checked = 0
    with tempfile.TemporaryDirectory() as tmp:
        for ix, (tag, old, new) in enumerate(MUT):
            ids = [i for i, line in enumerate(lines) if line.endswith("# m" + tag)]
            eq(len(ids), 1, "mutation-site")
            k = ids[0]
            eq(old in lines[k], True, "mutation-token")
            seq = lines.copy()
            seq[k] = seq[k].replace(old, new, 1)
            name = Path(tmp).joinpath("case" + str(ix) + ".py")
            name.write_bytes(bytes([10]).join(s.encode("ascii") for s in seq) + bytes([10]))
            for opt in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + opt + [str(name), "child"]
                res = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=45)
                if res.returncode != 23 or res.stderr or not res.stdout.startswith(b"REJECT "):
                    raise Reject("mutant-" + str(ix + 1) + "-" + tag)
            checked += 1
    return checked


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        run()
        if sys.argv[1:] != ["child"]:
            n = mutants()
            print("FIORAVANTI_QUASIDIAG_SATURATION: PASS")
            print("Independent physical mutations, both modes rejected:", n)
        return 0
    except Reject as err:
        print("REJECT", err)
        return 23


if __name__ == "__main__":
    sys.exit(main())
