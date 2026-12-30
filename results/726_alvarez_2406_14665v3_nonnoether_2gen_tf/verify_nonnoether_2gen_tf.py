import argparse
import ast
import itertools as it
import json
import os
from numbers import Number
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(test, message):
    if not test:
        raise ValueError(message)


def span(vectors):
    s = {0}
    for v in vectors:
        s |= {v ^ w for w in s}  # F01
    return frozenset(s)


def prod(a, b, relation):
    z = (a & 1) * b  # F02
    if a & 2:
        z ^= ((b & 1) << 1) ^ (relation if b & 2 else 0)  # F03
    return z


def times(a, v, relation):
    return prod(a, v & 3, relation) | (prod(a, v >> 2, relation) << 2)  # F04


def maps(relation):
    tables = []
    for c1, c2 in it.product(range(16), repeat=2):
        tab = tuple(times(v & 3, c1, relation) ^ times(v >> 2, c2, relation) for v in range(16))  # F05
        tables.append(tab)
    return tables


def spaces():
    found = {frozenset({0})}
    todo = list(found)
    while todo:
        w = todo.pop()
        for v in range(1, 16):
            if v not in w:
                u = w | {v ^ x for x in w}  # F06
                if u not in found:
                    found.add(u)
                    todo.append(u)
    return found


def model(relation):
    tables = maps(relation)
    units = [g for g in tables if len(set(g)) == 16]  # F07
    expected = {3: 180, 2: 36, 0: 96}
    check(len(units) == expected[relation], "linear group order")
    full = frozenset(range(16))
    all_w = spaces()
    check(len(all_w) == 67, "binary subspaces in dimension four")
    spanning = {w for w in all_w if span(tuple(w) + tuple(times(2, x, relation) for x in w)) == full}  # F08
    done = set()
    sizes = []
    for d in range(3):
        basis = [1, 4] + [2, 8][:d]  # F09
        normal = span(basis)
        orbit = {frozenset(g[x] for x in normal) for g in units}  # F10
        check(not (done & orbit), "overlapping sectors")
        done |= orbit
        sizes.append(len(orbit))
    check(done == spanning, "classification by actual enumerated orbits")
    projections = []
    for f in tables:
        if len(set(f)) == 4 and all(f[f[x]] == f[x] for x in full):  # F11
            image = set(f)
            kernel = {x for x in full if f[x] == 0}
            lines = [{times(a, v, relation) for a in range(4)} for v in full]
            if image in lines and kernel in lines:
                projections.append(f)
    check(all(any(all(f[x] in w for x in w) for f in projections) for w in spanning), "rank-one split")
    count = 0
    for xyz in it.product(range(4), repeat=3):
        z = span(xyz)
        check(any(span(pair) == z for pair in it.combinations(xyz, 2)), "two generators in the fiber")
        count += 1
    check(count == 64, "all residue triples")
    return {"orbits": sizes, "projections": len(projections), "spaces": len(spanning), "triples": count}


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mult(a, b, q):
    return [[sum(x * y for x, y in zip(row, col)) % q for col in zip(*b)] for row in a]  # F12


def swapcols(a, i, j):
    for row in a:
        row[i], row[j] = row[j], row[i]


def vals(x, q):
    if x == 0:
        return q  # F13
    return x & (-x)


def smith(x, q):
    d = [row[:] for row in x]
    n, m = len(d), len(d[0])
    p, s = eye(n), eye(m)
    for i in range(min(n, m)):
        v, u, w = min((vals(d[k][j], q), k, j) for k in range(i, n) for j in range(i, m))  # F14
        if v == q:
            break
        for a in [d, p]:
            a[i], a[u] = a[u], a[i]  # F15
        for a in [d, s]:
            swapcols(a, i, w)  # F16
        check(d[i][i] % v == 0 and (d[i][i] // v) % 2 == 1, "exact unit pivot factor")
        h = pow(d[i][i] // v, -1, q)  # F17
        for a in [d, p]:
            a[i] = [h * z % q for z in a[i]]
        for k in range(i + 1, n):
            t = d[k][i] // v  # F18
            for a in [d, p]:
                a[k] = [(y - t * z) % q for y, z in zip(a[k], a[i])]  # F19
        for j in range(i + 1, m):
            t = d[i][j] // v  # F20
            for a in [d, s]:
                for row in a:
                    row[j] = (row[j] - t * row[i]) % q  # F21
    return p, d, s


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1) ** j * v * det([r[:j] + r[j + 1:] for r in a[1:]]) for j, v in enumerate(a[0]))


def chain():
    hist = {}
    for q, cols in [(4, 3), (8, 2)]:
        totals = {}
        for items in it.product(range(q), repeat=2 * cols):
            x = [list(items[:cols]), list(items[cols:])]
            p, d, s = smith(x, q)
            check(det(p) % 2 == 1 and det(s) % 2 == 1, "invertible Smith operations")
            check(mult(mult(p, x, q), s, q) == d, "physical Smith identity")
            check(all(z == 0 for i, row in enumerate(d) for j, z in enumerate(row) if i != j), "diagonal")
            e, f = vals(d[0][0], q), vals(d[1][1], q)
            check(f % e == 0 and e in (1, 2, 4, 8) and f in (1, 2, 4, 8), "nested ideals")  # F22
            size = (q // e) * (q // f)  # F23
            totals[size] = totals.get(size, 0) + 1
        check(sum(totals.values()) == 4096 and totals.get(1) == 1, "all chain matrices")
        check(totals[q * q] == (2688 if q == 4 else 1536), "full image count")
        hist[str(q)] = totals
    return hist


def dyadic():
    monomials = list(it.product((Fraction(1, 8), Fraction(1, 4), Fraction(3, 8)), (1, 2, 3)))  # F24
    hist = {1: 0, 2: 0}
    for xyz in it.product(monomials, repeat=3):
        lowest = min(e for e, _ in xyz)  # F25
        leads = [a for e, a in xyz if e == lowest]  # F26
        chosen = []
        for a in leads:
            if a not in span(chosen):
                chosen.append(a)  # F27
        check(len(chosen) in (1, 2), "dyadic generator bound")
        for e, b in xyz:
            if e == lowest:
                check(b in span(chosen), "degree-zero coefficients must be in base field")
            else:
                check(e - lowest > 0, "positive-value coefficient lies in the conductor")
                check(any(prod(c, chosen[0], 3) == b for c in range(1, 4)), "exact monomial relation")
        hist[len(chosen)] += 1
    check(hist == {1: 495, 2: 234}, "dyadic histogram")
    check(len(span((1, 2, 4))) == 8, "cubic residue obstruction: three independent basis vectors")  # F28
    return hist


def mainchecks():
    examples = {str(rel): model(rel) for rel in [0, 2, 3]}
    check(examples["2"]["orbits"] == [6, 9, 1], "split common-basis test")
    check(examples["3"]["orbits"] == [30, 15, 1], "field orbit sizes")
    check(examples["0"]["orbits"] == [16, 12, 1], "ramified orbit sizes")
    return {"chain_image_hist": chain(), "dyadic": dyadic(), "residue_algebras": examples}


FAULTS = [
    ("v ^ w", "w"),
    ("(a & 1) * b", "0"),
    ("relation if b & 2 else 0", "0"),
    ("v >> 2", "v & 3"),
    ("^ times(v >> 2, c2, relation)", "^ times(v & 3, c2, relation)"),
    ("v ^ x", "v"),
    ("== 16", "== 15"),
    ("times(2, x, relation)", "times(1, x, relation)"),
    ("[1, 4]", "[1, 1]"),
    ("in units", "in units[:1]"),
    ("len(set(f)) == 4", "len(set(f)) == 3"),
    ("sum(x * y", "sum(x + y"),
    ("return q", "return 1"),
    ("min((vals", "max((vals"),
    ("a[u], a[i]", "a[i], a[u]"),
    ("swapcols(a, i, w)", "swapcols(a, i, i)"),
    ("// v, -1", "// v, 0"),
    ("d[k][i] // v", "0"),
    ("y - t * z", "y + t * z"),
    ("d[i][j] // v", "0"),
    ("row[j] - t * row[i]", "row[j] + t * row[i]"),
    ("f % e == 0", "f % e != 0"),
    ("(q // e) * (q // f)", "(q // e) + (q // f)"),
    ("Fraction(3, 8)", "Fraction(1, 8)"),
    ("min(e for", "max(e for"),
    ("e == lowest", "e != lowest"),
    ("chosen.append(a)", "chosen.append(0)"),
    ("(1, 2, 4)", "(1, 2, 3)"),
]


def hygiene(raw):
    source = raw.decode("ascii")
    check(raw.endswith(b"\n") and b"\r" not in raw, "pure LF")
    check(not source.startswith("#!") and max(map(len, source.splitlines())) <= 115, "source shape")
    for z in ast.walk(ast.parse(source)):
        check(not isinstance(z, (ast.Div, ast.Assert)), "forbidden syntax")
        if isinstance(z, ast.Constant) and isinstance(z.value, Number):
            check(isinstance(z.value, int), "nonintegral constant")
        check(not (isinstance(z, ast.Attribute) and z.attr == "bit_" + "count"), "unsupported attribute")
    return source


def mutations(source):
    opted = ["-O"] if sys.flags.optimize else []
    allowed = {
        "overlapping sectors", "linear group order", "binary subspaces in dimension four",
        "classification by actual enumerated orbits", "rank-one split", "physical Smith identity",
        "exact unit pivot factor", "diagonal", "nested ideals", "all chain matrices",
        "dyadic histogram", "positive-value coefficient lies in the conductor", "dyadic generator bound",
        "cubic residue obstruction: three independent basis vectors",
    }
    rejected = set()
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(FAULTS, 1):
            tag = "# F%02d" % i
            lines = source.splitlines(True)
            hits = [k for k, line in enumerate(lines) if line.rstrip().endswith(tag)]
            check(len(hits) == 1 and lines[hits[0]].count(old) == 1, "invalid mutation target " + tag)
            lines[hits[0]] = lines[hits[0]].replace(old, new)
            altered = "".join(lines)
            check(sum(a != b for a, b in zip(source.splitlines(), altered.splitlines())) == 1, "one physical line")
            name = os.path.join(td, "mutant_%02d.py" % i)
            check(altered not in rejected, "duplicate mutation")
            rejected.add(altered)
            compile(altered, name, "exec")
            with open(name, "wb") as f:
                f.write(altered.encode("ascii"))
            result = subprocess.run([sys.executable, "-B", "-S"] + opted + [name], capture_output=True, timeout=30)
            tail = result.stderr.decode("utf-8").splitlines()
            check(result.returncode != 0 and tail, "surviving mutation " + tag)
            check(tail[-1] in {"ValueError: " + msg for msg in allowed}, "unexpected failure " + tag)
    return len(FAULTS)


def entry():
    with open(__file__, "rb") as f:
        source = hygiene(f.read())
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    result = mainchecks()
    if args.mutate:
        result["physical_mutants_killed"] = mutations(source)
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    entry()
