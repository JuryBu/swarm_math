"""Finite regressions for saturation, exceptional jets, and the necessity of the stated hypotheses."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile


P = 7
NVAR = 3
ZERO = (0, 0, 0)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def clean(items):
    out = {}
    for key, val in items:
        coef = (out.get(key, 0) + val) % P
        if coef:
            out[key] = coef
        elif key in out:
            del out[key]
    return out


def add(a, b):
    return clean(list(a.items()) + list(b.items()))


def mul(a, b):
    return clean((tuple(x + y for x, y in zip(i, j)), u * v) for i, u in a.items() for j, v in b.items())


def mon(i, j, k, c=1):
    return clean([((i, j, k), c)])


def sub(a, b):
    return add(a, {key: -val for key, val in b.items()})


def shift(a, e):
    return mul(a, mon(e, 0, 0))


def divide(a, e):
    require(all(k[0] >= e for k in a), "nonintegral chart equation")
    return clean(((i - e, j, k), v) for (i, j, k), v in a.items())


def jet(a):
    return {k: v for k, v in a.items() if sum(k) <= 1}


def rank(rows):
    mat = [list(row) for row in rows]
    r = 0
    for j in range(NVAR):
        at = next((s for s in range(r, len(mat)) if mat[s][j] % P), None)
        if at is None:
            continue
        mat[r], mat[at] = mat[at], mat[r]
        inv = pow(mat[r][j] % P, -1, P)
        mat[r] = [(x * inv) % P for x in mat[r]]
        for s in range(r + 1, len(mat)):
            v = mat[s][j]
            mat[s] = [(x - v * y) % P for x, y in zip(mat[s], mat[r])]
        r += 1
    return r


def tangent(a):
    return tuple(a.get(tuple(int(i == j) for i in range(NVAR)), 0) for j in range(NVAR))


def check():
    one = mon(0, 0, 0)
    w = mon(1, 0, 0)
    y = mon(0, 1, 0)
    z = mon(0, 0, 1)
    require(P == 7 and NVAR == 3 and one == {ZERO: 1}, "base and dimension")
    require(add(mul(mon(0, 0, 0, 6), y), y) == {}, "cancellation")
    require(mul(mon(2, 1, 0, 3), mon(1, 0, 4, 4)) == {(3, 1, 4): 5}, "exponents and products")
    require(sub(y, y) == {} and sub({}, z) == {(0, 0, 1): 6}, "subtraction")
    require(divide(shift(z, 3), 3) == z and shift(z, 2) == {(2, 0, 1): 1}, "division exactness")
    try:
        divide(w, 2)
    except ValueError:
        pass
    else:
        raise ValueError("negative exceptional exponent accepted")
    require(jet(add(one, add(y, mul(w, z)))) == add(one, y), "jet order")
    require(tangent(add(y, mon(0, 0, 1, 3))) == (0, 1, 3), "linear coefficients")
    count = 0
    for k, extra, b, c in itertools.product(range(1, 6), range(2, 6), range(1, 7), range(1, 7)):
        # A chart identity with a nonconstant coefficient and two independent strict equations.
        u = add(one, y)
        g = add(y, mon(2, 0, 1, b))
        h = add(z, mon(0, 1, 1, c))
        f1 = shift(h, k)
        f2 = sub(shift(g, k), mul(u, f1))
        n = k + extra
        v1 = mul(mon(n, 0, 0, b), add(one, z))
        v2 = mul(mon(n, 0, 0, c), add(one, y))
        a1 = add(f1, v1)
        a2 = add(f2, v2)
        gnew = divide(add(mul(u, a1), a2), k)
        hnew = divide(a1, k)
        require(gnew == add(g, divide(add(mul(u, v1), v2), k)), "cleared equation")
        require(hnew == add(h, divide(v1, k)), "second transformed equation")
        require(jet(gnew) == y and jet(hnew) == z, "exceptional first jets")
        require(rank([tangent(gnew), tangent(hnew)]) == 2, "regular parameter pair")
        no_point = add(one, divide(v2, k))
        require(jet(no_point) == one, "empty-chart unit")
        count += 1
    require(count == 720, "matrix of chart perturbations")
    # One exceptional order is insufficient: w + (-w) loses its cotangent direction.
    require(divide(sub(shift(w, 3), shift(one, 4)), 3) == {}, "sharp first-jet countercontrol")
    # Cross-check elimination against the determinant on every two-coordinate row pair over F_7.
    vectors = list(itertools.product(range(P), repeat=2))
    pairs = 0
    for (a, b), (c, d) in itertools.product(vectors, repeat=2):
        expected = 2 if (a * d - b * c) % P else int(any((a, b, c, d)))
        require(rank([(a, b, 0), (c, d, 0)]) == expected, "two-row minor detector")
        pairs += 1
    require(rank([(0, 0, 1), (1, 2, 3), (0, 1, 2)]) == 3, "last pivot")
    require(pairs == 2401, "rank inventory")
    return count, pairs


# Each replacement below changes one physical source line in a separate temporary script.
MUTATIONS = (
    ("P = 7", "P = 5"),
    ("NVAR = 3", "NVAR = 2"),
    ("ZERO = (0, 0, 0)", "ZERO = (1, 0, 0)"),
    ("coef = (out.get(key, 0) + val) % P", "coef = val % P"),
    ("out[key] = coef", "out[key] = (coef + 1) % P"),
    ("del out[key]", "out[key] = 0"),
    ("list(a.items()) + list(b.items())", "list(a.items())"),
    ("x + y for x, y in zip(i, j)", "x * y for x, y in zip(i, j)"),
    ("u * v) for i, u", "u + v) for i, u"),
    ("((i, j, k), c)", "((k, j, i), c)"),
    ("{key: -val for key, val", "{key: val for key, val"),
    ("mon(e, 0, 0)", "mon(e + 1, 0, 0)"),
    ("all(k[0] >= e for k in a)", "all(k[0] >= 0 for k in a)"),
    ("((i - e, j, k), v)", "((i, j - e, k), v)"),
    ("sum(k) <= 1", "sum(k) < 1"),
    ("range(r, len(mat)) if", "range(r + 1, len(mat)) if"),
    ("pow(mat[r][j] % P, -1, P)", "1"),
    ("(x - v * y) % P", "(x + v * y) % P"),
    ("i == j) for i", "i != j) for i"),
    ("sub(shift(g, k), mul(u, f1))", "add(shift(g, k), mul(u, f1))"),
    ("n = k + extra", "n = k"),
    ("gnew = divide(add(mul(u, a1), a2), k)", "gnew = divide(add(a1, a2), k)"),
    ("hnew = divide(a1, k)", "hnew = divide(a1, k - 1)"),
    ("no_point = add(one, divide(v2, k))", "no_point = divide(v2, k)"),
)


def mutated(src):
    prefix, suffix = src.split("# Each replacement below", 1)
    with tempfile.TemporaryDirectory() as td:
        file = pathlib.Path(td, "mutant.py")
        for old, new in MUTATIONS:
            require(prefix.count(old) == 1, "ambiguous replacement: " + old)
            changed = prefix.replace(old, new) + "# Each replacement below" + suffix
            require(sum(x != y for x, y in zip(src.splitlines(), changed.splitlines())) == 1, "line count")
            ast.parse(changed)
            file.write_bytes(changed.encode("ascii"))
            cmd = [sys.executable, "-B", "-S", "-O", str(file), "--child"]
            proc = subprocess.run(cmd, capture_output=True)
            require(proc.returncode == 1 and proc.stdout == b"REJECT\n" and not proc.stderr, "escaped: " + old)
    return len(MUTATIONS)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    if args == ["--child"]:
        try:
            check()
        except (ValueError, IndexError, KeyError):
            print("REJECT")
            return 1
        return 0
    require(args in ([], ["--mutate"]), "unknown mode")
    data = pathlib.Path(__file__).read_bytes()
    src = data.decode("ascii")
    require(b"\r" not in data and data.endswith(b"\n"), "line endings")
    require(max(map(len, src.splitlines())) <= 115, "line width")
    for node in ast.walk(ast.parse(src)):
        require(type(node).__name__ not in ("Assert", "Div"), "forbidden syntax")
        if isinstance(node, ast.Constant):
            require(type(node.value) in (int, str, bytes, bool, type(None)), "numeric literal")
    count, pairs = check()
    print("PASS charts=%d rank_pairs=%d first_jet_and_unit_controls=OK" % (count, pairs))
    if args:
        print("PASS mathematical_source_mutants=%d" % mutated(src))
    return 0


if __name__ == "__main__":
    sys.exit(main())
