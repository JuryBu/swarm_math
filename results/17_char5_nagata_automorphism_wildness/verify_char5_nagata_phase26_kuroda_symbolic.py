# Exact arithmetic in the prime field, with a square-zero tangent.
def forward(x, y, z):
    d = x*z+y*y
    return (x-2*y*d-z*d*d) % 5, (y+z*d) % 5, z % 5


def inverse(u, v, z):
    d = u*z+v*v
    return (u+2*v*d-z*d*d) % 5, (v-z*d) % 5, z % 5


def tangent(x, y, z, a, b, c):
    d = x*z+y*y
    dd = a*z+x*c+2*y*b
    return (a-2*b*d-2*y*dd-c*d*d-2*z*d*dd) % 5, (b+c*d+z*dd) % 5, c % 5


def inverse_rows(u, v, z):
    return ((1-2*z*v) % 5, (-2*u*z-6*v*v+4*u*z*z*v+4*z*v*v*v) % 5,
            z*z % 5, (1+2*z*v-2*u*z*z*z-2*z*z*v*v) % 5)


def surviving(order):
    a, b, c = order
    return {a, b} == {0, 1} and b != c


def jet_product(p, q):
    a, b = p
    c, d = q
    return (a*c) % 5, (a*d+b*c) % 5


def root_five(entries):
    result = {}
    for k, c in entries.items():
        v = c % 5
        if v:
            if any(i % 5 for i in k):
                return None
            result[tuple(i // 5 for i in k)] = v
    return result


# END CORE
import ast
import itertools
import json
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


def need(ok, why):
    if not ok:
        raise CheckError(why)


def exercise(g):
    f, inv, tan, rows, keeps, jet, root = (g[n] for n in CHANGES)
    expected = {(0, 1, 0), (0, 1, 2), (1, 0, 1), (1, 0, 2)}
    need({t for t in itertools.product(range(3), repeat=3) if keeps(t)} == expected, "coordinate schedule")
    need(root({(10, 5, 0): 7, (1, 2, 0): 5}) == {(2, 1, 0): 2} and root({(0, 0, 1): 1}) is None, "fifth lattice and coefficients")
    need(jet((2, 3), (4, 1)) == (3, 4) and jet((0, 1), (0, 1)) == (0, 0), "dual algebra")
    for a in range(5):
        # At input (0,1,epsilon), direction (a,0,0). Tangent of the
        # second output is a*epsilon^2; first changes by -2*a*epsilon.
        eps = (0, 1)
        need(jet((a, 0), jet(eps, eps)) == (0, 0) and jet((-2*a, 0), eps) == (0, (-2*a) % 5), "nilpotent direction")
    count = 0
    for u, v, z in itertools.product(range(5), repeat=3):
        p = inv(u, v, z)
        need(f(*p) == (u, v, z) and inv(*f(u, v, z)) == (u, v, z), "inverse substitution")
        A, B, C, D = rows(u, v, z)
        need((A*D-B*C) % 5 == 1, "Jacobian over the passive ring")
        for a, b in itertools.product(range(5), repeat=2):
            need(tan(*p, a, b, 0) == ((a*A+b*B) % 5, (a*C+b*D) % 5, 0), "direction transported along inverse")
            count += 1
    need(tan(0, 1, 0, 0, 0, 1) == (4, 1, 1) and tan(0, 1, 0, 0, 1, 0) == (4, 1, 0), "non-horizontal directions")
    # A linear form taking a constant at every listed gradient is zero.
    for axis in (0, 1):
        for a, b, c in itertools.product(range(5), repeat=3):
            vals = {tan(x, y, z, a, b, c)[axis] for x, y, z in itertools.product(range(5), repeat=3)}
            need((len(vals) == 1) == (a == b == c == 0), "one-letter directional test")
    # For fixed u=0,z=1, all v share the first argument to the correction.
    # A constant y-direction expression already forces b=0 in this slice.
    for a, b, k in itertools.product(range(5), repeat=3):
        data = [rows(0, v, 1) for v in range(5)]
        vals = {(a*C+b*D+k*(a*A+b*B)) % 5 for A, B, C, D in data}
        need(len(vals) != 1 or b == 0, "cubic coefficient and quadratic coefficient")
    return count


CHANGES = {
    "forward": (("x-2*y*d-z*d*d", "x+2*y*d-z*d*d"), ("(y+z*d) % 5", "(y-z*d) % 5")),
    "inverse": (("u+2*v*d-z*d*d", "u-2*v*d-z*d*d"), ("(v-z*d) % 5", "(v+z*d) % 5")),
    "tangent": (("a*z+x*c+2*y*b", "a*z+x*c+y*b"), ("-c*d*d-2*z*d*dd", "+c*d*d-2*z*d*dd")),
    "inverse_rows": (("1-2*z*v", "1+2*z*v"), ("2*u*z*z*z", "2*u*z*z")),
    "surviving": (("{a, b} == {0, 1}", "{a, b} == {0, 2}"), ("and b != c", "and a != c")),
    "jet_product": (("(a*c) % 5", "(a+c) % 5"), ("a*d+b*c", "a*d-b*c")),
    "root_five": (("if any(i % 5 for i in k):", "if all(i % 5 for i in k):"), ("tuple(i // 5 for i in k)", "tuple(i % 5 for i in k)")),
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes()
    core = raw.decode("ascii").split("# END CORE")[0]
    need(b"\r" not in raw and max(map(len, raw.splitlines())) <= 240, "portable source")
    tree = ast.parse(raw, feature_version=(3, 9))
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Div, ast.Assert)), "integer arithmetic and optimization-safe checks")
        need(not (isinstance(node, ast.Constant) and type(node.value).__name__ == "flo"+"at"), "no fractional constants")
        need(not (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow) and isinstance(node.right, ast.UnaryOp)), "no signed exponent")
    defs = [n for n in ast.parse(core).body if isinstance(n, ast.FunctionDef)]
    need([n.name for n in defs] == list(CHANGES), "production inventory")
    count = exercise(globals())
    killed = 0
    for node in defs:
        frag = ast.get_source_segment(core, node)
        sites = CHANGES[node.name]
        need(len({before for before, after in sites}) == len(sites) >= 2, "distinct controls")
        for before, after in sites:
            need(before in frag and core.count(before) == 1 and before != after, "unique physical anchor")
            glob = {}
            exec(compile(core.replace(before, after), "<control>", "exec"), glob)
            try:
                exercise(glob)
            except CheckError:
                killed += 1
            else:
                raise CheckError("missed destructive change")
    print(json.dumps(dict(functions=len(defs), mutants=killed, horizontal_jets=count, schedules=27, surviving=4), sort_keys=True))


if __name__ == "__main__":
    main()
