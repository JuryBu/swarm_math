import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import ast
import collections
import itertools
import math
import pathlib


class CheckError(Exception):
    pass


def check(ok, why):
    if not ok:
        raise CheckError(why)


def spread(x):
    return max(x) - min(x)


def step(x, i, j, strict):
    if i == j or not (0 <= i < len(x) and 0 <= j < len(x)):
        return None
    a, b = x[i], x[j]
    if b == 0 or a < b or (strict and a == b):
        return None
    y = list(x)
    y[i], y[j] = a - b, 2 * b
    return tuple(y)


def formula(x):
    k, n = len(x), sum(x)
    if k == 1:
        return 0
    if k == 2:
        w, best = x[0], n
        for _ in range(n):
            if w:
                best = min(best, abs(n - 2 * w))
            w = (2 * w) % n
        return best
    g = math.gcd(*x)
    reduced = tuple(a // g for a in x)
    q, r = divmod(sum(reduced), k)
    o = sum(a % 2 for a in reduced)
    if r == 0 and q & (q - 1) == 0:
        return 0
    demand = (k - r) if q % 2 else r
    return g if r > 0 and o >= demand else 2 * g


def optimum(x, strict):
    todo = collections.deque([x])
    seen = {x}
    best = spread(x)
    while todo:
        z = todo.popleft()
        best = min(best, spread(z))
        for i, j in itertools.permutations(range(len(z)), 2):
            y = step(z, i, j, strict)
            if y is not None:
                check(min(y) >= 0 and sum(y) == sum(x), "transition mass")
                if y not in seen:
                    seen.add(y)
                    todo.append(y)
    return best


def known():
    check(spread((0, 2, 7)) == 7 and spread((3, 7, 8)) == 5, "spread")
    check(step((4, 4), 0, 1, False) == (0, 8), "tie")
    check(step((4, 4), 1, 0, True) is None, "strict tie")
    check(step((0, 8), 1, 0, False) is None, "dead")
    check(step((2, 6), 1, 0, True) == (4, 4), "strict")
    for x, value in (((3, 14), 3), ((1, 2, 6), 2), ((1, 1, 2, 2, 8), 2),
                     ((6, 6, 10, 10), 0), ((6, 9, 9), 3), ((2, 4, 12), 4),
                     ((3, 9), 0), ((42,), 0)):
        check(formula(x) == value, "formula")
        for strict in (False, True):
            check(optimum(x, strict) == value, "optimum")


MUTANTS = (
    ("spread", "max(x) - min(x)", "max(x) + min(x)"),
    ("spread", "max(x) - min(x)", "max(x) - max(x)"),
    ("step", "(strict and a == b)", "(not strict and a == b)"),
    ("step", "a - b, 2 * b", "a - b, b"),
    ("formula", "abs(n - 2 * w)", "abs(n - w)"),
    ("formula", "else 2 * g", "else g"),
    ("optimum", "best = min(best, spread(z))", "best = max(best, spread(z))"),
    ("optimum", "if y not in seen:", "if y in seen and False:"),
)


def audit(source):
    check(b"\r" not in source, "LF")
    root = ast.parse(source.decode("utf-8"))
    for node in ast.walk(root):
        check(not isinstance(node, (ast.Div, ast.Assert)), "integer-only")
        if isinstance(node, ast.Constant):
            check(not isinstance(node.value, (float, complex)), "integer literals")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            check(isinstance(node.right, ast.Constant) and type(node.right.value) is int and
                  node.right.value >= 0, "unchecked exponent")
    doc = source.decode("utf-8")
    for name, old, new in MUTANTS:
        fn = next(a for a in root.body if isinstance(a, ast.FunctionDef) and a.name == name)
        lines = doc.splitlines(True)
        body = "".join(lines[fn.lineno-1:fn.end_lineno])
        check(body.count(old) == 1, "anchor")
        lines[fn.lineno-1:fn.end_lineno] = [body.replace(old, new)]
        ctx = {"__name__": "variant"}
        exec(compile("".join(lines), "<mutant>", "exec"), ctx)
        ctx["CheckError"] = CheckError
        try:
            ctx["known"]()
        except CheckError:
            pass
        else:
            raise CheckError("mutant survived: " + name)


def main():
    known()
    audit(pathlib.Path(__file__).read_bytes())
    checked = 0
    for k, cap in ((1, 15), (2, 26), (3, 14), (4, 12), (5, 11)):
        for bars in itertools.combinations(range(1, cap + 1), k):
            x = tuple(b-a for a, b in zip((0,) + bars[:-1], bars))
            expected = formula(x)
            for strict in (False, True):
                check(optimum(x, strict) == expected, "finite comparison")
            checked += 1
    print("Independent labelled comparisons:", checked, "starts, both rules.")
    print("Source mutants: 8/8 (four production functions, CheckError only).")
    print("FINITE_CROSSCHECK_VERIFIED")


if __name__ == "__main__":
    main()
