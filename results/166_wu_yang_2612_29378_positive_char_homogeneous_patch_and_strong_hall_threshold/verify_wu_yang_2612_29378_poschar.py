import ast
import subprocess
import sys
import tempfile
from pathlib import Path


class Reject(Exception):
    pass


def eq(a, b, tag):
    if a != b:
        raise Reject(tag)


def cross(pairs, f):
    return sum(1 for h, b in pairs if h in f and b not in f)  # m24


def residues(m, p):
    return [k % p for k in range(1, m)]  # m25


def fac(p):
    k = 1
    for i in range(1, p + 1):  # m26
        k *= i
    return k


def poly(p, n, degree):
    z = (0,) * n
    out = {z: 1}
    for _ in range(degree):
        nxt = {}
        for mon, v in out.items():
            for i in range(n):
                a = list(mon)
                a[i] += 1  # m27
                key = tuple(a)
                nxt[key] = (nxt.get(key, 0) + v) % p  # m28
        out = {k: v for k, v in nxt.items() if v}
    return out


def run():
    for p in (2, 3, 5, 7):
        eq(fac(p) % p, 0, "factorial")
        eq(fac(p - 1) % p, p - 1, "factorial")
        w = [("L", j) for j in range(p + 1)]
        eq(cross(w, {"L"}), p + 1, "flat")
        eq(cross(w, {"L", 0}), p, "flat")
        eq(0 in residues(p, p), False, "pole")
        eq(0 in residues(p + 1, p), True, "pole")
        eq(len(poly(p, 2, p)), 2, "freshman")
        eq(poly(p, 2, p), {(p, 0): 1, (0, p): 1}, "freshman")
        eq(len(poly(p, 2, p - 1)), p, "below")
        eq((0, p) in poly(p, 2, p), True, "cap")
    eq(fac(3), 6, "factorial")
    for p in (2, 3, 5):
        eq(poly(p, 1, p), {(p,): 1}, "repeated-coefficient")
        eq(fac(p) % p, 0, "repeated-permanent")


MUT = [
    ("24", "b not in f", "b in f"),
    ("25", "range(1, m)", "range(1, m + 1)"),
    ("26", "p + 1", "p"),
    ("27", "+= 1", "+= 2"),
    ("28", "+ v", "- v"),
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
            print("WU_YANG_POSCHAR_HALL_THRESHOLD: PASS")
            print("Independent physical mutations, both modes rejected:", n)
        return 0
    except Reject as err:
        print("REJECT", err)
        return 23


if __name__ == "__main__":
    sys.exit(main())
