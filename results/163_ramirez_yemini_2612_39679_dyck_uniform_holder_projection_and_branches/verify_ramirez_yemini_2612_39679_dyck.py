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


def stack(w):
    left, pending, pairs = 0, [], []
    for j, op in enumerate(w):
        if op:
            pending.append(j)  # m01
        elif pending:
            pairs.append((pending.pop(), j))  # m02
        else:
            left += 1  # m03
    return left, len(pending), tuple(sorted(pairs))


def refpairs(w):
    out = []
    for i, op in enumerate(w):
        if not op:
            continue
        level = 1
        for j in range(i + 1, len(w)):
            level += 1 if w[j] else -1
            if not level:
                out.append((i, j))
                break
    return tuple(out)


def countn(m, n):
    total = 0
    for w in itertools.product((0, 1), repeat=n):
        a, b, pairs = stack(w)
        ref = refpairs(w)
        eq(pairs, ref, "pairs")
        eq((a, b), (w.count(0) - len(ref), sum(w) - len(ref)), "residual")
        total += pow(m, len(pairs))  # m04
        if n % 2:
            kinds = itertools.product((0, 1), repeat=2)
            branches = sum(pow(m, len(refpairs((i,) + w + (j,))) - len(ref)) for i, j in kinds)
            wanted = (m + 1) * (m + 1) if a and b else 2 * (m + 1)  # m05
            eq(wanted, branches, "branches")
    return total


def run():
    for m in (2, 3, 5):
        eq(countn(m, 1), 2, "w1")
        eq(countn(m, 3), 4 * m + 4, "w3")
        eq(countn(m, 5), 10 * m * m + 16 * m + 6, "w5")
        countn(m, 7)
    eq(3 * 25 + 4 * 68 < 14 * 25, True, "uniform-bound")


MUT = [
    ("01", "append(j)", "append(0)"),
    ("02", "pending.pop()", "pending.pop(0)"),
    ("03", "left += 1", "left += 2"),
    ("04", "len(pairs)", "len(pairs) + 1"),
    ("05", "a and b", "a or b"),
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
            print("DYCK_PROJECTION_BRANCHES: PASS")
            print("Independent physical mutations, both modes rejected:", n)
        return 0
    except Reject as err:
        print("REJECT", err)
        return 23


if __name__ == "__main__":
    sys.exit(main())
