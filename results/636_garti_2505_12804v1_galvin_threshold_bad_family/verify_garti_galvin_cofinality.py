"""Exact finite trace and common-witness poset checks. Python 3.9+, standard library."""
import itertools
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def eq(x, y, label):
    if x != y:
        raise Rejected(label)


def universe(n):
    return (1 << n) - 1


def pts(m, n):
    return frozenset(j for j in range(n) if m & (1 << j))


def mask(z):
    return sum(1 << j for j in z)


def tail(n, i):
    return universe(n) ^ universe(i)


def trimmed(c, n, i):
    return c & tail(n, i)


def below(a, b):
    return a & b == a


def meet(a, b):
    return a & b


def compatible(a, b):
    return bool(a & b)


def union(a, b):
    return a | b


def allmeet(ms, n):
    z = universe(n)
    for m in ms:
        z &= m
    return z


def image_size(ms):
    return len(set(ms))


def fibre(ms, c):
    return sum(1 for d in ms if d == c)


def select(rows, sub):
    return [rows[k] for k in range(len(rows)) if sub & (1 << k)]


def support(rows):
    return sorted(set(i for i, c in rows))


def local(rows, i):
    return [c for j, c in rows if j == i]


def cover(rows, b):
    return [(i, c) for i, c in rows if below(b, c)]


def guarded(rows, b, n):
    return [(i, c) for i, c in rows if below(b, trimmed(c, n, i))]


def least(m, n):
    return min(pts(m, n), default=n)


def last(ms):
    return max(ms, default=-1)


def budget(counts, bmin):
    return sum(k for i, k in enumerate(counts) if i <= bmin)


def power_rows(rows, sub):
    return set(select(rows, sub))


def positional(n):
    checked = 0
    for a, b in itertools.product(range(1, 1 << n), repeat=2):
        x, y = pts(a, n), pts(b, n)
        eq(mask(x), a, "set representation")
        eq(below(a, b), x <= y, "refinement")
        eq(union(a, b), mask(x | y), "common relaxation")
        eq(meet(a, b), mask(x & y), "intersection")
        lower = [c for c in range(1, 1 << n) if below(c, a) and below(c, b)]
        eq(compatible(a, b), bool(lower), "common stronger condition")
        if lower:
            eq(all(below(c, meet(a, b)) for c in lower), True, "greatest common refinement")
        for c in range(1, 1 << n):
            if below(a, b) and below(b, c):
                eq(below(a, c), True, "transitivity")
        checked += 1
    return checked


def trimming(n):
    checked = 0
    for i in range(n + 1):
        expected = frozenset(range(i, n))
        eq(pts(tail(n, i), n), expected, "tail threshold")
        allc = range(1 << n)
        imgs = [trimmed(c, n, i) for c in allc]
        eq(image_size(imgs), 1 << (n - i), "image cardinality")
        for c in allc:
            eq(pts(trimmed(c, n, i), n), pts(c, n) & expected, "trimmed row")
            eq(fibre(imgs, c), (1 << i) if pts(c, n) <= expected else 0, "bounded-prefix fibres")
        checked += len(imgs)
    return checked


def trace(rows, n):
    both = [0, 0]
    mass = 0
    for sub in range(1 << len(rows)):
        selected = select(rows, sub)
        direct = [r for k, r in enumerate(rows) if sub // (2 ** k) % 2 == 1]
        eq(selected, direct, "index-level selection")
        eq(power_rows(rows, sub), set(direct), "distinct rows")
        eq(support(selected), sorted({r[0] for r in direct}), "visited blocks")
        obs = allmeet((trimmed(c, n, i) for i, c in selected), n)
        ref = {j for j in range(n) if all(i <= j and j in pts(c, n) for i, c in direct)}
        eq(pts(obs, n), ref, "intersection of guarded rows")
        raw = allmeet((c for i, c in selected), n)
        top = last(support(selected))
        eq(top, max((i for i, c in direct), default=-1), "largest guard")
        eq(obs, raw & tail(n, max(0, top)), "tail-of-maximum law")
        for b in range(1, 1 << n):
            bp = pts(b, n)
            m = least(b, n)
            eq(m, min(bp), "least common-witness ordinal")
            captured = guarded(selected, b, n)
            base = cover(selected, b)
            target = [(i, c) for i, c in direct if all(i <= j and (1 << j) & c for j in bp)]
            eq(captured, target, "exact capture")
            eq(base, [(i, c) for i, c in direct if bp <= pts(c, n)], "unguarded capture")
            counts = [len(local(base, i)) for i in range(n)]
            eq(counts, [sum(j == i for j, c in base) for i in range(n)], "block multiplicity")
            eq(len(captured), budget(counts, m), "bounded block sum")
            eq(below(b, obs), len(captured) == len(selected), "universal membership")
            eq(all(i <= m for i in support(captured)), True, "no jump above first point")
            if selected and below(b, raw) and not below(b, obs):
                both[0] += 1
            if selected and not below(b, raw) and top <= m:
                both[1] += 1
            mass += len(captured)
    eq(min(both) > 0, True, "both obstruction mechanisms present")
    return mass, both


def run():
    eq(universe(0), 0, "empty universe")
    p = sum(positional(n) for n in (2, 3, 4))
    t = sum(trimming(n) for n in (2, 3, 4, 5, 6))
    rows = [(0, 12), (0, 13), (1, 12), (1, 13), (2, 14), (3, 15)]
    mass, h = trace(rows, 4)
    eq(mass > 0, True, "nonempty incidence")
    return "ordered_pairs=%d tails=%d selections=64 tests_per_selection=15 mass=%d split=%s" % (
        p, t, mass, ",".join(map(str, h)))


# Replace one executable line. Expected values are independently constructed, never mutated.
MOVES = (
    ("return (1 << n) - 1", "return (1 << n)"),
    ("if m & (1 << j)", "if not m & (1 << j)"),
    ("return sum(1 << j for j in z)", "return sum(2 << j for j in z)"),
    ("return universe(n) ^ universe(i)", "return universe(n) & universe(i)"),
    ("return c & tail(n, i)", "return c | tail(n, i)"),
    ("return a & b == a", "return a & b == b"),
    ("return a & b", "return a | b"),
    ("return bool(a & b)", "return bool(a ^ b)"),
    ("return a | b", "return a ^ b"),
    ("z = universe(n)", "z = 0"),
    ("z &= m", "z |= m"),
    ("return len(set(ms))", "return len(ms)"),
    ("if d == c", "if d != c"),
    ("if sub & (1 << k)", "if sub & (2 << k)"),
    ("return sorted(set(i for i, c in rows))", "return sorted(i for i, c in rows)"),
    ("if j == i]", "if j < i]"),
    ("if below(b, c)]", "if below(c, b)]"),
    ("if below(b, trimmed(c, n, i))]", "if below(b, c)]"),
    ("return min(pts(m, n), default=n)", "return max(pts(m, n), default=n)"),
    ("return max(ms, default=-1)", "return min(ms, default=-1)"),
    ("if i <= bmin", "if i < bmin"),
    ("return set(select(rows, sub))", "return set(rows)"),
    ("return c & tail(n, i)", "return c ^ tail(n, i)"),
    ("return a & b == a", "return a & b != 0"),
    ("return a & b", "return a ^ b"),
    ("return bool(a & b)", "return a == b"),
    ("return a | b", "return a & b"),
    ("return len(set(ms))", "return len(set(ms)) - (0 in ms)"),
    ("if d == c", "if below(c, d)"),
    ("return sorted(set(i for i, c in rows))", "return sorted(set(c for i, c in rows))"),
    ("if j == i]", "if j <= i]"),
    ("if below(b, trimmed(c, n, i))]", "if below(trimmed(c, n, i), b)]"),
    ("if i <= bmin", "if i >= bmin"),
    ("return max(ms, default=-1)", "return max(ms, default=0)"),
)


def mutate():
    with open(__file__, "r", encoding="ascii", newline="") as f:
        original = f.read()
    head, tailtext = original.split("# Replace one executable line.", 1)
    args = [sys.executable, "-B", "-S"]
    if sys.flags.optimize:
        args.append("-" + "O" * sys.flags.optimize)
    env = os.environ.copy()
    env["GALVIN_FLAGS"] = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for k, (old, new) in enumerate(MOVES):
            lines = head.splitlines(True)
            hits = [j for j, line in enumerate(lines) if old in line and line.lstrip().startswith("return ")]
            if old.startswith("z " ) or old.startswith("z &"):
                hits = [j for j, line in enumerate(lines) if line.strip() == old]
            exact = [j for j in hits if lines[j].strip() == old]
            chosen = exact if exact else hits
            if len(chosen) != 1:
                raise RuntimeError("ambiguous mutation %d" % k)
            j = chosen[0]
            lines[j] = lines[j].replace(old, new)
            child = os.path.join(tmp, "case_%02d.py" % k)
            with open(child, "w", encoding="ascii", newline="\n") as f:
                f.write("".join(lines) + "# Replace one executable line." + tailtext)
            r = subprocess.run(args + [child, "--child"], env=env, capture_output=True, check=False)
            if r.returncode != 37 or not r.stdout.startswith(b"REJECT: ") or r.stderr:
                raise RuntimeError("not a controlled mathematical rejection: %d %r %r" % (k, r.stdout, r.stderr))
            print("%02d %s" % (k + 1, r.stdout.decode("ascii").strip()))
    print("physical mathematical rejections: %d/%d" % (len(MOVES), len(MOVES)))


if __name__ == "__main__":
    opts = sys.argv[1:]
    if opts == ["--child"]:
        flags = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if os.environ.get("GALVIN_FLAGS") != flags:
            raise SystemExit(54)
    elif opts not in ([], ["--mutate"]):
        raise SystemExit(2)
    try:
        print(run())
    except Rejected as e:
        print("REJECT: " + str(e))
        raise SystemExit(37)
    if opts == ["--mutate"]:
        mutate()
