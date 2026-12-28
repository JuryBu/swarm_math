"""Finite-window audits for the three-track construction. Use --mutations for negative controls."""
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def check(value):
    if not value:
        raise Failed()


def tracks(word):
    left = set(i for i, s in enumerate(word) if s & 1)
    center = set(i for i, s in enumerate(word) if s & 2)
    right = set(i for i, s in enumerate(word) if s & 4)
    return left, center, right


def letter(p, i):
    a = int(i in p[0])
    b = 2 * int(i in p[1])
    c = 4 * int(i in p[2])
    return a + b + c


def move(s, k):
    return {i + k for i in s}


def shear(p, t):
    a = move(p[0], t)
    b = set(p[1])
    c = move(p[2], -t)
    return a, b, c


def distances(p):
    return {i - a for i in p[1] for a in p[0] if 2 * i - a in p[2]}


def valid(p, lower):
    return all(d < lower for d in distances(p))


def oracle(w, lower):
    for i in range(len(w)):
        for d in range(lower, min(i, len(w) - 1 - i) + 1):
            if (w[i - d] & 1) and (w[i] & 2) and (w[i + d] & 4):
                return False
    return True


def sparse(s):
    pts = sorted(s)
    for i, a in enumerate(pts):
        for j in range(i, len(pts)):
            count = j - i + 1
            span = pts[j] - a + 1
            if count * count > span:
                return False
    return True


def glue(u, v, lower, use_sparse):
    if use_sparse:
        gap = (len(u) + len(v)) ** 2
    else:
        gap = max(len(u), len(v))
    joined = u + (0,) * gap + v
    check(joined[:len(u)] == u and joined[-len(v):] == v)
    check(len(joined) == len(u) + gap + len(v))
    merged = tracks(joined)
    check(valid(merged, lower) and oracle(joined, lower))
    if use_sparse:
        check(all(sparse(s) for s in merged))


def block_inverse(w):
    return tuple((w[i + 1] & 1) + (w[i] & 2) + (w[i - 1] & 4) for i in range(1, len(w) - 1))


def warm():
    w = (1, 6, 4, 1)
    p = tracks(w)
    check(p == ({0, 3}, {1}, {1, 2}))
    check(tuple(letter(p, i) for i in range(4)) == w)
    check(move({-2, 1}, 3) == {1, 4})
    check(shear(p, 1) == ({1, 4}, {1}, {0, 1}))
    check(distances(p) == {1})
    for d in range(-9, 10):
        q = ({5 - d}, {5}, {5 + d})
        check(distances(q) == {d})
        check(distances(shear(q, 1)) == {d - 1})
        for lower in range(-2, 3):
            check(valid(q, lower) == (d < lower))
    for w, lower, legal in [((1, 2, 4), 1, False), ((7,), 0, False), ((7,), 1, True),
                            ((4, 2, 1), 1, True), ((1, 0, 2, 0, 4), 1, False),
                            ((1, 0, 0, 0, 4), 1, True), ((0, 0, 2, 0, 4), 1, True),
                            ((1, 0, 2, 0, 0), 1, True)]:
        check(oracle(w, lower) == legal)
    for s, output in [(set(), True), ({3}, True), ({3, 5}, False), ({3, 6}, True),
                      ({0, 3, 7}, False), ({0, 3, 8}, True), ({-30, 0, 2}, False)]:
        check(sparse(s) == output)
    check(block_inverse((4, 2, 1, 0)) == (7, 0))
    for n in range(1, 13):
        for m in range(1, 13):
            q = ({0}, {n}, {n + m})
            check(valid(q, 1) == (m != n))


def audit():
    warm()
    totals = [0, 0]
    states = 0
    for n in range(1, 5):
        for w in itertools.product(range(8), repeat=n):
            p = tracks(w)
            q = shear(p, 1)
            check(shear(q, -1) == p)
            check(distances(q) == {d - 1 for d in distances(p)})
            check(tuple(letter(p, i) for i in range(n)) == w)
            v = tuple(letter(q, i) for i in range(-1, n + 1))
            check(block_inverse(v) == w)
            for lower in (0, 1):
                a = oracle(w, lower)
                check(a == valid(p, lower))
                check(a == valid(q, lower - 1))
                totals[lower] += int(a)
            check(all(sparse(s) for s in p) == all(sparse(s) for s in q))
            states += 1
    joins = 0
    words = list(itertools.product(range(8), repeat=2))
    for lower, use_sparse in itertools.product((0, 1), repeat=2):
        good = [w for w in words if valid(tracks(w), lower)]
        if use_sparse:
            good = [w for w in good if all(sparse(s) for s in tracks(w))]
        for u, v in itertools.product(good, repeat=2):
            glue(u, v, lower, use_sparse)
            joins += 1
    check(states == 4680)
    print("words=%d legal_Y=%d legal_X=%d joins=%d" % (states, totals[0], totals[1], joins))


# Each edit hits a single executable source line, never a test expectation.
EDITS = [
    ("if s & 1)", "if s & 2)"),
    ("if s & 2)", "if s & 4)"),
    ("if s & 4)", "if s & 1)"),
    ("a = int(i in p[0])", "a = int(i in p[1])"),
    ("b = 2 * int", "b = 3 * int"),
    ("c = 4 * int", "c = 2 * int"),
    ("return a + b + c", "return a + b - c"),
    ("{i + k for i in s}", "{i - k for i in s}"),
    ("a = move(p[0], t)", "a = move(p[0], -t)"),
    ("b = set(p[1])", "b = set(p[2])"),
    ("c = move(p[2], -t)", "c = move(p[2], t)"),
    ("return a, b, c", "return c, b, a"),
    ("{i - a for i", "{a - i for i"),
    ("2 * i - a in p[2]", "2 * i + a in p[2]"),
    ("d < lower for d", "d <= lower for d"),
    ("range(len(w)):", "range(1, len(w)):"),
    ("range(lower, min", "range(lower + 1, min"),
    (" - 1 - i) + 1)", " - 1 - i))"),
    ("(w[i - d] & 1)", "(w[i - d] & 4)"),
    ("(w[i] & 2) and", "(w[i] & 1) and"),
    ("(w[i + d] & 4):", "(w[i + d] & 2):"),
    ("pts = sorted(s)", "pts = sorted(s, reverse=True)"),
    ("for i, a in enumerate(pts):", "for i, a in enumerate(pts[:-1], 1):"),
    ("range(i, len(pts)):", "range(i, len(pts) - 1):"),
    ("count = j - i + 1", "count = j - i"),
    ("span = pts[j] - a + 1", "span = pts[j] - a"),
    ("count * count > span", "count * count >= span"),
    ("u + (0,) * gap + v", "v + (0,) * gap + u"),
    ("(w[i + 1] & 1)", "(w[i - 1] & 1)"),
    ("+ (w[i] & 2) +", "+ (w[i] & 4) +"),
    ("(w[i - 1] & 4) for", "(w[i + 1] & 4) for"),
]


def mutations():
    src = Path(__file__).read_bytes().decode("ascii")
    core, tail = src.split("# Each edit", 1)
    kills = 0
    with tempfile.TemporaryDirectory() as tmp:
        for k, (old, new) in enumerate(EDITS):
            check(core.count(old) == 1 and old != new)
            changed = core.replace(old, new) + "# Each edit" + tail
            check(sum(a != b for a, b in zip(src.splitlines(), changed.splitlines())) == 1)
            path = os.path.join(tmp, "mutant_%02d.py" % k)
            with open(path, "wb") as fp:
                fp.write(changed.encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [path]
                run = subprocess.run(cmd, capture_output=True, check=False)
                check(run.returncode == 1 and run.stderr == b"")
            kills += 1
    print("physical_edits=%d normal_kills=%d optimized_kills=%d" % (kills, kills, kills))


def main():
    if sys.argv[1:] == ["--mutations"]:
        mutations()
    elif not sys.argv[1:]:
        audit()
    else:
        raise Failed()


if __name__ == "__main__":
    try:
        main()
    except Exception:
        raise SystemExit(1)

