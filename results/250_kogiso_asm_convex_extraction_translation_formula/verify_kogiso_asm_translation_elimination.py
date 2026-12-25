"""Independent exact verifier for Kogiso 2612.38378v1 arbitrary-run translation-elimination formula."""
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


def walk_cost(runs, dirs):
    v = [0, 0, 0, 0]
    walk = [tuple(v)]
    signs = []
    for j, ((s, t), length) in enumerate(zip(dirs, runs)):
        d = 1 - 2 * (j % 2)
        for _ in range(length):
            v[s] -= d
            v[t] += d
            walk.append(tuple(v))
            signs.append(d)
    for i, j in itertools.combinations(range(len(walk)), 2):
        if len(set(signs[i:j])) < 2:
            continue
        delta = [(y - x) * k for x, y, k in zip(walk[i], walk[j], (-1, -1, 1, 1))]
        if min(delta) >= 0 or max(delta) <= 0:
            return None
    return -sum(min(p[h] for p in walk) for h in range(4))


def verify_core():
    dirs = list(itertools.product((0, 1), (2, 3)))

    def opt(runs):
        vals = [walk_cost(runs, d) for d in itertools.product(dirs, repeat=len(runs))]
        valid = [x for x in vals if x is not None]
        ck(len(valid) > 0, "At least one valid direction")
        return min(valid)

    for a, b, c in itertools.product(range(1, 4), repeat=3):
        want = max(a, b, c) if b > min(a, c) else a + c
        ck(opt((a, b, c)) == want, "Three-run closed form")
    ck(opt((2, 3, 3, 2)) == 3, "Four-run exhaustive k=3")
    four_dir = ((1, 2), (0, 2), (0, 3), (1, 3))
    for k in range(2, 7):
        ck(walk_cost((k - 1, k, k, k - 1), four_dir) == k, "Four-run family k")
    return 27, 5


def mutations():
    return [
        ("1 - 2 * (j % 2)", "1 + 2 * (j % 2)"),
        ("-sum(min(p[h]", "sum(min(p[h]"),
        ("(-1, -1, 1, 1)", "(-1, 1, 1, 1)"),
        ("b > min(a, c) else a + c", "b >= min(a, c) else a + c"),
        ("((1, 2), (0, 2), (0, 3), (1, 3))", "((1, 2), (0, 2), (0, 2), (1, 3))"),
        ("len(set(signs[i:j])) < 2", "len(set(signs[i:j])) < 3"),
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
    print("Kogiso ASM translation-elimination 3run_4run:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
