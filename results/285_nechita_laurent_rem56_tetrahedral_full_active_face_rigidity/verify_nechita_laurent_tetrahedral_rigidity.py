"""Independent exact verifier for Nechita-Laurent 2612.36545v1 Rem. 5.6 tetrahedral rigidity."""
import collections
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def check_core():
    c = ((1, 1, 1, 1, 0, 0), (1, -1, 0, 0, 1, 1), (0, 0, 1, -1, 1, -1))
    h = ((1, 1, -1, -1, 0, 0), (1, -1, 0, 0, -1, -1), (0, 0, 1, -1, -1, 1))
    rows = collections.Counter()
    for e in itertools.product((-1, 1), repeat=6):
        a, b, z = [dot(e, v) for v in c]
        u, v, w = [dot(e, t) for t in h]
        if a * a + b * b + z * z == 20:
            row = (a * u - b * v + z * w, a * v - b * u, a * w + z * u, b * w - z * v)
            rows[tuple(2 * t for t in row)] += 1
    expected = set()
    for t_val, j, s_val in itertools.product((-8, 8), range(1, 4), (-16, 16)):
        vec = [t_val, 0, 0, 0]
        vec[j] = s_val
        expected.add(tuple(vec))
    require(set(rows) == expected and set(rows.values()) == {2}, "active_24_faces")
    for pt in itertools.product(range(-2, 3), repeat=4):
        got = max(dot(pt, r) for r in rows)
        want = 8 * abs(pt[0]) + 16 * max(abs(pt[1]), abs(pt[2]), abs(pt[3]))
        require(got == want, "exact_support")
    # Equirotated coordinate-plane family witness: squared norm = 10 + 2*sin(2*theta)
    ans = set()
    for mask in itertools.product(range(4), repeat=3):
        x, y = [0, 0, 0], [0, 0, 0]
        for (i, j), h0 in zip(((0, 1), (0, 2), (1, 2)), mask):
            if h0 % 2:
                x[j] += 2 - h0
                y[i] -= 2 - h0
            else:
                x[i] += 1 - h0
                y[j] += 1 - h0
        ans.add((dot(x, x) + dot(y, y), dot(x, x) - dot(y, y), 2 * dot(x, y)))
    require((10, 0, 2) in ans and (10, 0, -2) in ans, "rotation_family")
    return len(rows), sum(rows.values())


MUTANTS = [
    ("a * w + z * u", "2 * a * w + z * u"),
    ("b * w - z * v", "2 * b * w - z * v"),
    ("a * a + b * b + z * z == 20", "a * a + b * b + z * z == 16"),
    ("8 * abs(pt[0]) + 16 * max", "8 * abs(pt[0]) + 8 * max"),
    ("set(rows.values()) == {2}", "set(rows.values()) == {1}"),
    ("(10, 0, 2) in ans and (10, 0, -2) in ans", "(10, 0, 4) in ans and (10, 0, -4) in ans"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Nechita-Laurent Rem5.6 tetrahedral rigidity OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
