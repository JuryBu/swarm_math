"""Independent exact verifier for Crawford-Dawkins-Heath-Henderschedt-Schwieder 2612.40025v1 Conj 2.2."""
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


def wild(i, j):
    u, v = i % 5, j % 5
    if i < 5 <= j:
        return 0 if u == v else 3
    return 1 if (u - v) % 5 in (1, 4) else 2


def verify_core():
    edges = [wild(a, b) for a, b in itertools.combinations(range(10), 2)]
    ck([edges.count(c) for c in range(4)] == [5, 10, 10, 20], "Color counts")
    for a, b, c in itertools.combinations(range(10), 3):
        colors = {wild(a, b), wild(a, c), wild(b, c)} - {0}
        ck(len(colors) >= 2, "Triangle free in every color + wild")
    # First-difference k-coloring on {0,1}^k proves R_k > 2^k.
    for k in range(1, 6):
        n = 1 << k
        for a, b, c in itertools.combinations(range(n), 3):
            c1 = (a ^ b).bit_length()
            c2 = (b ^ c).bit_length()
            c3 = (a ^ c).bit_length()
            ck(not (c1 == c2 == c3), "Hypercube K3-free")
    # General (t-1)-part interleaved cross-part matching check for t=4 (3 parts of size 3).
    t_parts = 3
    m_size = 3
    order = [(r, p) for r in range(m_size) for p in range(t_parts)]
    wild_pairs = [(order[2 * idx], order[2 * idx + 1]) for idx in range(divmod(len(order), 2)[0])]
    ck(all(u[1] != v[1] for u, v in wild_pairs) and len(wild_pairs) == 4, "Cross-part matching")
    return len(edges), len(wild_pairs)


def mutations():
    return [
        ("u == v else 3", "u != v else 3"),
        ("in (1, 4) else 2", "in (1, 3) else 2"),
        ("if i < 5 <= j:", "if i < 4 <= j:"),
        ("len(colors) >= 2", "len(colors) >= 3"),
        ("not (c1 == c2 == c3)", "c1 == c2 == c3"),
        ("u[1] != v[1]", "u[1] == v[1]"),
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
    ecnt, mcnt = verify_core()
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
    print("Crawford wild-matching K3 edges:", ecnt, "t=4 matching:", mcnt, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
