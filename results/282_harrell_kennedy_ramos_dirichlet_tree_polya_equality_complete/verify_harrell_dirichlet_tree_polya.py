"""Independent exact verifier for Harrell-Kennedy-Ramos 2603.26172v1 Open Problem 1.12(3)."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def dtn_count(ns):
    visible = set()
    total = 0
    for n in ns:
        poles = {Q(2 * j, n) for j in range(1, n + 1) if 2 * j <= n}
        total += len(poles)
        visible.update(poles)
    return total + int(Q(1) not in visible)


def tree_inertia(ns):
    adj = {0: set()}
    for n in ns:
        prev = 0
        for _ in range(n - 1):
            nxt = len(adj)
            adj[nxt] = {prev}
            adj[prev].add(nxt)
            prev = nxt
    total = len(adj)
    while any(adj.values()):
        u = next(u for u, vv in adj.items() if len(vv) == 1)
        v = next(iter(adj[u]))
        for j in list(adj[v]):
            adj[j].remove(v)
        del adj[u], adj[v]
        total -= 1
    return total


def check_core():
    tested = 0
    for deg in (3, 4):
        for ns in itertools.product(range(1, 8), repeat=deg):
            c_dtn = dtn_count(ns)
            c_ind = tree_inertia(ns)
            require(c_dtn == c_ind, "inertia_match")
            if sum(ns) % 2 == 0:
                k = divmod(sum(ns), 2)[0]
                require((c_dtn >= k) == all(n % 2 == 0 for n in ns), "equality_iff")
            tested += 1
    for x, y in itertools.product(range(-5, 6), repeat=2):
        if x + y > 0:
            lhs = Q(x + y) - Q(x * y - 1, x + y)
            require(lhs == Q(x * x + x * y + y * y + 1, x + y) and lhs > 0, "cot_id")
    require(dtn_count((2, 2, 2)) == 3 and dtn_count((1, 1, 2)) == 1, "resonant_cases")
    return tested


MUTANTS = [
    ("if 2 * j <= n", "if 2 * j < n"),
    ("int(Q(1) not in visible)", "int(Q(1) in visible)"),
    ("Q(x * x + x * y + y * y + 1, x + y)", "Q(x * x - x * y + y * y + 1, x + y)"),
    ("total -= 1", "total -= 2"),
    ("dtn_count((2, 2, 2)) == 3", "dtn_count((2, 2, 2)) == 2"),
    ("all(n % 2 == 0 for n in ns)", "any(n % 2 == 0 for n in ns)"),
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
    print("Harrell Dirichlet tree Polya iff OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
