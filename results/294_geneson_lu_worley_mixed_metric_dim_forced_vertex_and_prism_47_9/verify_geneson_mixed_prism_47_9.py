"""Independent exact verifier for Geneson-Lu-Worley 2612.35538v1 forced-vertex & prism 47 over 9 bound."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def mixed_bad_counts(n, edges):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    sig = []
    for s in range(n):
        dist, level = {s: 0}, {s}
        while level:
            nxt = set.union(*(adj[x] for x in level)) - set(dist)
            d_val = dist[next(iter(level))] + 1
            for z in nxt:
                dist[z] = d_val
            level = nxt
        sig.append(tuple(dist[i] for i in range(n)) + tuple(min(dist[x], dist[y]) for x, y in edges))
    bad = []
    for k in range(n + 1):
        hits = 0
        for w in itertools.combinations(range(n), k):
            cols = {tuple(sig[s][i] for s in w) for i in range(n + len(edges))}
            hits += len(cols) < n + len(edges)
        bad.append(hits)
    return bad


def check_core():
    # Exact cycle with-replacement expectation & bad-set counts for C_4..C_9
    for n in range(4, 10):
        bad = mixed_bad_counts(n, [(x, (x + 1) % n) for x in range(n)])
        exp_val = sum(Q(n * bad[k], (n - k) * math.comb(n, k)) for k in range(n))
        h = divmod(n, 2)[0]
        closed = 5 + Q(1, h * (h + 1)) if n % 2 else 5 + Q(1, h - 1) - Q(1, n - 1) - Q(4, h + 1)
        require(exp_val == closed, "cycle_with_repl")
        if n >= 6:
            require(exp_val < n, "forced_vertex_beats_cycle")
        for k in range(3, n + 1):
            require(bad[k] == n * math.comb(divmod(n - 1, 2)[0], k - 1), "cycle_bad_k")

    # 3-cube Q_3 = C_4 box K_2 has 48 bad triples out of 56
    cube = [(i, j) for i, j in itertools.combinations(range(8), 2) if (i ^ j) in (1, 2, 4)]
    require(mixed_bad_counts(8, cube)[3] == 48, "q3_bad3")

    # Exact closed-form Fatou series sum for even prisms C_{2r} box K_2: 3 + 1 over 2 + 2 - 5 over 18 = 47 over 9
    # sum_{k>=3} 2^(1-k) = 1 over 2; sum_{k>=3} k*2^(1-k) = 2; sum_{k>=3} k*4^(1-k) = 5 over 18
    s1 = Q(1, 2)
    s2 = Q(2, 1)
    s3 = Q(16, 9) - Q(3, 2)
    liminf_lb = Q(3, 1) + s1 + s2 - s3
    require(s3 == Q(5, 18) and liminf_lb == Q(47, 9) and liminf_lb > 5, "prism_47_9")
    return 6, liminf_lb


MUTANTS = [
    ("min(dist[x], dist[y])", "max(dist[x], dist[y])"),
    ("Q(n * bad[k], (n - k) * math.comb(n, k))", "Q(bad[k], math.comb(n, k))"),
    ("mixed_bad_counts(8, cube)[3] == 48", "mixed_bad_counts(8, cube)[3] == 47"),
    ("Q(16, 9) - Q(3, 2)", "Q(16, 9) - Q(1, 2)"),
    ("liminf_lb == Q(47, 9)", "liminf_lb == Q(45, 9)"),
    ("divmod(n - 1, 2)[0]", "divmod(n, 2)[0]"),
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
    print("Geneson-Lu-Worley prism 47 over 9 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
