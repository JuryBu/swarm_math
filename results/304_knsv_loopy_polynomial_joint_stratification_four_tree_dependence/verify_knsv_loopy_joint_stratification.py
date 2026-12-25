"""Independent exact verifier for KNSV loopy polynomial joint stratification and four-tree dependence."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def loopy_poly(loops, edges):
    if not edges:
        return Counter({(0, tuple(sorted(loops))): 1})
    x, y = edges[0]
    after = loopy_poly(loops, edges[1:])
    out = Counter({(k + 1, s): w for (k, s), w in after.items()})
    lab = [x if i == y else i - int(i > y) for i in range(len(loops))]
    ls = [v for i, v in enumerate(loops) if i != y]
    ls[x] += loops[y] + 1
    es = []
    for a, b in edges[1:]:
        u, v = sorted((lab[a], lab[b]))
        if u == v:
            ls[u] += 1
        else:
            es.append((u, v))
    out.update(loopy_poly(ls, es))
    return out


def q_int(d, t):
    return sum(pow(t, k) for k in range(d + 1))


def scaled_deriv(poly, n, js, t):
    z = Fraction(1, 1 - t)
    tot = Fraction(0)
    for (w, s), coeff in poly.items():
        v = list(s)
        c = coeff
        for j in js:
            c *= v.count(j)
            if j not in v:
                break
            v.remove(j)
        if c:
            tot += c * pow(t, w) * pow(z, len(v))
    return tot * pow(1 - t, n - len(js))


def check_core():
    samples = [
        ([2, 3, 4], [(0, 1), (0, 1), (0, 2)]),
        ([0, 0, 0, 1, 2], [(0, 1), (0, 2), (1, 2), (0, 3), (1, 4)]),
        ([0, 0, 0, 0], [(0, 1), (1, 2), (2, 3)]),
        ([0, 1], [(0, 1)]),
    ]
    for loops, edges in samples:
        n = len(loops)
        p = loopy_poly(loops, edges)
        ds = [sum(v in e for e in edges) for v in range(n)]
        for t in (2, 3, -1):
            require(scaled_deriv(p, n, [], t) == 1, "unif_eval")
            # Cross-check PR 8244 total-degree specialization x_j = [2j+1]_t
            tot_spec = sum(w * pow(t, k) * math.prod(q_int(2 * v, t) for v in end) for (k, end), w in p.items())
            require(tot_spec == math.prod(q_int(d + 2 * j, t) for d, j in zip(ds, loops)), "tot_deg")

            def direct(j):
                return sum(pow(t, d) for d, k in zip(ds, loops) if k == j)

            for j in range(min(loops), 2 * min(loops) + 1):
                require(scaled_deriv(p, n, [j], t) == direct(j), "low_loop_iso")
            if len(set(edges)) != len(edges):
                continue
            d0 = direct(0)
            d02 = sum(pow(t * t, d) for d, k in zip(ds, loops) if k == 0)
            pair = scaled_deriv(p, n, [0, 0], t) - d0 * d0 + d02
            h00 = Fraction(t, 2 * (1 - t)) * pair
            d1 = scaled_deriv(p, n, [1], t) - Fraction(1 - t, t * t) * h00
            require(d1 == direct(1), "d1_recover")
            e01_edge = sum(pow(t, ds[a] + ds[b] - 2) for a, b in edges if {loops[a], loops[b]} == {0, 1})
            triples = 0
            z_verts = [i for i, v in enumerate(loops) if v == 0]
            for ids in itertools.combinations(z_verts, 3):
                ec = sum(a in ids and b in ids for a, b in edges)
                if ec >= 2:
                    triples += (ec - 1) * pow(t, sum(ds[i] for i in ids) - 2 - ec)
            want_e2 = direct(2) + (1 - t) * e01_edge + pow(1 - t, 2) * triples
            require(scaled_deriv(p, n, [2], t) == want_e2, "e2_id")
            zz = sum(
                pow(t, ds[a] + ds[b] + ds[k] - 2 - sum(k in e and (a in e or b in e) for e in edges))
                for a, b in edges for k in range(n)
                if k not in (a, b) and loops[a] == 0 and loops[b] == 0 and loops[k] == 0
            )
            require(scaled_deriv(p, n, [0, 1], t) == d0 * d1 + (1 - t) * t * e01_edge + (1 - t) * zz, "e01_id")

    # Four-tree exact linear dependence for n = 6 and n = 7
    moms = []
    for n in (6, 7):
        star = [(0, j) for j in range(1, n)]
        broom = star[:-1] + [(1, n - 1)]
        comb = Counter()
        m2 = 0
        for w, es, two in ((1, star, (0, 1)), (-1, broom, (0, 2)), (-1, broom, (1, 2)), (1, broom, (2, n - 1))):
            val = loopy_poly([int(i in two) for i in range(n)], es)
            for key, coef in val.items():
                comb[key] += w * coef
            m2 += w * sum(pow(sum(i in e for e in es), 2) for i in two)
        require(not any(comb.values()) and m2 == 2 * n - 6, "four_tree_dep")
        moms.append(m2)
    return len(samples), tuple(moms)


MUTANTS = [
    ("ls[x] += loops[y] + 1", "ls[x] += loops[y] + 2"),
    ("(ec - 1) * pow(t,", "1 * pow(t,"),
    ("(1 - t) * t * e01_edge + (1 - t) * zz", "(1 - t) * e01_edge + (1 - t) * zz"),
    ("Fraction(t, 2 * (1 - t)) * pair", "Fraction(1, 2 * (1 - t)) * pair"),
    ("m2 == 2 * n - 6", "m2 == 2 * n - 4"),
    ("q_int(d + 2 * j, t)", "q_int(d + j, t)"),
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
    print("KNSV loopy joint stratification and 4-tree OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
