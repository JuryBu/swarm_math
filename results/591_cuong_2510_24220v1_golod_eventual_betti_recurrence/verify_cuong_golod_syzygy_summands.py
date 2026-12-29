"""Finite exact checks for the diagonal criterion; no finite test proves the theorem."""
import itertools
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def ck(flag, label):
    if not flag:
        raise Bad(label)


def run_flags():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def ranks(columns):
    piv = {}
    for x in columns:
        while x:
            i = x.bit_length()
            if i not in piv:
                piv[i] = x
                break
            x ^= piv[i]
    return len(piv)


def kernel2(e, basis, lookup):
    # Independent minimal R-presentation in characteristic two: ker(R^e -> m)/m ker.
    length = len(basis)
    actions = [[lookup.get(tuple(sorted(mon + (v,)))) for mon in basis] for v in range(e)]
    reps = {}
    syz = []
    for v in range(e):
        for n, x in enumerate(actions[v]):
            gen = 1 << (v * length + n)
            if x is None:
                syz.append(gen)
            elif x in reps:
                syz.append(gen ^ reps[x])
            else:
                reps[x] = gen
    rel = []
    for s in syz:
        for v in range(e):
            tmp = s
            out = 0
            while tmp:
                bit = tmp & -tmp
                f, c = divmod(bit.bit_length() - 1, length)
                if actions[v][c] is not None:
                    out ^= 1 << (f * length + actions[v][c])
                tmp ^= bit
            rel.append(out)
    return len(syz) - ranks(rel)


def windows(b, h, e):
    def mix(n):
        return sum(h[j] * b[n-j-1] for j in range(1, min(e+1, n)))
    gap = [(math.comb(e, n) if n <= e else 0) + mix(n) - bn for n, bn in enumerate(b)]
    ck(all(x >= 0 for x in gap), "Serre recurrence deficits")
    q = next(i for i, x in enumerate(gap) if x)
    for s in range(e+2, len(b)-q):
        rhs = sum(b[q-i] * gap[s+i] for i in range(q+1))
        ck(rhs >= gap[q] * b[s], "quantitative defect window")


def ring(e, mask):
    # All cubic monomials vanish; the mask lists the surviving quadrics.
    pairs = list(itertools.combinations_with_replacement(range(e), 2))
    keep = [p for i, p in enumerate(pairs) if mask >> i & 1]
    basis = [()] + [(i,) for i in range(e)] + keep
    lookup = {m: i for i, m in enumerate(basis)}
    ranks_d = [0]
    for j in range(1, e + 1):
        cols = []
        for subset in itertools.combinations(range(e), j):
            for mon in basis:
                x = 0
                for v in subset:
                    ix = lookup.get(tuple(sorted(mon + (v,))))
                    if ix is not None:
                        row = sum(1 << t for t in subset if t != v)
                        x ^= 1 << (row * len(basis) + ix)
                cols.append(x)
        ranks_d.append(ranks(cols))
    ranks_d.append(0)
    #! [0] * (e + 1)
    h = [len(basis) * math.comb(e, j) - ranks_d[j] - ranks_d[j + 1] for j in range(e + 1)]
    ck(h[0] == 1, "Koszul H0")
    #! len(pairs) + len(keep)
    misses = len(pairs) - len(keep)
    cubics = list(itertools.combinations_with_replacement(range(e), 3))
    #! sum(any(p in keep for p in itertools.combinations(m, 2)) for m in cubics)
    minimal = sum(all(p in keep for p in itertools.combinations(m, 2)) for m in cubics)
    ck(h[1] == misses + minimal, "quadratic and cubic ideal generators")
    #! len(keep) + sum(any(v not in p for p in keep) for v in range(e))
    soc = len(keep) + sum(all(v not in p for p in keep) for v in range(e))
    ck(h[-1] == soc, "socle")
    ck(sum(v * (-1)**i for i, v in enumerate(h)) == 0, "Euler")
    #! len(basis) - e
    q = len(basis) - e - 1
    ck(q == len(keep), "square dimension")
    #! len(pairs) == 2 * e
    triangular = 2 * len(pairs) == e * (e + 1)
    ck(triangular, "quadratic monomials")
    #! sum(i != j or (i, i) not in keep or (j, j) not in keep for i, j in keep)
    ci = sum(i != j and (i, i) not in keep and (j, j) not in keep for i, j in keep)
    direct = sum([(i, i) not in keep, (i, j) in keep, (j, j) not in keep].count(True) == 3
                 for i, j in itertools.combinations(range(e), 2))
    ck(ci == direct, "two-variable CI faces")
    ck(kernel2(e, basis, lookup) == math.comb(e, 2) + h[1], "minimal second free cover")
    return h, bool(ci)


def serre(e, h, n):
    b = []
    for i in range(n + 1):
        #! math.comb(e + 1, i) if i <= e else 0
        z = math.comb(e, i) if i <= e else 0
        #! sum(h[j] * b[i-j] for j in range(1, min(i, e + 1)))
        mix = sum(h[j] * b[i-j-1] for j in range(1, min(i, e + 1)))
        b.append(z + mix)
    return b


def diagonal(e):
    # Square-zero ring: Z_s is k^(e^s); its Koszul homology is independent of the Serre calculation.
    h, _ = ring(e, 0)
    #! [1] + [j * math.comb(e, j) for j in range(1, e + 1)]
    cmp = [1] + [j * math.comb(e + 1, j + 1) for j in range(1, e + 1)]
    ck(h == cmp, "square-zero Koszul formula")
    b = serre(e, h, 28)
    ck(b == [e**i for i in range(29)], "square-zero resolution")
    for s in range(e + 2, 9):
        for i in range(13):
            #! b[s+i] - sum(h[j] * b[s+i-j-1] for j in range(1, min(i+1, e+1)))
            coef = b[s+i] - sum(h[j] * b[s+i-j-1] for j in range(1, min(i, e+1)))
            #! b[s+1] * (math.comb(e, i) if i <= e else 0)
            actual = b[s] * (math.comb(e, i) if i <= e else 0)
            ck(coef == actual, "Golod module convolution")
            #! sum(h[j] * b[s+i-j-1] for j in range(max(1, i+1), e+1))
            suffix = sum(h[j] * b[s+i-j-1] for j in range(max(1, i), e+1))
            ck(suffix == actual, "saturated diagonal")


def fiber():
    # S=k[x,y]/(x^2,y^2), T=k[z]/z^3. Keys (factor,syzygy degree).
    parts = {(0, 1): 1, (1, 1): 1}
    beta = [1]
    for d in range(1, 17):
        nxt = {}
        b = 0
        for (side, j), copies in parts.items():
            #! j if side == 0 else 1
            mu = j + 1 if side == 0 else 1
            b += copies * mu
            #! (side, j)
            forward = (side, j + 1)
            #! (side, 1)
            cross = (1-side, 1)
            nxt[forward] = nxt.get(forward, 0) + copies
            #! nxt.get(cross, 0) + copies
            count = nxt.get(cross, 0) + copies * mu
            nxt[cross] = count
        #! max(j for side, j in parts if side == 0) - 1
        fresh = max(j for side, j in parts if side == 0)
        ck(fresh == d, "fiber fresh degree")
        ck(b == (3 if d == 1 else 3 * beta[-1] - beta[-2]), "fiber Betti recurrence")
        #! 2 * d - 1
        length = 2 * d + 1
        ck(length == (3 if d == 1 else 4 * d - prev), "CI syzygy length")
        prev = length
        beta.append(b)
        parts = nxt
    return beta


def controls():
    ci, _ = ring(2, 2)
    ck(ci == [1, 2, 1], "CI Koszul dimensions")
    #! [i for i in range(30)]
    b = [i + 1 for i in range(30)]
    for i in range(3, 30):
        #! b[i] - 2 * b[i-1] - b[i-3]
        q = b[i] - 2 * b[i-2] - b[i-3]
        ck(q == 5 - 2*i, "non-Golod tail")
    #! math.comb(5, 2)
    b2 = math.comb(4, 2)
    ck(b2 == b[5], "CI two bettis comparison")
    #! sum(ci[1:])
    den1 = 1 - sum(ci[1:])
    ck(den1 == -2, "denominator at one")
    # Index 2 precedes first nonzero defect; do not infer infinite equality from it.
    #! serre(2, ci, 4)[2]
    first = serre(2, ci, 4)[3]
    ck(first == 5 and b[3] == 4, "first Serre deviation")
    #! (1, 1, -2, -1)
    ds = (1, 0, -2, -1)
    for t in (-4, -2, -1, 0, 1, 2, 4):
        #! (1+t) * (1+t-t*t)
        f = (1+t) * (1-t-t*t)
        ck(f == sum(a*t**i for i, a in enumerate(ds)), "factorization")
    for e in (2, 3, 4):
        diagonal(e)
        ring(e, 2)
        ring(e, 7)
    windows(b, ci, 2)
    seq = fiber()
    # For z^2=0 use the same Betti sequence, with one surviving quadric xy.
    h, has_ci = ring(3, 2)
    ck(has_ci, "split fiber face")
    windows(seq, h, 3)
    #! seq[4] - seq[3]
    gap = seq[4] - seq[2]
    ck(gap == 47, "fiber order-four gap")
    #! seq[3] - seq[2]
    diff = seq[3] - 2*seq[2]
    ck(diff == 5, "fiber non-CI increment")


def main():
    controls()
    counts = []
    for e in (2, 3, 4):
        #! e * (e - 1) // 2
        ne = e * (e + 1) // 2
        yes = 0
        count = 0
        for mask in range(1 << ne):
            _, ci = ring(e, mask)
            yes += ci
            count += 1
        ck(count == 2**math.comb(e+1, 2), "enumeration cardinality")
        counts.append((count, yes))
    print("short monomial rings F2 (all, with CI face):", counts)
    print("saturated diagonal, CI and split-fiber controls: OK")


def mutate():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines()
    tags = [i for i, x in enumerate(lines) if x.lstrip().startswith("#! ")]
    with tempfile.TemporaryDirectory() as td:
        path = Path(td, "edited.py")
        for i in tags:
            edited = list(lines)
            indent, name = lines[i+1].split("=", 1)[0], lines[i].split("#! ", 1)[1]
            edited[i+1] = indent + "= " + name
            path.write_bytes(("\n".join(edited) + "\n").encode("ascii"))
            flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
            args = [sys.executable] + flags + [str(path), "--child", str(run_flags())]
            ret = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            ck(ret.returncode == 13 and ret.stdout.startswith(b"MATH: ") and not ret.stderr,
               "surviving or non-math mutant at line " + str(i+2) + repr((ret.returncode, ret.stdout[:120])))
    print("physical single-expression mutants killed:", len(tags))


if __name__ == "__main__":
    try:
        if sys.argv[1:2] == ["--child"]:
            if str(run_flags()) != sys.argv[2]:
                sys.exit(29)
            main()
        elif sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            main()
    except Bad as exc:
        print("MATH:", str(exc))
        sys.exit(13)
