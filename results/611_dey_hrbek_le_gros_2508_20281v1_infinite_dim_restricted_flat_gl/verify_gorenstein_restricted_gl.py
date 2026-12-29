import sys
import itertools
import os
import subprocess
import tempfile
from pathlib import Path


def need(ok, label):
    if not ok:
        raise ValueError(label)


# Basis order for the tensor algebra: (i,j) with i,j in {0,1,2}, index 3*i+j.
# Each entry is the bit-vector of the product of two basis monomials.
TABLE = {
    (0, 0): 1,  # product entry
    (0, 1): 2,  # product entry
    (0, 2): 4,  # product entry
    (0, 3): 8,  # product entry
    (0, 4): 16,  # product entry
    (0, 5): 32,  # product entry
    (0, 6): 64,  # product entry
    (0, 7): 128,  # product entry
    (0, 8): 256,  # product entry
    (1, 1): 0,  # product entry
    (1, 2): 0,  # product entry
    (1, 3): 16,  # product entry
    (1, 4): 0,  # product entry
    (1, 5): 0,  # product entry
    (1, 6): 128,  # product entry
    (1, 7): 0,  # product entry
    (1, 8): 0,  # product entry
    (2, 2): 0,  # product entry
    (2, 3): 32,  # product entry
    (2, 4): 0,  # product entry
    (2, 5): 0,  # product entry
    (2, 6): 256,  # product entry
    (2, 7): 0,  # product entry
    (2, 8): 0,  # product entry
    (3, 3): 0,  # product entry
    (3, 4): 0,  # product entry
    (3, 5): 0,  # product entry
    (3, 6): 0,  # product entry
    (3, 7): 0,  # product entry
    (3, 8): 0,  # product entry
    (4, 4): 0,  # product entry
    (4, 5): 0,  # product entry
    (4, 6): 0,  # product entry
    (4, 7): 0,  # product entry
    (4, 8): 0,  # product entry
    (5, 5): 0,  # product entry
    (5, 6): 0,  # product entry
    (5, 7): 0,  # product entry
    (5, 8): 0,  # product entry
    (6, 6): 0,  # product entry
    (6, 7): 0,  # product entry
    (6, 8): 0,  # product entry
    (7, 7): 0,  # product entry
    (7, 8): 0,  # product entry
    (8, 8): 0,  # product entry
}


def pair(i, j):
    return TABLE[min(i, j), max(i, j)]


def mul(a, b):
    value = 0
    for i in range(9):
        if (a >> i) & 1:
            for j in range(9):
                if (b >> j) & 1:
                    value ^= pair(i, j)
    return value


def rank(cols):
    pivots = {}
    for v in cols:
        while v:
            i = v.bit_length() - 1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def weight(x):
    return bin(x).count("1")


def tensor():
    # Independent quotient-monomial oracle: four exponent vectors are bits.
    masks = [0, 4, 8, 1, 5, 9, 2, 6, 10]
    for i, a in enumerate(masks):
        for j, b in enumerate(masks):
            m = a | b
            bad = bool((a & b) or (m & 3) == 3 or (m & 12) == 12)
            expect = 0 if bad else 1 << masks.index(m)
            need(pair(i, j) == expect, "structure constants")
    radical = range(0, 512, 2)
    generators = [2, 4, 8, 64]
    socle = [a for a in range(512) if all(mul(a, g) == 0 for g in generators)]
    square = [mul(1 << i, 1 << j) for i in range(1, 9) for j in range(1, 9)]
    need(len(socle) == 16 and rank(socle) == 4, "socle")
    need(rank(square) == 4, "Hilbert middle")
    need(all(mul(z, g) == 0 for z in square for g in generators), "radical cubed")
    need(all(mul(v, v) == 0 for v in radical), "nilradical")
    need(all(mul(v, v) == 1 for v in range(1, 512, 2)), "units")
    # Normalized bar differential on positive monomials, coefficients in the residue field.
    def bar(n):
        target = {z: i for i, z in enumerate(itertools.product(range(1, 9), repeat=n-1))}
        for z in itertools.product(range(1, 9), repeat=n):
            col = 0
            for t in range(n-1):
                v = pair(z[t], z[t+1])
                if v:
                    key = z[:t] + (v.bit_length()-1,) + z[t+2:]
                    col ^= 1 << target[key]
            yield col
    ranks = [0] + [rank(bar(n)) for n in range(1, 5)]
    betti = [8**n-ranks[n]-ranks[n+1] for n in range(4)]
    need(betti == [(n+1) * 2**n for n in range(4)], "Tor tensor rank")
    return ranks, betti


def strand(alpha, h, ideal):
    # Monomial multidegree strand of K(x_1,...,x_h;S) plus the killed socle summand.
    # The extra basis symbol epsilon has multidegree zero; x_i*epsilon=0.
    d = len(alpha)
    def nodes(j):
        ans = []
        for subset in itertools.combinations(range(h), j):
            beta = tuple(alpha[i] - int(i in subset) for i in range(d))
            if min(beta) >= 0:
                ans.append((subset, False))
                if ideal and not any(beta):
                    ans.append((subset, True))
        return ans
    sets = [nodes(j) for j in range(h+1)]
    diffs = [0]
    for j in range(1, h+1):
        pos = {e: i for i, e in enumerate(sets[j-1])}
        cols = []
        for subset, eps in sets[j]:
            v = 0
            if not eps:
                for i in range(j):
                    v ^= 1 << pos[(subset[:i] + subset[i+1:], False)]
            cols.append(v)
        diffs.append(rank(cols))
    diffs.append(0)
    for j in range(h+1):
        ordinary = int(j == 0 and not any(alpha[:h]))
        torsion = int(ideal and not any(alpha[h:]) and max(alpha[:h], default=0) <= 1 and sum(alpha) == j)
        need(len(sets[j])-diffs[j]-diffs[j+1] == ordinary + torsion, "Koszul strand")
    return len(sets)


def checks():
    ranks, betti = tensor()
    count = 0
    for h in range(5):
        for alpha in itertools.product(range(3), repeat=4):
            for ideal in (False, True):
                count += strand(alpha, h, ideal)
    print("tensor: length=9 radical_layers=1,4,4 socle=4 primes=1")
    print("bar ranks=" + str(ranks) + "; Tor dimensions=" + str(betti))
    print("Koszul homology dimensions checked=" + str(count))


def mutations():
    src = Path(__file__).read_bytes()
    lines = src.splitlines(keepends=True)
    sites = [i for i, line in enumerate(lines) if b"# product entry" in line and line.startswith(b"    (")]
    need(len(sites) == 45, "site inventory")
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "mutant.py")
        for i in sites:
            old = lines[i]
            before, _, rest = old.partition(b": ")
            n, sep, after = rest.partition(b",")
            replacement = before + b": " + str(int(n) ^ 1).encode() + sep + after
            body = b"".join(lines[:i] + [replacement] + lines[i+1:])
            need(sum(x != y for x, y in zip(src.splitlines(), body.splitlines())) == 1, "physical change")
            with open(p, "wb") as f:
                f.write(body)
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [p]
            r = subprocess.run(args, capture_output=True, check=False)
            need((r.returncode, r.stdout, r.stderr) == (1, b"REJECT: structure constants\n", b""), "mutation")
    print("single-line structure-constant mutations: rejected=45 survivors=0")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    need(sys.version_info >= (3, 9), "Python 3.9 minimum")
    if len(sys.argv) == 1:
        checks()
    elif sys.argv[1:] == ["--mutate"]:
        mutations()
    else:
        raise ValueError("options")


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        print("REJECT: " + str(exc))
        sys.exit(1)
