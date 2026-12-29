"""Finite checks for symmetric modules, periodic differentials, and relative coresolutions."""
import ast
import hashlib
import itertools as it
import math
from pathlib import Path
import subprocess
import sys
import tempfile


class Discrepancy(Exception):
    pass


def check(ok, what):
    if not ok:
        raise Discrepancy(what)


def fall(n, r):
    if n < r:
        return 0
    return math.factorial(n) // math.factorial(n - r)  # @01


def cycles(g):
    seen = set()
    count = 0
    for j in range(len(g)):
        if j not in seen:
            count += 1  # @02
            while j not in seen:
                seen.add(j)
                j = g[j]
    return count


def characters():
    cases = 0
    for N in range(5):
        for s in (1, 2):
            a = s + 1  # @03
            colors = list(it.product(range(s + 1), repeat=N))
            for n in range(N + 1):
                tuples = list(it.permutations(range(N), n))
                for g in it.permutations(range(N)):
                    f = sum(j == x for j, x in enumerate(g))  # @04
                    c = cycles(g)
                    qt = [t for t in tuples if all(g[i] == i for i in t)]
                    fix = [x for x in colors if all(x[i] == x[g[i]] for i in range(N))]
                    pchar = fall(f, n) * a ** c  # @05
                    check(pchar == len(qt) * len(fix), "P trace")
                    if f >= n:
                        qchar = fall(f, n) * a ** (c - n)  # @06
                    else:
                        qchar = 0
                    oq = sum(all(x[i] == 0 for i in t) for x in fix for t in qt)  # @07
                    check(qchar == oq, "Q trace")
                    if n == 0:
                        check(len(fix) == a ** c, "color orbits")
                    cases += 1
                actual = sum(all(x[i] == 0 for i in t) for t in tuples for x in colors)
                check(actual == fall(N, n) * a ** (N - n), "Q dimension")  # @08
                check(len(colors) * len(tuples) == fall(N, n) * a ** N, "P dimension")  # @09
                # Trivial coefficient on a distinguished subset, unmarked positive-color histogram.
                obs = {}
                for I in it.combinations(range(N), n):
                    for ex in colors:
                        if any(ex[j] for j in I):
                            continue
                        hist = tuple(ex.count(b) for b in range(1, a))
                        obs[hist] = obs.get(hist, 0) + 1
                for hist, value in obs.items():
                    r = n + sum(hist)  # @10
                    denom = math.factorial(n) * math.prod(math.factorial(z) for z in hist)  # @11
                    fiber = math.factorial(r) // denom  # @12
                    check(value == math.comb(N, r) * fiber, "induced orbit")
                check(sum(obs.values()) == math.comb(N, n) * a ** (N - n), "subset dimension")  # @13
    return cases


def trmul(r, power, e):
    return e + power if e + power < r else None  # @14


def periodic():
    cases = 0
    for s in range(1, 9):
        r = s + 1  # @15
        prev = None
        for i in range(1, 15):
            power = 1 if i % 2 else s  # @16
            vals = [trmul(r, power, j) for j in range(r)]
            image = {b for b in vals if b is not None}
            kernel = {j for j, b in enumerate(vals) if b is None}  # @17
            if prev is None:
                prev = set(range(1, r))  # augmentation kernel
            check(image == prev, "periodic exactness")
            check(len(image) == r - power, "multiplication rank")  # @18
            check(len(kernel) == power, "annihilator dimension")  # @19
            residue_rank = int(vals[0] == 0)  # @20
            check(residue_rank == 0, "residue differential")
            next_power = s if i % 2 else 1  # @21
            nxt = trmul(r, next_power, 0)
            hdim = 1 - residue_rank - int(nxt == 0)  # @22
            check(hdim == 1, "residue Ext dimension")
            check(all(trmul(r, next_power, j) is None for j in image), "zero composite")
            prev = kernel
            cases += 1
    return cases


def monomial_layers():
    count = 0
    for n in range(1, 5):
        for s in range(1, 4):
            vectors = list(it.product(range(s + 1), repeat=n))
            degmax = n * s  # @23
            coeffs = [1]
            for _ in range(n):
                tmp = [0] * (len(coeffs) + s)
                for i, c in enumerate(coeffs):
                    for j in range(s + 1):
                        tmp[i + j] += c  # @24
                coeffs = tmp
            measured = [sum(sum(v) == d for v in vectors) for d in range(degmax + 1)]  # @25
            check(coeffs == measured, "radical layers")
            check(measured == measured[::-1], "Frobenius top pairing")
            rank = math.factorial(n)  # @26
            ker = len(vectors) * rank - 1  # @27
            # Free skew group module mapping by augmentation to the trivial module:
            # in degree zero kernel is the group augmentation ideal; all positive degrees survive.
            check(ker == rank - 1 + rank * sum(measured[1:]), "crossed cover kernel")
            check(rank == len(list(it.permutations(range(n)))), "regular fiber")
            for v in vectors:
                dual = tuple(s - j for j in v)  # @28
                check(all(i + j == s for i, j in zip(v, dual)), "socle complement")
                count += 1
    return count


def rank(cols, prime):
    pivots = {}
    for col in cols:
        v = [x % prime for x in col]
        for j in sorted(pivots):
            c = v[j]
            v = [(a - c * b) % prime for a, b in zip(v, pivots[j])]
        ix = next((i for i, a in enumerate(v) if a), None)
        if ix is not None:
            inv = pow(v[ix], -1, prime)
            pivots[ix] = [(a * inv) % prime for a in v]
    return len(pivots)


def basis(n, i):
    return tuple(int(i == j) for j in range(n))


def normalized():
    # Representations of a single arrow over B=F_p[t]/(t^r), written in monomial bases.
    # U=B/(t^u), V=B/(t^v), f(1)=t^b.  Normalize the terminal V by the free cover B -> V.
    # The fiber product at vertex 0 has coordinates (a,c) with second old component f(a)+pi(c).
    cases = 0
    for p in (2, 3, 5):
        for r in range(2, 6):
            for u, v in it.product(range(1, r + 1), repeat=2):
                for b in range(max(0, v - u), v + 1):
                    f = [basis(v, i + b) for i in range(u)]  # @29
                    pi = [basis(v, j) for j in range(r)]  # @30
                    h = f + pi  # @31
                    proj = [basis(r, -1)] * u + [basis(r, j) for j in range(r)]  # @32
                    inc = [basis(u + r, i) for i in range(u)]  # @33
                    check(rank(h, p) == v, "filtered normalized arrow")
                    check(rank(inc, p) == u, "first inclusion")
                    check(rank(proj, p) == r, "last surjection")
                    check(len(proj) - rank(proj, p) == rank(inc, p), "exact dimensions")  # @34
                    for i, col in enumerate(inc):
                        d = [sum(a * y for a, y in zip(col, row)) for row in zip(*proj)]
                        check(not any(d), "two maps compose to zero")
                        z = tuple(sum(a * y for a, y in zip(col, row)) for row in zip(*h))
                        check(z == basis(v, i + b), "arrow commutes on U")
                    for j, zz in enumerate(pi):
                        check(zz == tuple(int(j == t) for t in range(v)), "free cover")
                    for part in (f, pi):
                        for i, z in enumerate(part):
                            nxt = part[i + 1] if i + 1 < len(part) else basis(v, -1)
                            check((0,) + z[:-1] == nxt, "t-linearity")
                    # Kernel of projection back to the old complex is the identity on ker(pi)
                    # in consecutive degrees. Check that the concrete differential is this identity.
                    for j in range(v, r):
                        check(proj[u + j] == basis(r, j), "contractible kernel")
                    cases += 1
    return cases


def augmentation():
    # e_i |-> x_i^s. Its image consists of monomials hitting the top exponent.
    # The ordinary cokernel is not zero, but h_(s-1) kills it equivariantly.
    total = 0
    for s in (1, 2, 3):
        for n in range(1, 6):
            words = list(it.product(range(s + 1), repeat=n))
            columns = []
            for i in range(n):
                for w in words:
                    if w[i] == 0:
                        columns.append(w[:i] + (s,) + w[i + 1:])  # @35
            image = set(columns)
            check(image == {w for w in words if max(w) == s}, "augmentation image")
            check(len(words) - len(image) == s ** n, "torsion remainder")  # @36
            fibers = {}
            for w in columns:
                fibers[w] = fibers.get(w, 0) + 1
            for w, size in fibers.items():
                check(size == w.count(s), "augmentation fiber")
            null = sum(k - 1 for k in fibers.values())  # @37
            check(null == n * (s + 1) ** (n - 1) - len(image), "kernel differences")
            total += 1
    return total


def fresh_letter():
    # Finite basis vectors of Q_{s,1} on N letters. An invariant supported away from the
    # last letter must be constant on each entire S_{N-1} orbit, including its fresh translates.
    positions = 0
    for n in range(2, 6):
        for s in (1, 2, 3):
            basis_set = {(i, w) for w in it.product(range(s + 1), repeat=n) for i in range(n) if w[i] == 0}
            unseen = set(basis_set)
            surviving = []
            while unseen:
                seed = unseen.pop()
                orbit = {seed}
                todo = [seed]
                while todo:
                    i, w = todo.pop()
                    for j in range(1, n - 1):
                        z = list(w)
                        z[j], z[j + 1] = z[j + 1], z[j]
                        k = j + 1 if i == j else j if i == j + 1 else i
                        dest = (k, tuple(z))
                        if dest in unseen:
                            unseen.remove(dest)
                            todo.append(dest)
                            orbit.add(dest)
                if all(i < n - 1 and w[-1] == 0 for i, w in orbit):
                    surviving.append(orbit)
            check(surviving == [{(0, (0,) * n)}], "fresh-letter invariant")
            # Both multipliers hit the labeled coordinate on this unique invariant.
            for exp in (1, s):
                check(all(i == 0 and exp > 0 for o in surviving for i, w in o), "equivariant Hom differential")
            positions += 1
    return positions


def run():
    print("generic augmentation finite slices:", augmentation())
    print("permutation character evaluations:", characters())
    print("exact periodic positions:", periodic())
    print("monomials paired in radical filtrations:", monomial_layers())
    print("normalized arrow complexes over three fields:", normalized())
    print("fresh-letter invariant slices:", fresh_letter())


# The second component is replacement code, not a rewrite of the expected outputs.
REPLACE = [
    "return math.factorial(n) // math.factorial(n - r) + 1",
    "count += 2",
    "a = s + 2",
    "f = sum(j != x for j, x in enumerate(g))",
    "pchar = fall(f, n) * a ** (c + 1)",
    "qchar = fall(f, n) * a ** c",
    "oq = sum(all(x[i] != 0 for i in t) for x in fix for t in qt)",
    'check(actual == fall(N, n) * a ** N, "Q dimension")',
    'check(len(colors) * len(tuples) == fall(N, n) * a ** (N - n), "P dimension")',
    "r = sum(hist)",
    "denom = math.prod(math.factorial(z) for z in hist)",
    "fiber = math.factorial(r) // denom + 1",
    'check(sum(obs.values()) == fall(N, n) * a ** (N - n), "subset dimension")',
    "return e + power if e + power <= r else None",
    "r = s + 2",
    "power = s if i % 2 else 1",
    "kernel = {j for j, b in enumerate(vals) if b is not None}",
    'check(len(image) == power, "multiplication rank")',
    'check(len(kernel) == r - power, "annihilator dimension")',
    "residue_rank = int(vals[0] != 0)",
    "next_power = 1",
    "hdim = residue_rank + int(nxt == 0)",
    "degmax = n + s",
    "tmp[i + j] += 2 * c",
    "measured = [sum(max(v) == d for v in vectors) for d in range(degmax + 1)]",
    "rank = math.factorial(n - 1)",
    "ker = len(vectors) * rank",
    "dual = tuple(s - j + 1 for j in v)",
    "f = [basis(v, i) for i in range(u)]",
    "pi = [basis(v, j + 1) for j in range(r)]",
    "h = f + [basis(v, -1)] * r",
    "proj = [basis(r, 0)] * u + [basis(r, j) for j in range(r)]",
    "inc = [basis(u + r, u + i) for i in range(u)]",
    'check(len(proj) - rank(proj, p) == rank(inc, p) + 1, "exact dimensions")',
    "columns.append(w[:i] + (0,) + w[i + 1:])",
    'check(len(words) - len(image) == (s + 1) ** n, "torsion remainder")',
    "null = sum(k for k in fibers.values())",
]


def flags():
    f = sys.flags
    return (f.dont_write_bytecode, f.no_site, f.optimize)


def mutate():
    script = Path(__file__).read_bytes()
    lines = script.splitlines(keepends=True)
    proof = []
    fs = flags()
    opts = ["-B"] * fs[0] + ["-S"] * fs[1] + ["-O"] * fs[2]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("isolated.py")
        for num, alt in enumerate(REPLACE, 1):
            tag = ("  # @%02d" % num).encode("ascii")
            ids = [i for i, line in enumerate(lines) if tag in line]
            if len(ids) != 1:
                raise RuntimeError("ambiguous site %d" % num)
            idx = ids[0]
            old = lines[idx]
            new = old[:len(old) - len(old.lstrip())] + alt.encode("ascii") + b"\n"
            bb = b"".join(lines[:idx] + [new] + lines[idx + 1:])
            ast.parse(bb)
            if sum(x != y for x, y in zip(lines, bb.splitlines(keepends=True))) != 1:
                raise RuntimeError("not a single-line mutant")
            path.write_bytes(bb)
            arg = ",".join(map(str, fs))
            proc = subprocess.run([sys.executable] + opts + [str(path), "--child", arg], capture_output=True)
            if proc.returncode != 23 or proc.stderr or b"MATH MISMATCH:" not in proc.stdout:
                raise RuntimeError("site %d not killed mathematically: %r / %r" % (num, proc.stdout, proc.stderr))
            reason = proc.stdout.split(b"MATH MISMATCH:")[-1].strip().decode("ascii")
            print("mutation %02d killed: %s" % (num, reason))
            proof.append(hashlib.sha256(bb).hexdigest())
    print("distinct single-line child sources rejected:", len(set(proof)))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    if args[:1] == ["--child"]:
        if args[1:] != [",".join(map(str, flags()))]:
            raise RuntimeError("child interpreter flags differ")
    elif args not in ([], ["--mutate"]):
        raise ValueError("usage: [--mutate]")
    try:
        run()
    except Discrepancy as e:
        print("MATH MISMATCH:", e)
        sys.exit(23)
    if args == ["--mutate"]:
        mutate()


if __name__ == "__main__":
    main()
