import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial as fac, comb, prod
import hashlib
import os
import subprocess
import tempfile

memo = lru_cache(None)


def must(ok, tag):
    if not ok:
        raise ValueError(tag)


@memo
def bern(n):
    if n == 0:
        return Q(1)
    total = sum(comb(n + 1, k) * bern(k) for k in range(n))
    return -total * Q(1, n + 1)


@memo
def intervals(r):
    return tuple((i, j) for i in range(r) for j in range(i, r))


@memo
def rowcoef(a, k):
    if k == -a - 1:
        return Q(fac(a))
    if k < 0:
        return Q(0)
    return (-1) ** a * bern(a + k + 1) * Q(1, (a + k + 1) * fac(k))


@memo
def kernel(r, flags, a):
    if not flags:
        return Q(1)
    (x, d), tail = flags[0], flags[1:]
    iv = intervals(r)
    lo, hi = iv[x]
    inds = tuple(range(lo, hi + 1))
    ends = {i for i in inds if not any(iv[y][0] <= i <= iv[y][1] for y, _ in tail)}
    low = tuple(-a[i] - 1 if i in ends else 0 for i in inds)
    def choices(h, rem, state, scale):
        if h == len(inds):
            if rem != 0:
                return Q(0)
            return scale * kernel(r, tail, tuple(state))
        i = inds[h]
        last = rem - sum(low[h + 1:])
        ans = Q(0)
        for k in range(low[h], last + 1):
            if i in ends:
                coeff = rowcoef(a[i], k)
                b = -1
            else:
                coeff = Q((-1) ** k, fac(k))
                b = a[i] + k
            if coeff:
                cp = list(state)
                cp[i] = b
                ans += choices(h + 1, rem - k, cp, scale * coeff)
        return ans
    return (-1) ** d * fac(d) * choices(0, d, a, Q(1))


def val(r, ell, order):
    return kernel(r, tuple((x, ell[x]) for x in order), (0,) * r)


def subsets(s):
    return (p for k in range(len(s) + 1) for p in combinations(s, k))


def flag(r, a):
    iv = intervals(r)
    t = iv.index((0, r - 1))
    d = tuple(iv.index((i, i)) for i in range(r))
    return (tuple(h for h in range(len(iv)) if h != t and h not in d)
            + tuple(d[i] for i in a) + (t,)
            + tuple(d[i] for i in range(r) if i not in a))


def diff(r, ell, s):
    return sum((-1) ** (len(s) - len(a)) * val(r, ell, flag(r, a)) for a in subsets(s))


def simplex(r, ell, j, s):
    # Integrate the ENTIRE interval polynomial by expanding it in u, not by
    # expanding the Dirichlet series, and use uniform-simplex monomial moments.
    basis = {(0,) * len(s): 1}
    for (lo, hi), e in zip(intervals(r), ell):
        for _ in range(e):
            new = {}
            for m, b in basis.items():
                if lo <= j <= hi:
                    new[m] = new.get(m, 0) + b
                for v, i in enumerate(s):
                    if lo <= i <= hi:
                        n = m[:v] + (m[v] + 1,) + m[v + 1:]
                        new[n] = new.get(n, 0) - b
            basis = {m: b for m, b in new.items() if b}
    return sum(b * Q(prod(fac(k) for k in m), fac(sum(m) + len(s))) for m, b in basis.items())


def verify_certificate(r, e):
    w = sum(e)
    iv = intervals(r)
    diag = [e[iv.index((i, i))] for i in range(r)]
    if (w + r) % 2 == 0:
        j = r - 1
        s = tuple(i for i in range(r) if i != j)
        integ = simplex(r, e, j, s)
        rhs = (-1) ** w * bern(w + r) * Q(1, w + r) * integ
    else:
        if min(diag) > 0:
            return
        if max(diag) > 0:
            j = next(i for i in range(r) if diag[i])
            k = diag.index(0)
        else:
            share = [sum(n for (lo, hi), n in zip(iv, e) if lo <= i <= hi) for i in range(r)]
            j, k = next((a, b) for a, b in combinations(range(r), 2)
                        if (share[a] - share[b]) % 2 == 0)
        s = tuple(i for i in range(r) if i not in (j, k))
        integ = simplex(r, e, j, s) + simplex(r, e, k, s)
        rhs = (-1) ** w * bern(1) * bern(w + r - 1) * Q(1, w + r - 1) * integ
    must(rhs and diff(r, e, s) == rhs, ("simplex", r, e, s, rhs))


def smoke():
    must(tuple(bern(i) for i in range(7)) == (1, Q(-1,2), Q(1,6), 0, Q(-1,30), 0, Q(1,42)), "B")
    p = list(permutations(range(3)))
    must([val(2,(0,0,0),o) for o in p] ==
         [Q(1,3), Q(5,12), Q(1,4), Q(1,4), Q(5,12), Q(1,3)], "published")
    for r, e in [(2,(0,1,0)), (2,(1,2,3)), (2,(2,3,0)),
                 (3,(0,2,1,0,1,0)), (3,(1,2,0,0,1,2)), (3,(1,0,1,2,1,2)),
                 (4,(1,0,1,0,1,0,2,1,1,0)), (4,(0,1,0,1,0,0,1,0,1,0))]:
        verify_certificate(r,e)
    must(val(1,(3,),(0,)) == Q(1,120), "riemann")
    must(val(1,(2,),(0,)) == 0, "riemann-zero")


def grid(r, upper):
    iv = intervals(r)
    orders = list(permutations(range(len(iv))))
    count = zeros = 0
    sig = hashlib.sha256()
    for e in product(range(upper + 1), repeat=len(iv)):
        vv = [val(r, e, order) for order in orders]
        target = all(n > 0 for (i, j), n in zip(iv,e) if i == j) and (sum(e)+r) % 2 == 1
        must((not any(vv)) == target, ("grid",r,e))
        verify_certificate(r, e)
        count += len(vv)
        zeros += int(target)
        sig.update((";".join(map(str,vv))+"\n").encode("ascii"))
    print("r=%d orders=%d evaluations=%d all_zero_points=%d sha256=%s" %
          (r,len(orders),count,zeros,sig.hexdigest()))
    kernel.cache_clear()

# End of mutable core. Each change below edits a different arithmetic or
# combinatorial operation of the implementation, never a golden test value.
MUTATIONS = [["return Q(1)\n    total","return Q(2)\n    total"],
    ["-total * Q(1, n + 1)","total * Q(1, n + 1)"],
    ["comb(n + 1, k)","comb(n, k)"],
    ["for k in range(n))","for k in range(1,n))"],
    ["if k == -a - 1:","if k == -a - 2:"],
    ["return Q(fac(a))","return Q(fac(a+1))"],
    ["(-1) ** a * bern","1 * bern"],
    ["bern(a + k + 1)","bern(a + k + 2)"],
    ["(a + k + 1) * fac(k)","(a + k + 2) * fac(k)"],
    ["range(lo, hi + 1)","range(lo, hi)"],
    ["iv[y][0] <= i <= iv[y][1]","iv[y][0] < i <= iv[y][1]"],
    ["-a[i] - 1 if i in ends","-a[i] if i in ends"],
    ["scale * kernel(r, tail, tuple(state))","scale * kernel(r, tail, a)"],
    ["rem - sum(low[h + 1:])","rem + sum(low[h + 1:])"],
    ["range(low[h], last + 1)","range(low[h], last)"],
    ["rowcoef(a[i], k)","rowcoef(0, k)"],
    ["Q((-1) ** k, fac(k))","Q(1, fac(k))"],
    ["b = a[i] + k","b = k"],
    ["rem - k, cp, scale * coeff","rem - k, cp, scale + coeff"],
    ["(-1) ** d * fac(d)","1 * fac(d)"],
    ["fac(d) * choices","1 * choices"],
    ["(0,) * r)","(1,) * r)"],
    ["range(len(s) + 1)","range(len(s))"],
    ["(len(s) - len(a))","len(s)"],
    ["if lo <= j <= hi:","if lo < j <= hi:"],
    ["new.get(n, 0) - b","new.get(n, 0) + b"],
    ["fac(sum(m) + len(s))","fac(sum(m) + len(s) + 1)"],
    ["for _ in range(e):","for _ in range(e+1):"],
    ["bern(w + r) * Q(1, w + r)","bern(w + r) * Q(1, w + r+1)"],
    ["bern(1) * bern(w + r - 1)","bern(0) * bern(w + r - 1)"],
    ["simplex(r, e, j, s) + simplex(r, e, k, s)","simplex(r, e, j, s) - simplex(r, e, k, s)"],
    ["n = m[:v] + (m[v] + 1,)","n = m[:v] + (m[v] + 2,)"]]


def mutation_test():
    with open(__file__, encoding="ascii") as f:
        src = f.read()
    a, b = src.split("# End of mutable core.", 1)
    survivors = []
    with tempfile.TemporaryDirectory() as d:
        for i, (old, new) in enumerate(MUTATIONS):
            must(a.count(old) == 1, ("bad mutation anchor",i,old))
            path = os.path.join(d, "variant_%02d.py" % i)
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                f.write(a.replace(old,new) + "# End of mutable core." + b)
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            rr = subprocess.run(cmd + [path, "--smoke"], capture_output=True, timeout=60)
            if rr.returncode == 0:
                survivors.append(i)
    must(not survivors, ("survivors",survivors))
    print("physical_mutants=%d survivors=0" % len(MUTATIONS))


def main():
    smoke()
    args = sys.argv[1:]
    if args == ["--smoke"]:
        return
    if args == ["--mutate"]:
        mutation_test()
        return
    if args[:1] == ["--values"]:
        r = int(args[1])
        e = tuple(map(int,args[2].split(",")))
        must(len(e) == len(intervals(r)) and min(e) >= 0, "indices")
        for o in permutations(range(len(e))):
            print(",".join(str(x + 1) for x in o), val(r,e,o))
        return
    must(not args, "use --values rank comma-separated-indices, --smoke, or --mutate")
    grid(2,3)
    grid(3,1)


if __name__ == "__main__":
    main()

