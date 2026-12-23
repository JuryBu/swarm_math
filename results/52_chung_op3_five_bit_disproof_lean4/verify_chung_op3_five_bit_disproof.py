#!/usr/bin/env python3
"""Independent, finite certificates. No run of this program proves a universal prime interval."""
import ast
import math
import os
import sys
from pathlib import Path

A, C, D = 2119209038633195241, 1785506382694190304, 1154835568142107617
E = 1337072036511247097
PERIOD = 1931276303779542720
PRIMES = (3,5,7,11,23,29,47,59,79,103,149,457,641,853,1697,4289)
ORDERS = (2,4,3,10,11,28,23,58,39,51,148,76,64,852,848,1072)
LADDER = (29,31,37,43,53,61,73,89,109,131,163,199,241,293,359,443,547,683,853,1063,1327,1657,2069,2579,3221,4021,5023,6277,7841,9791,12227,15277,19087,23857,29819)


class CheckError(RuntimeError):
    pass


def prime(q):
    return q >= 2 and all(q % j for j in range(2, math.isqrt(q) + 1))


def cells():
    result = {}
    for i in range(21):
        for j in range(5):
            for h in range(5):
                key = (i, j, h)
                z = math.comb(20, i) * math.comb(4, j) * math.comb(4, h)
                if (0, 0, 0) < key <= (10, 2, 2) and z % 8:
                    result[key] = (z & -z).bit_length()
    return result


def sparse(a, c, d):
    return (1 << a) + (1 << (a - 2)) + (1 << c) + (1 << d) + 2


def residues(a, c, d, q):
    return (pow(2, a - 4, q), pow(2, c - 2, q), pow(2, d - 2, q))


def hits(t, a, c, d):
    i, j, h = t
    out = []
    for q in PRIMES:
        u, v, w = residues(a, c, d, q)
        if (1 + i * u + j * v + h * w) % q == 0:
            out.append(q)
    return tuple(out)


def interval(e, width):
    scale, lo, hi = 0, 3, 3
    for bit in bin(e)[3:]:
        factor = 3 if bit == "1" else 1
        low = lo * lo * factor
        high = hi * hi * factor
        drop = max(0, high.bit_length() - width)
        scale = 2 * scale + drop
        lo = low >> drop
        hi = (high + (1 << drop) - 1) >> drop
    return scale, lo, hi


def witness(a, c, d):
    n = sparse(a, c, d)
    return (n - (1 << (a - 2))) // 2


def ladderspan(ps):
    start, end = 24, 23
    for p in ps:
        first = (4 * p) // 5 + 1
        if not prime(p) or first > end + 1:
            return start, end
        end = max(end, p - 1)
    return start, end


def fourbit_scan(cap):
    largest = [0] * (cap+1)
    for q in range(2, cap+1):
        if prime(q):
            power = q
            while power <= cap:
                largest[power] = q
                power *= q
    previous, base, count, tight = 0, 0, 0, 0
    for n in range(2, cap+1):
        if largest[n]:
            previous, base = n, largest[n]
        if n == 6 or n % 4 != 2 or n <= 2 or bin(n).count("1") > 4:
            continue
        bits = [i for i in range(n.bit_length()) if n & (1 << i)]
        if len(bits) == 2:
            k = 1 + (1 << (bits[-1]-2))
        else:
            k = (n - (1 << bits[-2])) // 2
        if not (n-previous < k < previous and math.gcd(n,k) == 1):
            return -1, -1
        v = bin(k).count("1") + bin(n-k).count("1") - len(bits)
        difference = v - (1 + int(base == 2))
        if difference > 2:
            return -2, -2
        count += 1
        tight += int(difference == 2)
    return count, tight


def demand(condition, message):
    if not condition:
        raise CheckError(message)


def checks(g):
    ptest, build, row, mod, cover, intervalfn, choosek, ladderfn, scan = (g[n] for n in PRODUCTION)
    demand([ptest(x) for x in range(11)] == [False,False,True,True,False,True,False,True,False,False,False], "trial division")
    ts = build()
    demand([sum(v == i for v in ts.values()) for i in (1,2,3)] == [7,16,36], "template histogram")
    demand(mod(12,9,6,101) == (54,27,16), "stride residues")
    uniq = dict.fromkeys(PRIMES, 0)
    for t in ts:
        hh = cover(t, A, C, D)
        demand(bool(hh), "uncovered cell")
        if len(hh) == 1:
            uniq[hh[0]] += 1
    demand(list(uniq.values()) == [13,7,4,4,3,1,1,1,2,1,1,1,2,1,1,1], "unique hits")
    for q, o in zip(PRIMES, ORDERS):
        u, v, w = mod(A,C,D,q)
        demand(ptest(q) and (2 + 20*u + 4*v + 4*w) % q == 0, "row residue")
        demand(pow(2,o,q) == 1 and all(pow(2,j,q) != 1 for j in range(1,o)), "period minimality")
    demand(math.lcm(*ORDERS) == PERIOD, "common period")
    for a,c,d in ((13,7,3),(14,8,4),(15,9,4),(16,11,5),(17,11,6)):
        n = row(a,c,d)
        demand(n == sum(2**j for j in (a,a-2,c,d,1)), "sparse expansion")
        pop = lambda x: bin(x).count("1")
        independent = {k:pop(k)+pop(n-k)-pop(n) for k in range(3,n//2+1,2) if pop(k)+pop(n-k)-pop(n) <= 3}
        predicted = {1+(i<<(a-4))+(j<<(c-2))+(h<<(d-2)): val for (i,j,h),val in ts.items()}
        demand(independent == predicted, "unrestricted finite search")
        k = choosek(a,c,d)
        demand(n-2*k == 2**(a-2) and math.gcd(n,k)==1 and pop(k)+pop(n-k)-pop(n)==4, "central witness")
    for k in range(1,110):
        s,l,h = intervalfn(k,8)
        demand(l*(1<<s) <= 3**k <= h*(1<<s), "exact small power bounds")
    s,l,h = intervalfn(E,96)
    demand((s,l,h)==(2119209038633195146,44195547040940225992880052899,44195547040974753425324612829), "outward rounding")
    demand(l > (1 << (A-s)) and 4*h < 5*(1 << (A-s)), "strict odd prime power")
    demand(scan(60000) == (468, 285), "finite low-weight ceiling")
    demand(ladderfn(LADDER)==(24,29818) and ladderfn((29,43))==(24,28), "open ladder coverage")


PRODUCTION = ("prime","cells","sparse","residues","hits","interval","witness","ladderspan","fourbit_scan")
MUTATIONS = [
    ("prime","71203e3d203220616e6420616c6c","71203e3d203320616e6420616c6c"),
    ("prime","6d6174682e6973717274287129202b2031","6d6174682e6973717274287129"),
    ("cells","72616e676528323129","72616e676528313029"),
    ("cells","616e64207a202520383a","616e64207a202520343a"),
    ("sparse","2831203c3c202861202d20322929202b","2831203c3c202861202d20332929202b"),
    ("sparse","2831203c3c206429202b2032","2831203c3c206429202b2034"),
    ("residues","706f7728322c2061202d20342c207129","706f7728322c2061202d20332c207129"),
    ("residues","706f7728322c2063202d20322c207129","706f7728322c2063202d20312c207129"),
    ("hits","6966202831202b2069202a2075","6966202832202b2069202a2075"),
    ("hits","2b2068202a20772920252071203d3d2030","2b2068202a20762920252071203d3d2030"),
    ("interval","666163746f72203d2033206966","666163746f72203d2032206966"),
    ("interval","6869203d202868696768202b202831203c3c2064726f7029202d203129203e3e2064726f70","6869203d2068696768203e3e2064726f70"),
    ("witness","286e202d202831203c3c202861202d2032292929","286e202d202831203c3c202861202d2033292929"),
    ("witness","292929202f2f2032","292929202f2f2033"),
    ("ladderspan","6669727374203e20656e64202b2031","6669727374203e20656e64202b203136"),
    ("ladderspan","656e64203d206d617828656e642c2070202d203129","656e64203d206d617828656e642c207029"),
    ("fourbit_scan","6966206e203d3d2036206f72206e2025203420213d2032","6966206e203c3d203130206f72206e2025203420213d2032"),
    ("fourbit_scan","6b203d20286e202d202831203c3c20626974735b2d325d2929202f2f2032","6b203d20286e202d202831203c3c20626974735b2d325d2929202f2f2033"),
]


def test_mutants():
    source = Path(__file__).read_text(encoding="utf-8")
    ast.parse(source, feature_version=(3,9))
    astnames = {n.name for n in ast.parse(source).body if isinstance(n,ast.FunctionDef)}
    demand(set(PRODUCTION) <= astnames, "missing production function")
    for name, oldhex, newhex in MUTATIONS:
        old, new = (bytes.fromhex(z).decode("ascii") for z in (oldhex, newhex))
        demand(source.count(old)==1, "nonunique mutation anchor")
        g = dict(globals(),__name__="mutated_program")
        exec(compile(source.replace(old,new), "<mutated>", "exec"),g)
        try:
            checks(g)
        except CheckError:
            continue
        raise CheckError("surviving semantic mutation in " + name)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    checks(globals())
    test_mutants()
    print("FINITE_CERTIFICATES_OK templates=59 prime_cover=16 prime_ladder=35 mutant_kills=18/18 fourbit_rows=468 universal_claims=not_tested")


if __name__ == "__main__":
    main()
