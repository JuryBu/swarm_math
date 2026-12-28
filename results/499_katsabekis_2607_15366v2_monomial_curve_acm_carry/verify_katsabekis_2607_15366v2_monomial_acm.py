import hashlib
import itertools
import math
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter
from heapq import heappop, heappush
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def need(b, msg):
    if not b:
        raise ValueError(msg)


def weights(par):
    a, b, c, e, x, y, f, g, t = par
    p = b*c*e
    q = a*c*e
    r = (x*b+y*a)*e
    s = f*b*c+g*a*c+t*(x*b+y*a)
    return p, q, r, s


def nf(z, par):
    a, b, c, e, x, y, f, g, t = par
    h, i, j, k = z
    n, k = divmod(k, e)
    j += n*t
    m, j = divmod(j, c)
    i += n*g+m*y
    l, i = divmod(i, b)
    h += n*f+m*x+l*a
    return h, i, j, k


def dot(v, a):
    return sum(x*y for x, y in zip(v, a))


def lens(v, par, A):
    h, i, j, k = v
    a, b, c, e, x, y, f, g, t = par
    w = dot(v, A)
    best = h+i+j+k
    for u in range(w//(e*A[3])+1):
        low = -((j-u*t)//c)
        for m in range(low, h//x+1):
            l = -((i-u*g-m*y)//b)
            n = h-u*f-m*x-l*a
            if n < 0:
                continue
            v2 = i-u*g-m*y+l*b
            v3 = j-u*t+m*c
            v4 = k+u*e
            best = min(best, n+v2+v3+v4)
    return best


def special(v, p, A):
    a, b, c, e, x, y, f, g, t = p
    h, i, j, k = v
    z = A.index(max(A))
    if z == 0:
        need(h == 0, "first endpoint digit")
        if f:
            return i+j+k
        caps = [r//m for r, m in ((i, g), (j, t)) if m]
        return i+j+k-max(0, g+t-e)*min(caps)
    if z == 3:
        need(k == 0, "fourth endpoint digit")
        pairs = ((0, m) for m in range(h//x+1))
    else:
        need(z == 2 and j == 0, "third endpoint digit")
        step = c//math.gcd(c, t)
        upto = dot(v, A)//(e*A[3])
        pairs = ((u, u*t//c) for u in range(0, upto+1, step))
    best = sum(v)
    for u, m in pairs:
        l = (u*g+m*y-i+b-1)//b
        if u*f+m*x+l*a <= h:
            loss = u*(e-f-g-t)+m*(c-x-y)+l*(b-a)
            best = min(best, sum(v)+loss)
    return best


def chart(par, A):
    a, b, c, e, x, y, f, g, t = par
    D = max(A)
    endpoint = A.index(D)
    out = {}
    for i, j, k in itertools.product(range(b), range(c), range(e)):
        z = [0, i, j, k]
        z[endpoint] -= 1
        cap = -nf(z, par)[0]
        for h in range(cap):
            v = (h, i, j, k)
            w = dot(v, A)
            cost = special(v, par, A)
            need(cost == lens(v, par, A), "endpoint reduction")
            out[w % D] = (w, cost)
    need(len(out) == D, "box cardinality")
    return [out[r] for r in range(D)]


def edge(tab, A):
    D = max(A)
    for w, L in tab:
        for z in A:
            w1, l1 = tab[(w+z) % D]
            carry = (w+z-w1)//D
            if l1+carry > L+1:
                return False
    return True


def scalar(par):
    a, b, c, e, x, y, f, g, t = par
    need(x == a and y == 0 and g < b and t < c, "scalar scope")
    if f > 0:
        return e >= f+g+t
    need(g*t > 0, "two supports required")
    Q = max(0, g+t-e)
    m = (b-1)//g
    n = (c-1)//t
    return Q*min(m+1, n) <= b-a and Q*min(m, n+1) <= c-a


def walls(p):
    a, b, c, e, x, y, f, g, t = p
    q, y = divmod(y, b)
    x += q*a
    q, t = divmod(t, c)
    f += q*x
    q, g = divmod(g+q*y, b)
    f += q*a
    R, S = b-a, c-x-y
    if S < 0:
        return False
    if f:
        return e >= f+g+t
    need(g*t > 0, "normalized support")
    gap = g+t-e
    Q = max(0, gap)

    def penalty(i, j):
        return Q*min(i//g, j//t)

    if R < penalty(b-1, c-1):
        return False
    for n in range(2):
        low = max(0, n*b-y)
        hi = min(b-1, (n+1)*b-1-y)
        if hi >= low and S+n*R < penalty(hi, c-1):
            return False
    for m, n in itertools.product(range(2), range(3)):
        if m+n == 0:
            continue
        jlo = max(0, m*c-t)
        jhi = min(c-1, (m+1)*c-1-t)
        ilo = max(0, n*b-g-m*y)
        ihi = min(b-1, (n+1)*b-1-g-m*y)
        if ihi >= ilo and jhi >= jlo and n*R+m*S < gap+penalty(ihi, jhi):
            return False
    return True


def shortest(edges, D):
    ans = [None]*D
    ans[0] = (0, 0)
    queue = [(0, 0, 0)]
    while queue:
        w, n, r = heappop(queue)
        if (w, n) != ans[r]:
            continue
        for z in edges:
            v = w+z
            s = v % D
            d = (v, n+1)
            if ans[s] is None or d < ans[s]:
                ans[s] = d
                heappush(queue, (v, n+1, s))
    return ans


def original(A):
    D = max(A)
    T = shortest([z for z in A if z < D], D)
    U = shortest([D-z for z in A if z < D], D)
    good = all(D*n-w == U[-i % D][0] for i, (w, n) in enumerate(T))
    return good, T


def critical(A, i, bound):
    v = A[i]
    top = bound*v
    seen = bytearray(top+1)
    seen[0] = 1
    for z in A[:i]+A[i+1:]:
        for j in range(z, top+1):
            seen[j] |= seen[j-z]
    return next((n for n in range(1, bound+1) if seen[n*v]), 0)


def genuine(p, A, typ):
    if len(set(A)) != 4 or math.gcd(*A) != 1:
        return False
    if any(critical(A, i, p[i]) != p[i] for i in range(4)):
        return False
    values = tuple(u*v for u, v in zip(p[:4], A))
    pattern = len(set(values))
    return pattern == (2 if typ == 2 else 3) and (typ == 3 or values[2] == values[0])


def instances(number):
    rng = random.Random(1625)
    for typ in (2, 3):
        previous = set()
        for attempt in range(500000):
            b = rng.randrange(3, 10)
            a = rng.randrange(1, b)
            c = rng.randrange(2, 11)
            e = rng.randrange(2, 9)
            x, y = (a, 0) if typ == 2 else (rng.randrange(1, 9), rng.randrange(1, b+1))
            f = rng.choice((0, 0, 1, 2, 3, 4))
            g = rng.randrange(b)
            t = rng.randrange(c)
            p = (a, b, c, e, x, y, f, g, t)
            A = weights(p)
            if sum(int(z > 0) for z in (f, g, t)) < 2 or A in previous:
                continue
            if max(A) > 420 or not genuine(p, A, typ):
                continue
            previous.add(A)
            yield typ, p, A
            if len(previous) == number:
                break
        need(len(previous) == number, "sample shortfall")


def grid():
    counts = Counter()
    for a, b, c, e in itertools.product(range(1, 3), range(3, 6), range(2, 6), range(2, 5)):
        for typ, x, y in ((2, a, 0), (3, 2, 1)):
            for f, g, t in itertools.product(range(2), range(b), range(c)):
                p = (a, b, c, e, x, y, f, g, t)
                A = weights(p)
                if sum(int(s > 0) for s in (f, g, t)) < 2 or not genuine(p, A, typ):
                    continue
                table = chart(p, A)
                z = edge(table, A)
                need((z, table) == original(A), "exhaustive projection discrepancy")
                if A[0] == max(A):
                    need(walls(p) == z, "exhaustive corner discrepancy")
                    if typ == 2:
                        need(scalar(p) == z, "exhaustive scalar discrepancy")
                counts[typ, int(z)] += 1
    print("exhaustive box (case,ACM)", sorted(counts.items()))


def run(number):
    count = Counter()
    digest = hashlib.sha256()
    for typ, p, A in instances(number):
        T = chart(p, A)
        good = edge(T, A)
        other, U = original(A)
        need(T == U, "value/length mismatch "+repr((p, A)))
        need(good == other, "quotient mismatch "+repr((p, A)))
        if A.index(max(A)) == 0:
            need(walls(p) == good, "corner reduction")
        if typ == 2 and A.index(max(A)) == 0:
            need(scalar(p) == good, "two-wall mismatch")
        count[(typ, A.index(max(A))+1, int(good))] += 1
        digest.update(str((p, good, T)).encode("ascii"))
    for n in range(4, 16 if number < 30 else 52):
        if n % 3 == 0:
            continue
        p = (1, n, 2*n-3, 2, 1, 0, 0, 1, 2)
        A = weights(p)
        need(scalar(p) and original(A)[0], "Proposition 3.11")
        if n < 12:
            need(chart(p, A) == original(A)[1] and edge(chart(p, A), A), "family chart")
    print("case,max,outcome,count", sorted(count.items()))
    print("witness digest", digest.hexdigest())



PROBES = (
    (2, 5, 4, 3, 7, 1, 1, 3, 0),
    (1, 4, 7, 7, 1, 0, 2, 1, 4),
    (1, 7, 4, 8, 1, 0, 0, 4, 1),
    (1, 5, 8, 7, 1, 0, 1, 3, 7),
    (5, 7, 3, 8, 5, 0, 3, 4, 0),
    (2, 3, 7, 3, 2, 0, 0, 1, 6),
    (6, 7, 5, 4, 6, 0, 3, 6, 2),
    (5, 7, 6, 4, 5, 0, 3, 1, 1),
    (7, 8, 3, 6, 7, 0, 1, 5, 2),
    (3, 7, 4, 2, 3, 0, 0, 4, 1),
    (7, 9, 4, 3, 7, 0, 0, 2, 1),
    (5, 9, 2, 2, 5, 0, 0, 3, 1),
    (3, 4, 5, 2, 3, 0, 0, 3, 2),
    (1, 3, 7, 6, 6, 2, 4, 1, 0),
    (4, 5, 7, 4, 1, 3, 2, 1, 1),
    (2, 3, 3, 7, 8, 1, 1, 1, 2),
    (2, 5, 7, 4, 3, 1, 2, 0, 5),
    (1, 4, 10, 5, 7, 1, 0, 2, 8),
    (3, 5, 8, 2, 4, 3, 0, 4, 1),
    (6, 7, 3, 5, 2, 6, 3, 3, 2),
    (5, 7, 7, 8, 4, 4, 0, 3, 5),
    (3, 5, 6, 6, 8, 1, 4, 3, 5),
    (4, 9, 5, 4, 3, 9, 0, 3, 3),
    (1, 4, 6, 2, 1, 1, 0, 2, 1),
    (1, 5, 3, 6, 8, 3, 0, 3, 2),
)


def probe():
    for p in PROBES:
        A = weights(p)
        typ = 2 if p[5] == 0 else 3
        need(genuine(p, A, typ), "critical degrees")
        t = chart(p, A)
        ok, other = original(A)
        need(t == other and edge(t, A) == ok, "independent chart")
        if A[0] == max(A):
            need(walls(p) == ok, "corner decision")
        if typ == 2 and A[0] == max(A):
            need(scalar(p) == ok, "scalar decision")
    # Independent brute normal, value-preservation and individual length probes.
    for p in (PROBES[4], PROBES[-4], PROBES[13]):
        A = weights(p)
        for z in itertools.product(range(-2, 3), repeat=4):
            v = nf(z, p)
            need(dot(v, A) == dot(z, A), "normal sum")
            need(0 <= v[1] < p[1] and 0 <= v[2] < p[2] and 0 <= v[3] < p[3], "digits")
        top = 5*max(A)
        dp = [0]+[top+1]*top
        for w in range(1, top+1):
            dp[w] = min([top+1]+[1+dp[w-z] for z in A if z <= w])
        for h, i, j, k in itertools.product(range(5), range(p[1]), range(p[2]), range(p[3])):
            v = (h, i, j, k)
            w = dot(v, A)
            if w <= top:
                need(lens(v, p, A) == dp[w], "coin dynamic program")
    # The two-dimensional walls are compared to the independent cone oracle even on
    # presentations with redundant exponents (gcd and triangular saturation suffice).
    for b, c, g, t, e in itertools.product(range(3, 8), range(3, 8), range(1, 4), range(1, 4), range(2, 5)):
        p = (1, b, c, e, 1, 0, 0, g, t)
        A = weights(p)
        if g >= b or t >= c or math.gcd(*A) != 1 or len(set(A)) != 4 or max(A) != A[0]:
            continue
        need(scalar(p) == original(A)[0], "boundary case")
    print("semantic probes pass")


# Mutation manifest
CHANGES = (
    ("p = b*c*e",
     "p = b*c+e"),
    ("q = a*c*e",
     "q = a*c+e"),
    ("r = (x*b+y*a)*e",
     "r = (x*b+y*a)+e"),
    ("s = f*b*c+g*a*c+t*(x*b+y*a)",
     "s = f*b*c+g*a*c+t*(x*b+y*a)+1"),
    ("n, k = divmod(k, e)",
     "n, k = divmod(k, e+1)"),
    ("j += n*t",
     "j -= n*t"),
    ("m, j = divmod(j, c)",
     "m, j = divmod(j, c+1)"),
    ("i += n*g+m*y",
     "i -= n*g+m*y"),
    ("l, i = divmod(i, b)",
     "l, i = divmod(i, b+1)"),
    ("h += n*f+m*x+l*a",
     "h -= n*f+m*x+l*a"),
    ("return h, i, j, k",
     "return i, h, j, k"),
    ("return sum(x*y for x, y in zip(v, a))",
     "return 1+sum(x*y for x, y in zip(v, a))"),
    ("best = h+i+j+k",
     "best = h+i+j+k-1"),
    ("for u in range(w//(e*A[3])+1):",
     "for u in range(1):"),
    ("low = -((j-u*t)//c)",
     "low = (j-u*t)//c"),
    ("for m in range(low, h//x+1):",
     "for m in range(low, low):"),
    ("l = -((i-u*g-m*y)//b)",
     "l = (i-u*g-m*y)//b"),
    ("n = h-u*f-m*x-l*a",
     "n = h+u*f-m*x-l*a"),
    ("if n < 0:",
     "if n < -1:"),
    ("v2 = i-u*g-m*y+l*b",
     "v2 = i-u*g-m*y-l*b"),
    ("v3 = j-u*t+m*c",
     "v3 = j-u*t-m*c"),
    ("v4 = k+u*e",
     "v4 = k-u*e"),
    ("best = min(best, n+v2+v3+v4)",
     "best = max(best, n+v2+v3+v4)"),
    ("endpoint = A.index(D)",
     "endpoint = A.index(min(A))"),
    ("z[endpoint] -= 1",
     "z[endpoint] += 1"),
    ("cap = -nf(z, par)[0]",
     "cap = 1-nf(z, par)[0]"),
    ("v = (h, i, j, k)",
     "v = (h, j, i, k)"),
    ("return [out[r] for r in range(D)]",
     "return [out[-r % D] for r in range(D)]"),
    ("w1, l1 = tab[(w+z) % D]",
     "w1, l1 = tab[(w-z) % D]"),
    ("carry = (w+z-w1)//D",
     "carry = (w+z+w1)//D"),
    ("if l1+carry > L+1:",
     "if l1+carry >= L+1:"),
    ("return e >= f+g+t",
     "return e < f+g+t"),
    ("Q = max(0, g+t-e)",
     "Q = max(0, e-g-t)"),
    ("m = (b-1)//g",
     "m = b+g"),
    ("n = (c-1)//t",
     "n = c+t"),
    ("return Q*min(m+1, n) <= b-a and Q*min(m, n+1) <= c-a",
     "return Q*min(m+1, n) < b-a and Q*min(m, n+1) < c-a"),
    ("ans[0] = (0, 0)",
     "ans[0] = (0, 1)"),
    ("v = w+z",
     "v = w+2*z"),
    ("s = v % D",
     "s = (v+1) % D"),
    ("d = (v, n+1)",
     "d = (v, n+2)"),
    ("U = shortest([D-z for z in A if z < D], D)",
     "U = shortest([z for z in A if z < D], D)"),
    ("good = all(D*n-w == U[-i % D][0] for i, (w, n) in enumerate(T))",
     "good = all(D*n-w == U[i][0] for i, (w, n) in enumerate(T))"),
    ("seen[0] = 1",
     "seen[0] = 0"),
    ("seen[j] |= seen[j-z]",
     "seen[j] &= seen[j-z]"),
    ("if f:",
     "if f == 0:"),
    ("return i+j+k-max(0, g+t-e)*min(caps)",
     "return i+j+k+max(0, g+t-e)*min(caps)"),
    ("step = c//math.gcd(c, t)",
     "step = c+1"),
    ("pairs = ((0, m) for m in range(h//x+1))",
     "pairs = ((0, 0),)"),
    ("best = min(best, sum(v)+loss)",
     "best = min(best, sum(v)-loss)"),
)


def mutations():
    src = Path(__file__).read_bytes()
    text = src.decode("ascii")
    need(b"\r" not in src and all(len(z) <= 115 for z in text.splitlines()), "source format")
    a, b = text.split("# Mutation manifest\n", 1)
    seen = set()
    with tempfile.TemporaryDirectory(dir=os.getcwd()) as folder:
        for num, (old, new) in enumerate(CHANGES, 1):
            lines = a.splitlines(True)
            indexes = [n for n, line in enumerate(lines) if line.strip() == old]
            need(bool(indexes), "missing edit "+old)
            n = indexes[0]
            need(n not in seen, "duplicate line")
            seen.add(n)
            lines[n] = lines[n].replace(old, new)
            target = Path(folder).joinpath("mut_%02d.py" % num)
            target.write_bytes(("".join(lines)+"# Mutation manifest\n"+b).encode("ascii"))
            for mode in ([], ["-O"]):
                cp = subprocess.run([sys.executable, "-B", "-S"]+mode+[str(target), "--probe"],
                                    capture_output=True, timeout=18)
                need(cp.returncode != 0 and b"Traceback" in cp.stderr, "survived "+str(num)+" "+old)
    print("mutation files", len(seen), "semantic refusals", 2*len(seen))


if __name__ == "__main__":
    if "--probe" in sys.argv:
        probe()
    elif "--mutate" in sys.argv:
        mutations()
    else:
        run(14 if "--quick" in sys.argv else 400)
        if "--quick" not in sys.argv:
            grid()
