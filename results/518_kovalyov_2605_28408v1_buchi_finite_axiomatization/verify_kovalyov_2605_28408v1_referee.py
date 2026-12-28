import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

import ast
import itertools as it
import math
import os
import subprocess
import tempfile


class Failure(Exception):
    pass


def need(ok, message):
    if not ok:
        raise Failure(message)


def digits(x, k):
    row = []
    while x:
        x, a = divmod(x, k)
        row.append(a)
    return row


def masks(x, k):
    row = digits(x, k)
    return tuple(frozenset(i for i, a in enumerate(row) if a == b) for b in range(1, k))  # M01


def from_masks(xs, k):
    return sum(b * k ** i for b, s in enumerate(xs, 1) for i in s)  # M02


def carry_out(xs, ys, k):
    table = {}
    for cols in [xs, ys]:
        for d, s in enumerate(cols, 1):
            for n in s:
                table[n] = table.get(n, 0) + d
    cs = set()
    zs = [set() for unused in range(k - 1)]
    for n in range(max(table, default=-1) + 2):
        h, a = divmod(table.get(n, 0) + int(n in cs), k)  # M03
        if h:
            cs.add(n + 1)  # M04
        if a:
            zs[a - 1].add(n)
    return cs, tuple(map(frozenset, zs))


def table_ok(x, y, z, cs, k):
    if 0 in cs:
        return False
    ds = [digits(v, k) for v in (x, y, z)]
    end = max([len(d) for d in ds] + [max(cs, default=-1) + 1]) + 1
    for i in range(end):
        a, b, c = [d[i] if i < len(d) else 0 for d in ds]
        if a + b + (i in cs) != c + k * ((i + 1) in cs):  # M05
            return False
    return True


def val(xs, k):
    occ = frozenset().union(*xs)
    return k ** min(occ) if occ else 0  # M06


def radix(quick):
    count = 0
    for k in (2, 3, 5):
        for s in range(128):
            w = frozenset(i for i in range(7) if s & (1 << i))
            t = (w,) + (frozenset(),) * (k - 2)
            a = sum(k ** i for i in w)
            need(masks(a, k) == t and from_masks(t, k) == a, "set round trip")
            for i in range(7):
                need(((a // (k ** i)) % k == 1) == (i in w), "membership")
                u = masks(k ** i, k)
                need(u[0] == {i} and all(not v for v in u[1:]), "position singleton")
                need(from_masks(u, k) * k == k ** (i + 1), "position successor")
        for x in range(224):
            ds = masks(x, k)
            need(from_masks(ds, k) == x, "digit masks")
            v = 0
            if x:
                v = 1
                while x % (k * v) == 0:
                    v *= k
            need(val(ds, k) == v, "first occupied")
        for x, y in it.product(range(24 if quick else 64), repeat=2):
            cs, zs = carry_out(masks(x, k), masks(y, k), k)
            z = from_masks(zs, k)
            need(z == x + y and table_ok(x, y, z, cs, k), "carry equation")
            need(not table_ok(x, y, z + 1, cs, k), "wrong sum")
            need(not table_ok(x, y, z, cs ^ {1}, k), "wrong carry")
            count += 1
    return count


def acomp(f, g, m):
    a, b = f
    c, d = g
    return (a * c % m, (a * d + b) % m)  # M07


def aval(f, x, m):
    return (f[0] * x + f[1]) % m  # M08


def quotient(x, m, k):
    r, z = 0, 0
    for a in reversed(digits(x, k)):
        t = k * r + a  # M09
        z = k * z + (t // m)  # M10
        r = t % m
    return z, r


def affine(quick):
    count, proper = 0, 0
    for m in range(2, 17):
        aff = list(it.product(range(m), repeat=2))
        value = {h: tuple(aval(h, x, m) for x in range(m)) for h in aff}
        need(len(set(value.values())) == m * m, "distinct affine maps")
        for k in (2, 3, 5, 7):
            for x in range(98):
                need(quotient(x, m, k) == divmod(x, m), "reverse division")
        for h in aff:
            for g in ((0, 1), (1, 0), (1, 1)):
                actual = acomp(h, g, m)
                need(value[actual] == tuple(value[h][i] for i in value[g]), "affine composition")
        for e in aff:
            if acomp(e, e, m) != e:
                continue
            pts = set(value[e])
            step = math.gcd(e[0], m)
            d = m // step
            order = [(e[1] + j * step) % m for j in range(d)]
            need(set(order) == pts and all(value[e][x] == x for x in pts), "idempotent coset")
            local = {h for h in aff if acomp(e, h, m) == h and acomp(h, e, m) == h}
            unit = {h for h in local if len({value[h][x] for x in pts}) == d}  # M11
            iv = {h: g for h in local for g in local if acomp(h, g, m) == e == acomp(g, h, m)}
            need(unit == set(iv), "local units by inverse")
            actions = set()
            translations = set()
            for h in unit:
                image = tuple(order.index(value[h][x]) for x in order)
                actions.add(image)
                slope = h[0] % d
                need(math.gcd(slope, d) == 1, "unit slope")
                need(all((slope * j + image[0]) % d == u for j, u in enumerate(image)), "cyclic action")
                if slope == 1 % d:
                    translations.add(h)
            need(len(actions) == len(unit), "faithful coset restriction")
            for h in unit:
                for g in unit:
                    u = acomp(h, g, m)
                    need(u in unit and value[u] == tuple(value[h][x] for x in value[g]), "pointwise composition")
                    comm = acomp(acomp(u, iv[h], m), iv[g], m)
                    need(comm in translations, "derived subgroup translates")
            for h in translations:
                for g in translations:
                    need(acomp(h, g, m) == acomp(g, h, m), "second derived trivial")
            proper += int(1 < d < m and len(unit) > 1)
            count += 1
    need(proper > 0, "nontrivial proper affine examples")
    return count


def nm(x, y):
    return ((x ^ y) & 1) | ((x & y) & 2)  # M12


def wm(u, v):
    f, n = u
    g, m = v
    vals = tuple(f[x] ^ g[nm(x, n)] for x in range(4))  # M13
    return vals, nm(n, m)


def wreath(quick):
    # Full regular wreath C2 wr (C2 x {0,1}_meet).
    for x, y in it.product(range(4), repeat=2):
        need(nm(x, y) == (x % 2 + y % 2) % 2 + 2 * min(x // 2, y // 2), "regular action")
    mon = list(it.product(it.product(range(2), repeat=4), range(4)))
    prod = {(x, y): wm(x, y) for x in mon for y in mon}
    proper = 0
    count = 0
    for u in mon:
        if prod[u, u] != u:
            continue
        loc = [x for x in mon if prod[u, x] == prod[x, u] == x]
        grp = [x for x in loc if any(prod[x, y] == u == prod[y, x] for y in loc)]
        e = u[1]
        fixed = sorted({nm(x, e) for x in range(4)})  # M14
        ker = [x for x in grp if x[1] == e]
        need({x for x in range(4) if nm(x, e) == x} == set(fixed), "Ne = fixed")
        need(len(grp) == len(ker) * len({x[1] for x in grp}), "kernel fibers")
        phi = {x: tuple(x[0][s] for s in fixed) for x in ker}
        need(len(set(phi.values())) == len(ker), "kernel injection")
        for x, y in it.product(ker, repeat=2):
            z = prod[x, y]
            need(z in ker and phi[z] == tuple(a ^ b for a, b in zip(phi[x], phi[y])), "kernel restriction")
        if e != 2 and len(ker) > 1 and len(grp) > len(ker):
            proper += 1
        count += 1
    need(proper >= 1 and wm(((1, 0, 0, 0), 0), ((1, 0, 0, 0), 0))[0] == (0, 0, 1, 0),
         "non-global fiber action")
    return count


def relprod(a, b, q):
    return frozenset((i, v) for i, j in a for u, v in b if j == u)  # M15


def period(quick):
    count, late = 0, False
    for q in (1, 2, 3):
        dom = list(it.product(range(q), repeat=2))
        ident = frozenset((i, i) for i in range(q))
        for bits in range(1 << len(dom)):
            r = frozenset(t for i, t in enumerate(dom) if bits & (1 << i))
            reached, n, a = {}, 0, ident
            while a not in reached:
                reached[a] = n
                a = relprod(a, r, q)
                if n == 0:
                    need(a == r, "relation identity")
                n += 1
            d = n - reached[a]  # M16
            need(math.factorial(q) % d == 0, "eventual period divides factorial")
            seq = [ident]
            for i in range(2 * q + math.factorial(q)):
                old = seq[-1]
                nxt = relprod(old, r, q)
                ref = {(s, t) for s, t in dom if any((s, j) in old and (j, t) in r for j in range(q))}
                need(nxt == ref, "relation composition")
                seq.append(nxt)
            for i in range(q, 2 * q + 1):
                need(seq[i] <= seq[i + math.factorial(q)], "closed-walk insertion")
            late |= seq[q] != seq[q + math.factorial(q)]
            count += 1
    need(late, "preperiod may exceed Q")
    return count


def arrow(st, a, b):
    # a=0 permits only output zero. a=1 imposes a constraint on the NEXT input.
    p, want = st
    if want >= 0 and want != a:
        return None
    if a == 0 and b != 0:
        return None
    return (p ^ a, b ^ p if a else -1)  # M17


def twopass(w):
    states = set(it.product((0, 1), (-1, 0, 1)))
    left = {(0, -1)}
    right = {s for s in states if s[1] != 1}  # M18
    tail = []
    for a in reversed(w):
        tail.append(right)
        right = {s for s in states if any(arrow(s, a, b) in right for b in (0, 1))}
    out = []
    for a, r in zip(w, reversed(tail)):
        ok = [b for b in (0, 1) if any(arrow(s, a, b) in r for s in left)]  # M19
        need(len(ok) == 1, "unique spliced digit")
        out.append(ok[0])
        left = {arrow(s, a, b) for s in left for b in (0, 1)} - {None}
    return tuple(out)


def trans(quick):
    count = 0
    for n in range(8):
        for w in it.product(range(2), repeat=n):
            full = w + (0,)
            expect = tuple(w[i] * ((sum(w[:i]) % 2) ^ full[i + 1]) for i in range(n))
            need(twopass(w) == expect and twopass(full) == expect + (0,), "bimachine oracle")
            count += 1
    need(twopass((1, 0))[0] != twopass((1, 1))[0], "lookahead necessary")
    return count


def flip(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i + 1:]) % 2


def pmul(p, q):
    return tuple(q[j] for j in p)  # M20


def bitop(x, y, k, both):
    p, s = 1, 0
    while x or y:
        x, a = divmod(x, k)
        y, b = divmod(y, k)
        v = bool(a and b) if both else bool(a or b)  # M21
        s += p * int(v)
        p *= k
    return s


def c_eq(ins, out, k, mt):
    active = [(h, x) for h, x in enumerate(ins) if x]
    rhs = [0] * len(mt)
    for t, z in enumerate(out):
        if z:
            for h, x in active:
                g = mt[t][h]  # M22
                hit = bitop(z, x, k, True)
                rhs[g] = bitop(rhs[g], hit, k, False)
    return all(y == bitop(int(g == 0), k * v, k, False) for g, (y, v) in enumerate(zip(out, rhs)))  # M23


def witness(cols, k, perms, ix):
    xs = [0] * 60
    ys = [0] * 60
    power, live = 1, {perms[0]}
    for col in cols + [{}]:
        for t in live:
            ys[ix[t]] += power
        for h, dig in col.items():
            xs[h] += dig * power
        # Tuples encode the images of points under the prefix, then the new letter.
        live = {tuple(perms[h][t[j]] for j in range(5)) for t in live for h, v in col.items() if v}
        power *= k
    return xs, ys


def runs(quick):
    pp = [p for p in it.permutations(range(5)) if flip(p) == 0]
    ix = {p: j for j, p in enumerate(pp)}
    need(len(pp) == 60 and pp[0] == tuple(range(5)), "alternating group alphabet")
    mt = [[ix[pmul(p, q)] for q in pp] for p in pp]
    inv = [next(h for h, q in enumerate(pp) if tuple(q[p[i]] for i in range(5)) == pp[0]) for p in pp]
    count = 0
    for k in (2, 3):
        for a, b in it.product(range(k), repeat=2):
            need(bitop(a, b, k, True) == int(a * b != 0), "digitwise intersection")
            need(bitop(a, b, k, False) == int(a + b != 0), "digitwise union")
        for p, q in it.product(range(60), repeat=2):
            if quick and p > 6:
                continue
            x, y = witness([{p: 1}, {inv[q]: 1}], k, pp, ix)
            need(c_eq(x, y, k, mt), "run for inverse suffix")
            need((y[0] // (k * k) == 1) == (p == q), "separating suffix")
            count += 1
        for cols in [[], [{}], [{0: 1}, {}, {7: 1}],
                     [{3: k - 1, 6: 1}, {4: k - 1, 8: k - 1}, {0: 1, 11: 1}],
                     [{i: 1 + i % (k - 1) for i in range(60)}, {4: 1, 7: 1}]]:
            x, y = witness(cols, k, pp, ix)
            need(c_eq(x, y, k, mt), "total run including overlaps")
            for i in range(60):
                z = y[:]
                z[i] += k ** (len(cols) + 2)
                need(not c_eq(x, z, k, mt), "spurious state after end")
                z[i] = y[i] + 1
                need(not c_eq(x, z, k, mt), "wrong low coordinate")
            count += 1
    return count


def changes(x, k):
    old, n = x % k, 0
    while x:
        x //= k
        nxt = x % k
        n += int(old != nxt)  # M24
        old = nxt
    return n


def calc(x, y, k, sub):
    if sub and x < y:
        return 0  # M25
    z, h, p = 0, 0, 1
    while x or y or h:
        x, a = divmod(x, k)
        y, b = divmod(y, k)
        col = a - b - h if sub else a + b + h  # M26
        dig = col % k
        h = int(col < 0) if sub else col // k  # M27
        z += dig * p
        p *= k
    return z


def variation(quick):
    count = 0
    for k in (2, 3, 5, 7):
        for i in range(1, 16):
            a = k ** (2 * i)
            q, r = divmod(a, k + 1)
            need(q == (k - 1) * sum(k ** (2 * j) for j in range(i)) and r == 1, "obstruction division")
            need(changes(q, k) == 2 * i - 1, "obstruction digit changes")
        xs = sorted(set(range(32 if quick else 150)) | {k ** j + v for j in range(1, 13) for v in (-1, 0, 1)})
        for x in xs:
            d = digits(x, k)
            ref = sum(a != b for a, b in zip(d, d[1:] + [0]))
            need(changes(x, k) == ref and changes(x // k, k) <= ref, "digit-count convention and drop")
            for y in xs:
                u, v = calc(x, y, k, False), calc(x, y, k, True)
                need((u, v) == (x + y, max(0, x - y)), "arithmetic oracle")
                # Check the stronger intermediate bound from the number of pair intervals.
                a, b = digits(x, k), digits(y, k)
                end = max(len(a), len(b)) + 1
                pairs = list(zip(a + [0] * (end - len(a)), b + [0] * (end - len(b))))
                breaks = sum(i != j for i, j in zip(pairs, pairs[1:]))
                bound = 2 * (changes(x, k) + changes(y, k)) + 1
                need(max(changes(u, k), changes(v, k)) <= 2 * breaks + 1 <= bound, "interval bound")
                count += 1
    return count


def extra(quick):
    # Numeric block test independent of automata sizes; includes empty input.
    count = 0
    for k in (2, 3, 5, 7):
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
            if k % p == 0:
                continue
            a = next(j for j in range(1, p) if pow(k, j, p) == 1)
            valn, step = 0, k ** a
            for n in range(2 * p + 1):
                need(valn % p == n % p, "cyclic test")
                valn = valn * step + 1  # M28
                count += 1
    # Every surjecting subsemigroup of the 8-element rectangular group.
    S = list(it.product(range(2), repeat=3))
    def sm(x, y):
        return (x[0], x[1] ^ y[1], y[2])  # M29
    need(sm((0, 1, 1), (1, 1, 0)) == (0, 0, 0), "rectangular group law")
    sub = 0
    for bits in range(1, 1 << len(S)):
        ss = {g for i, g in enumerate(S) if bits & (1 << i)}
        if len({g[1] for g in ss}) != 2 or any(sm(g, h) not in ss for g in ss for h in ss):
            continue
        ideals = [{a} | {sm(x, a) for x in ss} | {sm(a, x) for x in ss}
                  | {sm(sm(x, a), y) for x in ss for y in ss} for a in ss]
        I = min(ideals, key=len)
        need(all(I <= J for J in ideals), "minimal ideal")
        for e in I:
            if sm(e, e) != e:
                continue
            loc = {sm(sm(e, a), e) for a in I}
            need({a[1] for a in loc} == {0, 1}, "local surjection")
            need(all(any(sm(a, b) == e == sm(b, a) for b in loc) for a in loc), "eIe group")
        sub += 1
    need(sub > 0, "surjective semigroups")
    return count, sub


suites = {
    "radix": radix, "affine": affine, "wreath": wreath, "period": period,
    "trans": trans, "runs": runs, "variation": variation, "extra": extra,
}


# Each substitution changes one algorithmic line, not an expected output or a test condition.
mutations = [
    ("radix", "a == b", "a != b"),
    ("radix", "b * k ** i", "k ** i"),
    ("radix", "+ int(n in cs)", "- int(n in cs)"),
    ("radix", "n + 1", "n"),
    ("radix", " != ", " == "),
    ("radix", "min(occ)", "max(occ)"),
    ("affine", "a * d + b", "a * b + d"),
    ("affine", "+ f[1]", "+ 0"),
    ("affine", "k * r + a", "r + a"),
    ("affine", "t // m", "t % m"),
    ("affine", " == d", " <= d"),
    ("wreath", "x ^ y", "x | y"),
    ("wreath", "g[nm(x, n)]", "g[x]"),
    ("wreath", "{nm(x, e) for x in range(4)}", "set(range(4))"),
    ("period", "j == u", "i == u"),
    ("period", "n - reached[a]", "n - reached[a] + 1"),
    ("trans", "p ^ a", "p"),
    ("trans", "s[1] != 1", "s[1] != 0"),
    ("trans", "for s in left", "for s in states"),
    ("runs", "q[j] for j in p", "p[j] for j in q"),
    ("runs", "bool(a and b)", "bool(a or b)"),
    ("runs", "mt[t][h]", "mt[h][t]"),
    ("runs", "k * v", "v"),
    ("variation", "old != nxt", "old == nxt"),
    ("variation", "return 0", "return 1"),
    ("variation", "a - b - h", "a - b"),
    ("variation", "else col // k", "else 0"),
    ("extra", "step + 1", "step + 2"),
    ("extra", "x[1] ^ y[1]", "x[1] & y[1]"),
]


def selftest():
    with open(__file__, "rb") as fp:
        source = fp.read()
    lines = source.decode("ascii").splitlines(True)
    need(b"\r" not in source and source.endswith(b"\n") and not source.startswith(b"#!"), "file format")
    need(max(len(s.rstrip("\n")) for s in lines) <= 115, "line width")
    tree = ast.parse(source)
    need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "exact source")
    need(not any(isinstance(n, ast.Constant) and type(n.value) is float for n in ast.walk(tree)), "literals")
    with tempfile.TemporaryDirectory() as tmp:
        for j, (suite, before, after) in enumerate(mutations, 1):
            tag = "# M%02d" % j
            indices = [i for i, line in enumerate(lines) if line.rstrip().endswith(tag)]
            need(len(indices) == 1 and lines[indices[0]].count(before) == 1, "mutation anchor " + tag)
            i = indices[0]
            mutant = lines[:]
            mutant[i] = lines[i].replace(before, after)
            need(sum(a != b for a, b in zip(lines, mutant)) == 1, "one physical change")
            path = os.path.join(tmp, "m%02d.py" % j)
            with open(path, "wb") as fp:
                fp.write("".join(mutant).encode("ascii"))
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                cmd = [sys.executable] + flags + [path, "--probe", suite]
                cp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
                expected = ("FAIL " + suite + ": ").encode("ascii")
                detail = "%s %d %r %r" % (tag, cp.returncode, cp.stdout[:110], cp.stderr[:140])
                need(cp.returncode == 1 and not cp.stderr and cp.stdout.startswith(expected), detail)
    print("mutants=%d semantic kills=%d modes=2 child_stderr=empty" % (len(mutations), 2 * len(mutations)))


def main():
    args = sys.argv[1:]
    name = "selftest"
    try:
        if args:
            need(len(args) == 2 and args[0] == "--probe" and args[1] in suites, "arguments")
            name = args[1]
            suites[name](True)
            return 0
        for name, suite in suites.items():
            answer = suite(False)
            print(name + "=" + str(answer))
        name = "selftest"
        selftest()
        print("OK")
        return 0
    except Failure as ex:
        print("FAIL " + name + ": " + str(ex))
        return 1


if __name__ == "__main__":
    sys.exit(main())
