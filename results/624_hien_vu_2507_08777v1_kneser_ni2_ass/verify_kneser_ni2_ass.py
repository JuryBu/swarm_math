"""Finite audits for closed neighborhood ideals of Kneser graphs. Offline Python 3.9+."""
import argparse
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def check(ok, name):
    if not ok:
        raise Failed(name)


def pc(x):
    return bin(x).count("1")


def members(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


def adjsets(n, k):
    vertices = list(itertools.combinations(range(n), k))  # @01
    m = len(vertices)
    check(m == math.comb(n, k), "vertex cardinality")
    ground = [sum(1 << a for a in v) for v in vertices]  # @02
    check(all(pc(v) == k for v in ground), "set weights")
    check(sum(ground) == math.comb(n - 1, k - 1) * ((1 << n) - 1), "point balance")
    rows = []
    for i, a in enumerate(ground):
        row = 1 << i  # @03
        for j, b in enumerate(ground):
            if not (a & b):  # @04
                row |= 1 << j  # @05
        rows.append(row)
    d = math.comb(n - k, k) if n >= 2 * k else 0  # @06
    check(all(pc(r) == d + 1 for r in rows), "regular closed rows")
    check(all((r >> i) & 1 for i, r in enumerate(rows)), "closed diagonal")
    return ground, rows


def socle(rows, u):
    """Return membership and bit mask of successful variable multiples."""
    full = (1 << len(rows)) - 1
    hit = 0
    inside = False
    for i, a in enumerate(rows):
        for b in rows[i:]:  # @07
            double = a & b  # @08
            missing = (a | b) & ~u  # @09
            if not missing and not double:  # @10
                inside = True
                hit = full  # @11
            elif not missing and pc(double) == 1:  # @12
                hit |= double  # @13
            elif not double and pc(missing) == 1:  # @14
                hit |= missing  # @15
    return inside, hit


def naive(rows, u):
    m = len(rows)
    rowbits = [tuple((a >> j) & 1 for j in range(m)) for a in rows]
    products = {tuple(x + y for x, y in zip(a, b)) for a in rowbits for b in rowbits}
    def inside(q):
        return any(all(x <= y for x, y in zip(t, q)) for t in products)
    base = tuple((u >> j) & 1 for j in range(m))
    flags = sum(1 << j for j in range(m)
                if inside(tuple(x + int(h == j) for h, x in enumerate(base))))
    return inside(base), flags


def signatures(v, rows, n, k):
    m = len(v)
    local = [[] for _ in rows]
    compat = [0] * m
    hist = {}
    disjoint_pairs = 0
    for i, a in enumerate(rows):
        for j in range(i, m):  # @16
            b = rows[j]
            size = pc(a & b)  # @17
            ov = pc(v[i] & v[j])  # @18
            outside = n - 2 * k + ov  # @19
            co = math.comb(outside, k) if outside >= k else 0  # @20
            expected = co + (1 if i == j else 2 if ov == 0 else 0)  # @21
            check(size == expected, "closed intersection formula")
            hist[size] = hist.get(size, 0) + 1  # @22
            if size:
                compat[i] |= 1 << j  # @23
                compat[j] |= 1 << i  # @24
            else:
                disjoint_pairs += 1  # @25
            if size == 1:  # @26
                t = (a & b).bit_length() - 1  # @27
                local[t].append((i, j))
    check(sum(hist.values()) == m * (m + 1) // 2, "all unordered products")
    check(disjoint_pairs == hist.get(0, 0), "disjoint block")
    for i, c in enumerate(compat):
        check(all(bool(c & (1 << j)) == bool(rows[i] & b) for j, b in enumerate(rows)), "compatibility")
    s = n - 2 * k
    if 0 < s < k:
        eta = math.comb(n - k, k) * math.comb(k, s) // 2  # @28
    else:
        eta = 1 if n < 2 * k else 0  # @29
    check(all(len(p) == eta for p in local), "singleton count per vertex")
    for t, pairs in enumerate(local):
        check(all((rows[i] & rows[j]) == 1 << t for i, j in pairs), "witness index")
    return compat, local, disjoint_pairs, eta


def obstruction(n, k, v, rows, compat, local):
    """Test all ordered disjoint centers and every one-missed-point cut."""
    s = n - 2 * k
    m = len(v)
    full = (1 << n) - 1
    anchors = 0
    cuts = 0
    rejected = 0
    for i, a in enumerate(v):
        for j in members(rows[i] ^ (1 << i)):  # @30
            b = v[j]
            check(not a & b, "anchor separation")
            anchors += 1  # @31
            group = 0
            for t in members(rows[i] ^ (1 << i)):
                z = v[t]
                missed = b & ~z  # @32
                if pc(missed) != 1:  # @33
                    continue
                group += 1  # @34
                comp = full ^ z  # @35
                check(pc(comp) == k + s and (a & comp) == a and (b & comp) == missed, "cut geometry")
                for h, l in local[t]:
                    cand = v[h] | v[l]  # @36
                    check(cand == comp, "full complement forced")
                    bad = h if (v[h] & missed) else l  # @37
                    check((v[bad] & b) == missed, "one point")
                    check(not (rows[bad] & rows[j]), "direct impossible product")
                    check(not ((compat[j] >> h) & (compat[j] >> l) & 1), "both compatible")
                    rejected += 1  # @38
            check(group == k * s, "all anchored cuts")
            cuts += group  # @39
    check(anchors == m * math.comb(n - k, k), "all ordered anchors")
    check(cuts == anchors * k * s, "all cuts")
    check(rejected == cuts * len(local[0]), "complete pair exhaustion")
    return anchors, cuts, rejected


def audit():
    # Test optimized colon bits against the definition, including non-witnesses.
    tests = 0
    for n, k in [(3, 2), (2, 1), (3, 1), (4, 2)]:
        _, rows = adjsets(n, k)
        for u in range(1 << len(rows)):
            check(socle(rows, u) == naive(rows, u), "all support exponent oracle")
            tests += 1
    check(tests == 84, "small support count")
    ans = ["support_oracle=" + str(tests)]
    for n, k in [(3, 2), (4, 3), (2, 1), (4, 2), (5, 2), (6, 2), (7, 3), (8, 3), (9, 4), (10, 4)]:
        v, rows = adjsets(n, k)
        c, pairs, zero, eta = signatures(v, rows, n, k)
        top = (1 << len(v)) - 1
        u = 1 if n < 2 * k else top
        inside, hit = socle(rows, u)
        status = inside, pc(hit)
        expected = ((False, len(v)) if n < 2 * k or (k >= 2 and n == 3 * k - 1)
                    else (True, len(v)) if zero else (False, 0))
        check(expected == status, "socle probe")
        extra = ()
        if 2 * k < n < 3 * k - 1:
            check(zero > 0 and eta > 0, "critical cells")
            extra = obstruction(n, k, v, rows, c, pairs)
        cols = (n, k, len(v), zero, eta, int(inside), pc(hit)) + extra
        ans.append(" ".join(map(str, cols)))
    return "\n".join(ans)


# Each pair targets a distinct physical line of the mathematical implementation.
CHANGES = [
    ("range(n)", "range(n - 1)"), ("1 << a", "1 << (a + 1)"), ("1 << i", "0"),
    ("not (a & b)", "bool(a & b)"), ("1 << j", "1 << i"), ("n >= 2 * k", "n > 2 * k"),
    ("rows[i:]", "rows[i + 1:]"), ("a & b", "a | b"), ("(a | b)", "(a & b)"),
    ("not missing and not double", "not missing or not double"), ("hit = full", "hit = 0"),
    ("pc(double) == 1", "pc(double) == 2"), ("hit |= double", "hit |= 0"),
    ("pc(missing) == 1", "pc(missing) == 2"), ("hit |= missing", "hit |= 0"),
    ("range(i, m)", "range(i + 1, m)"), ("pc(a & b)", "pc(a | b)"),
    ("v[i] & v[j]", "v[i] | v[j]"), ("+ ov", "+ k"), ("outside >= k", "outside > k"),
    ("2 if ov", "1 if ov"), ("+ 1", "+ 2"), ("1 << j", "1 << i"), ("1 << i", "1 << j"),
    ("+= 1", "+= 2"), ("size == 1", "size == 0"), (".bit_length() - 1", ".bit_length() - 2"),
    ("math.comb(k, s)", "math.comb(k - 1, s)"), ("n < 2 * k", "n <= 2 * k"),
    ("rows[i] ^ (1 << i)", "rows[i]"), ("+= 1", "+= 2"), ("b & ~z", "b & z"),
    ("!= 1", "== 1"), ("+= 1", "+= 2"), ("full ^ z", "full | z"), ("v[h] | v[l]", "v[h] & v[l]"),
    ("if (v[h] & missed)", "if not (v[h] & missed)"), ("+= 1", "+= 2"), ("+= group", "+= 1"),
]


def mutate():
    fn = pathlib.Path(__file__)
    lines = fn.read_bytes().decode("ascii").splitlines(keepends=True)
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    env = dict(os.environ)
    env["NI2_CHILD_FLAGS"] = str((1, 1, sys.flags.optimize))
    with tempfile.TemporaryDirectory() as folder:
        file = pathlib.Path(folder, "case.py")
        for seq, (old, new) in enumerate(CHANGES, 1):
            mark = "# @%02d" % seq
            ids = [i for i, line in enumerate(lines) if line.rstrip().endswith(mark)]
            check(len(ids) == 1, "mutation location")
            i = ids[0]
            check(lines[i].count(old) == 1, "mutation operand")
            mod = lines.copy()
            mod[i] = mod[i].replace(old, new)
            file.write_bytes("".join(mod).encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [str(file)], env=env, capture_output=True)
            check(p.returncode == 3 and p.stdout.startswith(b"REJECT ") and not p.stderr,
                  "mutant %02d not killed cleanly: %s %r %r" % (seq, p.returncode, p.stdout[:80], p.stderr[:80]))
    print("physical_math_mutations=%d/%d" % (len(CHANGES), len(CHANGES)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    expected = os.environ.get("NI2_CHILD_FLAGS")
    if expected:
        actual = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if str(actual) != expected:
            print("FLAGS MISMATCH")
            return 7
    try:
        print(audit())
        if args.mutate:
            mutate()
        return 0
    except Failed as exc:
        print("REJECT " + str(exc))
        return 3


if __name__ == "__main__":
    sys.exit(main())
