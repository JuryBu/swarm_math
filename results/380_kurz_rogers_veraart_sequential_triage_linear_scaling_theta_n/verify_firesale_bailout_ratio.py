import ast
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, tag):
    if not ok:
        raise ValueError("FAIL: " + tag)


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), Q(0))


def solve(mat, vec):
    n = len(mat)
    a = [list(map(Q, row)) + [Q(v)] for row, v in zip(mat, vec)]
    for k in range(n):
        j = next((j for j in range(k, n) if a[j][k]), None)
        if j is None:
            return None
        a[k], a[j] = a[j], a[k]
        inv = Q(1, a[k][k])
        a[k] = [x * inv for x in a[k]]
        for j in range(n):
            if j != k and a[j][k]:
                z = a[j][k]
                a[j] = [x - z * y for x, y in zip(a[j], a[k])]
    return tuple(row[-1] for row in a)


class Network:
    def __init__(self, c, cash, flows, assets, a=1, b=1):
        self.c = tuple(map(Q, c))
        self.e = tuple(map(Q, cash))
        self.a, self.b = Q(a), Q(b)
        self.assets = assets
        self.n = len(c)
        self.ix = tuple(range(self.n))
        self.full = (1 << self.n) - 1
        self.mat = [[Q(0) for _ in c] for _ in c]
        for debtor, creditor, amount in flows:
            self.mat[creditor][debtor] = Q(amount, self.c[debtor])
        for j in self.ix:
            check(sum(row[j] for row in self.mat) <= 1, "column")
        self.data = {}
        for mask in range(self.full + 1):
            self.data[mask] = self.make(mask)
        check(self.fixed(tuple(Q(0) for _ in c), 0), "par")

    def make(self, mask):
        ids = [i for i in self.ix if mask & (1 << i)]
        outside = [i for i in self.ix if i not in ids]
        w = list(self.e)
        for hold, threshold, floor in self.assets:
            vol = sum(hold[i] for i in ids)
            price = floor if vol > threshold else 1
            w = [v + price * q for v, q in zip(w, hold)]
        rhs = [self.a * w[i] + self.b * sum(self.mat[i][j] * self.c[j]
               for j in outside) for i in ids]
        mat = [[Q(i == j) - self.b * self.mat[i][j] for j in ids] for i in ids]
        p0 = list(self.c)
        sol = solve(mat, rhs)
        check(sol is not None, "sample singular beyond solver scope")
        for i, v in zip(ids, sol):
            p0[i] = v
        base = tuple(w[i] + dot(self.mat[i], p0) for i in self.ix)
        rows = [[Q(i == j) for j in self.ix] for i in self.ix]
        for j in ids:
            dv = solve(mat, [self.a * (i == j) for i in ids])
            for i in self.ix:
                rows[i][j] += sum(self.mat[i][k] * v for k, v in zip(ids, dv))
        return ids, rows, base

    def fixed(self, s, mask):
        ids, rows, base = self.data[mask]
        for i in self.ix:
            resources = base[i] + dot(rows[i], s)
            if (resources < self.c[i]) != (i in ids):
                return False
        return True

    def safe(self, s, required):
        return not any(self.fixed(s, m) for m in range(1, self.full + 1)
                       if m & required)

    def rows(self):
        return {m: [(r[i], self.c[i] - base[i]) for i in ids]
                for m, (ids, r, base) in self.data.items() if m}

    def sequential(self):
        # dp[u] is the optimum with complement of u already secured.
        rr = self.rows()
        need = {}
        for m, alternatives in rr.items():
            for i in self.ix:
                if m & (1 << i):
                    costs = [Q(0) if t <= 0 else Q(t, row[i])
                             for row, t in alternatives if t <= 0 or row[i] > 0]
                    need[m, i] = min(costs)
        dp = {0: Q(0)}
        for u in range(1, self.full + 1):
            options = []
            for i in self.ix:
                bit = 1 << i
                if u & bit:
                    costs = [v for (m, j), v in need.items()
                             if i == j and (m & u) == m]
                    options.append(max(costs) + dp[u ^ bit])
            dp[u] = min(options)
        return dp[self.full]

    def prescribed(self, order):
        u, out = self.full, []
        for i in order:
            thresholds = []
            for m, disj in self.rows().items():
                if m & (1 << i) and m & u == m:
                    thresholds.append(min(Q(0) if t <= 0 else Q(t, v[i])
                                          for v, t in disj if t <= 0 or v[i]))
            out.append(max(thresholds))
            u ^= 1 << i
        return sum(out)

    def joint_vertex(self):
        rr = self.rows()
        faces = [(tuple(Q(i == j) for j in self.ix), Q(0)) for i in self.ix]
        for disj in rr.values():
            faces.extend((tuple(r), t) for r, t in disj)
        faces = sorted(set(faces))
        best = None
        for face in itertools.combinations(faces, self.n):
            x = solve([r for r, t in face], [t for r, t in face])
            if x is None or min(x) < 0 or (best is not None and sum(x) >= best):
                continue
            if all(any(dot(r, x) >= t for r, t in disj) for disj in rr.values()):
                best = sum(x)
        return best


def sparse(n, vals):
    return tuple(Q(vals.get(i, 0)) for i in range(n))


def gates(r, eta, pad=0):
    # Targets 0..r-1; gate of target j at r+j-1.
    n = 2 * r - 1 + pad
    h = 4 * r
    c = [h] * r + [h + eta] * (r - 1) + [0] * pad
    e = [h - 1] + [0] * (n - 1)
    flows = [(j, j - 1, h) for j in range(1, r)]
    assets = [(sparse(n, {r - 1: 1}), 0, 0)]
    for j in range(1, r):
        g = r + j - 1
        assets.append((sparse(n, {j: h - 1, g: eta}), h - 1, 0))
        assets.append((sparse(n, {g: h, j - 1: eta}), h, 0))
    return Network(c, e, flows, assets)


def pair():
    rho = Q(9, 10)
    fs = [(sparse(2, {0: 1 - rho, 1: 1 - rho}), 0, 0)]
    return Network([1, 1], [0, 0], [(0, 1, rho), (1, 0, rho)], fs)


def source():
    # Table in Kurz section 7.3; second asset is always at par.
    return Network([9, 16, 9], [0, 9, 0], [(0, 2, 9), (1, 0, 6),
                   (1, 2, 9), (2, 1, 6)], [((2, 1, 0), 0, Q(1, 2)),
                   ((1, 0, 0), 0, 1)], Q(9, 10), Q(1, 4))


def boundary(r, q, pad, full):
    net = gates(r, q, pad)
    n = net.n
    joint = sparse(n, dict([(r - 1, 1)] + [(i, q) for i in range(r, 2 * r - 1)]))
    check(net.safe(joint, net.full), "joint-fixed")
    for i in range(r - 1, 2 * r - 1):
        bad = list(joint)
        bad[i] -= min(q, Q(1, 8))
        check(not net.safe(bad, net.full), "joint-face")
    order = [0]
    for j in range(1, r):
        order.extend([r + j - 1, j])
    order.extend(range(2 * r - 1, n))
    s = [Q(0)] * n
    mask = 0
    for i in order:
        s[i] = 1 if i < r else q if i < 2 * r - 1 else 0
        mask |= 1 << i
        check(net.safe(s, mask), "prefix")
        if i < r:
            s[i] -= Q(1, 10)
            check(not net.safe(s, mask), "prefix-cut")
            s[i] += Q(1, 10)
    if full:
        check(net.sequential() == r + (r - 1) * q, "dp")
    if n == 3:
        check(net.joint_vertex() == 1 + q, "gate-joint-lp")
    return Q(sum(s), sum(joint))


def direct_three(s):
    # Independent nonlinear evaluation for H=8 and eta=1/4.
    valid = []
    for m in range(8):
        t1, t2, gate = (bool(m & j) for j in (1, 2, 4))
        za = int(not (t2 and gate))
        zc = int(not (t1 and gate))
        tail = (7 * za) + int(not t2) + s[1]
        receipt = tail if t2 else 8
        head = 7 + Q(zc, 4) + s[0] + receipt
        key = 8 * zc + Q(za, 4) + s[2]
        if (head < 8, tail < 8, key < Q(33, 4)) == (t1, t2, gate):
            valid.append(m)
    return valid


def identities():
    # Coefficient certificates for (1+u^2)-2u=(1-u)^2 and
    # 1-b^2+ab-a=(1-b)(1+b-a). Also run exact rational cases.
    def mult(p, q):
        d = {}
        for (i, j), v in p.items():
            for (k, l), w in q.items():
                vkey = i + k, j + l
                d[vkey] = d.get(vkey, 0) + v * w
        return {k: v for k, v in d.items() if v}
    v = {(0, 0): 1, (0, 1): -1}
    check(mult(v, v) == {(0, 0): 1, (0, 1): -2, (0, 2): 1}, "sos")
    check(mult(v, {(0, 0): 1, (0, 1): 1, (1, 0): -1}) ==
          {(0, 0): 1, (0, 2): -1, (1, 0): -1, (1, 1): 1}, "delta")
    for u in (Q(1, 10), Q(1, 2), Q(1)):
        for x, y in ((2, 3), (1, 0), (0, 1), (9, 9)):
            extra = min(u * y, Q(x, u))
            check(2 * extra <= x + y, "two-bank-bound")
    check(499 * 2 - 839 == 159 and 839 - 499 == 340, "cross")


def base(quick):
    identities()
    two = pair()
    j, s = two.joint_vertex(), two.sequential()
    check((j, s) == (Q(1, 5), Q(29, 100)), "pair-exact")
    h = Network([1, Q(1, 2)], [0, 0], [(0, 1, 1), (1, 0, Q(1, 2))],
                [((Q(1, 2), 0), 0, Q(1, 2))], Q(1, 2), Q(1, 2))
    check((h.joint_vertex(), h.sequential()) == (Q(3, 8), Q(1, 2)), "half")
    ex = source()
    check(ex.sequential() == Q(2517, 914), "published-seq")
    check(ex.joint_vertex() == Q(1497, 914), "published-joint")
    check(boundary(2, Q(1, 4), 0, True) == Q(9, 5), "strict-witness")
    three = gates(2, Q(1, 4))
    six = tuple(three.prescribed(pi) for pi in itertools.permutations(three.ix))
    check(six == (9, Q(9, 4), 8, 8, Q(37, 4), Q(37, 4)), "six-orders")
    mask_tests = [((0, 0, 0), [0, 2, 7]), ((1, 0, 0), [0, 2, 6]),
                  ((1, 0, Q(1, 4)), [0, 2]), ((0, 1, Q(1, 4)), [0])]
    for v, expected in mask_tests:
        check([m for m in range(8) if three.fixed(v, m)] == expected, "fixed-list")
    sample = [Q(0), Q(1, 8), Q(1, 4), Q(1), Q(8)]
    for v in itertools.product(sample, repeat=3):
        found = [m for m in range(8) if three.fixed(v, m)]
        check(found == direct_three(v), "independent-original-map")
    if quick:
        return
    for r, pad in [(2, 1), (3, 0), (3, 1), (4, 0)]:
        rat = boundary(r, Q(1, 8), pad, True)
        check(rat == Q(r + Q(r - 1, 8), 1 + Q(r - 1, 8)), "family")
        print("n=%d ratio=%s fixed-point/prefix/optimum PASS" % (2 * r - 1 + pad, rat))
    print("n=2 reference 4/3 and 29/20; n=3 reference 839/499 and new 9/5 PASS")
    print("universal identities PASS; exact R3 not certified")


def mutations():
    return [
        ("int(not (t2 and gate))", "int(not (t2 or gate))"),
        ("tail if t2 else 8", "8 if t2 else tail"),
        ("vol > threshold", "vol >= threshold"),
        ("self.mat[creditor][debtor] = ", "self.mat[debtor][creditor] = "),
        ("self.a * (i == j)", "self.b * (i == j)"),
        ("resources < self.c[i]", "resources <= self.c[i]"),
        ("need[m, i] = min(costs)", "need[m, i] = max(costs)"),
        ("options.append(max(costs) + dp[u ^ bit])", "options.append(min(costs) + dp[u ^ bit])"),
        ("dp[u] = min(options)", "dp[u] = max(options)"),
        ("dot(r, x) >= t", "dot(r, x) > t"),
        ("{g: h, j - 1: eta}", "{g: h, j: eta}"),
        ("assets = [(sparse(n, {r - 1: 1}), 0, 0)]",
         "assets = [(sparse(n, {r - 1: 1}), 0, 1)]"),
        ("(0, 1): -2, (0, 2): 1", "(0, 1): -1, (0, 2): 1"),
        ("(1, 0): -1, (1, 1): 1", "(1, 0): -1, (1, 1): -1"),
        ("(1, 2, 9), (2, 1, 6)", "(1, 2, 8), (2, 1, 6)"),
    ]


def modes(p, arg):
    opt_hi = ["-O"] * max(1, sys.flags.optimize)
    return [[sys.executable, "-B", "-S"] + opt + [str(p), arg] for opt in ([], opt_hi)]


def check_hygiene(raw):
    check(not raw.startswith(b"#!"), "no-shebang")
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "source-format")
    check(max(map(len, raw.splitlines())) <= 115, "line-width")
    tree = ast.parse(raw.decode("ascii"), feature_version=(3, 9))
    ok_const = (int, str, bytes, bool, type(None))
    bad_names = {"flo" + "at"}
    bad_attrs = {"bit_" + "count", "write_" + "text"}
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Div, ast.Assert)), "source-ast")
        if isinstance(node, ast.Constant):
            check(type(node.value) in ok_const, "const-type")
        if isinstance(node, ast.Name):
            check(node.id not in bad_names, "banned-name")
        if isinstance(node, ast.Attribute):
            check(node.attr not in bad_attrs, "banned-attr")


def mutate():
    path = Path(__file__).resolve()
    original = path.read_bytes()
    check_hygiene(original)
    text = original.decode("ascii")
    production, mark, tail = text.partition("\ndef mutations():")
    check(bool(mark), "section")
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp).joinpath("probe.py")
        f.write_bytes(original)
        env = dict(os.environ, PYTHONIOENCODING="ascii", PYTHONUTF8="0")
        def run():
            return [subprocess.run(cmd, capture_output=True, env=env, check=False)
                    for cmd in modes(f, "--quick")]
        check(all((r.returncode, r.stdout, r.stderr) == (0, b"", b"") for r in run()), "baseline")
        for k, (old, new) in enumerate(mutations()):
            check(production.count(old) == 1, "unique-%d" % k)
            variant = production.replace(old, new) + mark + tail
            ast.parse(variant, feature_version=(3, 9))
            f.write_bytes(variant.encode("ascii"))
            for r in run():
                err_lines = r.stderr.splitlines()
                check(r.returncode == 1 and not r.stdout and bool(err_lines)
                      and err_lines[-1].startswith(b"ValueError: FAIL: "),
                      "mutant-%d" % k)
    print("%d physical mutants rejected in both modes; pristine controls passed" % len(mutations()))


if __name__ == "__main__":
    check_hygiene(Path(__file__).resolve().read_bytes())
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:] == ["--quick"]:
        base(True)
    else:
        check(not sys.argv[1:], "arguments")
        base(False)
