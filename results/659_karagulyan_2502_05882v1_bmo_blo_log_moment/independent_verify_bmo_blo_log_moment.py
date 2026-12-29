"""Offline mathematical referee checks. Run normally, or with --mutate. Python 3.9+."""
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, label):
    if not ok:
        raise ValueError(label)


def mean(xs):
    return Q(sum(xs), len(xs))


def mono_interval(a, n, level, inward):
    # On [a,a*2**n] the tent is affine in log2(x) if the interval stays on one limb.
    b = 2 ** n
    if inward:
        ck(Q(1, 2 ** level) <= a < b * a <= 1, "inward-limb")
    else:
        ck(1 <= a < b * a <= 2 ** level, "outward-limb")
    # In t=x/a coordinates: mean(log2(t)) = m-u, u=1/ln(2).
    # Integral of log2(t)-(m-u) has primitive P(t)=t*(log2(t)-m).
    # z=2**m/e is the unique zero; P(z)=-z*u. Exact coordinates use basis (1,z*u).
    m = Q(b * n, b - 1)
    pa, pb, pz = (-m, 0), (b * (n - m), 0), (0, -1)
    exact = tuple(Q(x + y - 2 * z, b - 1) for x, y, z in zip(pa, pb, pz))
    # Independent one-sided formula: twice the lower part, integrating m-u-log2(t).
    other = (-2 * m * Q(1, b - 1), Q(2, b - 1))
    ck(exact == other, "split-area")
    ck(FIXED[n] == (m, *exact), "interval-reference")
    return (m, *exact)


FIXED = {1: (2, -4, 2), 2: (Q(8, 3), Q(-16, 9), Q(2, 3)), 3: (Q(24, 7), Q(-48, 49), Q(2, 7))}


def tents():
    count = 0
    for n in FIXED:
        for a in (Q(1), Q(2), Q(3), Q(5, 2)):
            mono_interval(a, n, 7, False)
            mono_interval(Q(1, a * 2 ** n), n, 7, True)
            count += 2
    for N in range(1, 17):
        # [-1,1] includes the core cutoff. m=N-(1-a)*u and z=exp(a-1), a=2**(-N).
        # On [a,1] primitive of F-m is P(t)=t*(N+log2(t)-m-u).
        # Coordinates in (1,u,z*u). Below a, F is zero. Use evenness.
        a = Q(1, 2 ** N)
        neg_flat = (a * N, a * (a - 1), 0)
        prim_a = (-a * N, -a * a, 0)
        prim_1 = (0, -a, 0)
        prim_z = (0, 0, -1)
        lower = tuple(f + b - z for f, b, z in zip(neg_flat, prim_a, prim_z))
        upper = tuple(b - z for b, z in zip(prim_1, prim_z))
        ck(lower == upper and upper == (0, -a, 1), "cutoff-split")
        exact_mad = tuple(l + r for l, r in zip(lower, upper))
        ck(exact_mad == (0, -2 * a, 2), "cutoff-mad")
        count += 1
    return count


def pair_bounds():
    cnt = 0
    for N in range(1, 65):
        core = Q(1, 2)
        shell = lambda k: Q(1, 2 * k * (k + 1))
        tail = Q(1, 2 * (N + 2))
        ck(core + sum(shell(k) for k in range(1, N + 2)) + tail == 1, "mass")
        v = sum(shell(k) * min(N, k - 1) for k in range(1, N + 2)) + N * tail
        loss = Q(1, 2) * (2 * core) * v
        ck(loss == sum(Q(1, 4 * j) for j in range(2, N + 2)), "harmonic")
        # Independent labels: narrow versus wide-outer half; includes both orders.
        narrow, inner, outer = Q(1, 2), Q(1, 4), Q(1, 4)
        probs = (narrow, inner, outer)
        events = sum(probs[i] * probs[j] for i, j in itertools.permutations((0, 2)))
        deficit = Q(1, 2) * events * (N - 1)
        ck(deficit == Q(N - 1, 8), "two-scale")
        narrow_max, outer_min = Q(1, 2 ** N), Q(1, 2)
        ck(outer_min == narrow_max * 2 ** (N - 1), "separation-endpoints")
        # Support <=1, total mass=1; monotonicity of log2 implies the exact log2(3) cap.
        ck(2 + max(1, Q(1, 2 ** N)) == 3 and sum(probs) == 1, "positive-log-cap")
        cnt += 1
    for n, a, b, c in itertools.product(range(1, 6), range(-4, 5), range(-4, 5), range(-4, 5)):
        rho = lambda x, y: min(n, abs(x - y))
        ck(rho(a, b) <= rho(a, c) + rho(c, b), "metric")
    return cnt


def weight(j):
    # c=1, w(1)=1, w(2**j)=p_j/2**j. Extend constant on each dyadic interval.
    # The finite bump makes actual jumps visible at small depth; harmonic tail remains.
    return Q(1, 4 * j * (j + 1)) + (Q(2 ** j, 4 * (2 ** 10 - 2)) if j <= 9 else 0)


def tree():
    L = 12
    good = {"0" * i + "10" for i in range(L)}
    bad = {"0" * i + "11" for i in range(L)}
    rem = "0" * L
    atoms = sorted(good | bad | {rem})
    cells = sorted({a[:k] for a in atoms for k in range(len(a) + 1)}, key=lambda x: (len(x), x))
    mu = {a: Q(1, 2 ** len(a)) for a in cells}
    members = {a: {x for x in atoms if x.startswith(a)} for a in cells}
    ck(sum(mu[a] for a in atoms) == 1 and all(len(members[a]) == 1 for a in atoms), "root-and-B3")
    prob = {}
    for b in cells:
        anc = [b[:k] for k in range(len(b) + 1)]
        par = b[:-1]
        ck(0 < mu[b] == sum(mu[x] for x in members[b]), "B1")
        ck(not b or mu[par] == 2 * mu[b], "doubling")
        p = sum(weight(j) for j in range(1, len(b) + 1))
        ck(p <= Q(1, 2), "core-reserve")
        for z in cells:
            if not (members[z] & members[b]):
                continue
            if mu[z] <= 2 * mu[b]:
                ck(members[z] <= members[par], "B4")
            if mu[z] >= mu[b]:
                inter = members[par] & members[z]
                ck(2 * sum(mu[x] for x in inter) >= mu[par], "regularity")
        for x in atoms:
            ancestors = [k for k in anc if x.startswith(k)]
            cover = min(mu[z] for z in cells if members[b] | {x} <= members[z])
            j = len(b) - len(ancestors[-1])
            ck(cover == mu[b] * 2 ** j, "distance")
            if j == 0:
                dens = Q(1 if b in good else 1 - p, mu[b])
            else:
                dens = Q(0) if b in good else Q(weight(j), 2 ** (j - 1) * mu[b])
            prob[b, x] = dens * mu[x]
            omega = Q(weight(j), 2 ** j) if j else Q(1)
            ck(Q(1 if j == 0 else 0, 2 * mu[b]) <= dens <= Q(2 * omega, mu[b]), "K2")
            if j and b not in good:
                ck(dens * mu[b] == 2 * omega, "shell-density")
        ck(sum(prob[b, x] for x in atoms) == 1, "K1")
        ck(all(x.startswith(b) for x in members[b]), "G1")
        ck(all(b in [x[:i] for i in range(len(x) + 1)] for x in members[b]), "G2")
        ck(all({x, y} <= members[""] for x in members[b] for y in atoms), "B2")
    for j in range(1, L + 1):
        ck(Q(weight(j + 1), 2 ** (j + 1)) <= Q(weight(j), 2 ** j), "omega")
    def avg(sel, f):
        return Q(sum(mu[x] * f[x] for x in sel), sum(mu[x] for x in sel))
    def val(b, f):
        return sum(prob[b, x] * f[x] for x in atoms)
    def mx(x, f):
        return max(val(b, f) for b in cells if x in members[b])
    def losc(parent, vals):
        subset = members[parent]
        choices = []
        for i in range(1, len(subset) + 1):
            for e in itertools.combinations(subset, i):
                if 4 * sum(mu[x] for x in e) > 3 * mu[parent] and min(vals[x] for x in e) == min(vals.values()):
                    choices.append(max(vals[x] for x in e) - min(vals[x] for x in e))
        return min(choices)
    ff = {x: L + 1 if x == rem else x.index("1") for x in atoms}
    ck(avg(atoms, ff) == 1, "single-input-integral")
    ck(max(avg(a, ff) - min(ff[x] for x in a) for a in members.values()) == 1, "single-input-BLO")
    jumps = []
    comps = 0
    for x in sorted(bad):
        D = len(x)
        f = {a: sum(a.startswith(x[:j]) for j in range(1, D + 1)) for a in atoms}
        sib = x[:-1] + "0"
        ch = x[:-1]
        s = D // 2
        loss = sum(j * weight(j) for j in range(1, s + 1))
        vh = []
        for h in range(D + 1):
            b = x[:h]
            q = 1 - sum(weight(j) for j in range(1, h + 1))
            core = h + 1 - Q(1, 2 ** (D - h))
            ck(core == avg(members[b], f), "path-core")
            cand = q * core + sum(weight(j) * (h - j) for j in range(1, h + 1))
            ck(cand == val(b, f), "path-candidate")
            ck(avg(members[b], ff) <= h + 1, "spine-core")
            for j in range(1, h + 1):
                shell = members[x[:h - j]] - members[x[:h - j + 1]]
                ck(avg(shell, ff) <= h - j + 2, "spine-shell")
                ck(avg(shell, f) == h - j, "path-shell")
            vh.append(cand)
            comps += 1
        ck(max(vh) == mx(x, f) <= D - min(D - s - 1, loss), "competition")
        ck(mx(x, ff) <= D + 2 - min(D - s, loss), "single-competition")
        for inp, floor in ((f, D - 1), (ff, D - 2)):
            vals = {a: mx(a, inp) for a in (x, sib)}
            jump = abs(vals[sib] - vals[x])
            ck(vals[sib] >= floor and losc(ch, vals) == jump, "losc")
            ck(avg((x, sib), vals) - min(vals.values()) == Q(jump, 2), "jump")
            jumps.append(jump)
    ck(max(jumps) > 1, "nonzero-jump")
    return (len(atoms), len(cells), comps, max(jumps))


def signed():
    count = 0
    for f in itertools.product((-4, -1, 0, 2, 5), repeat=4):
        xs = range(len(f))
        intervals = [tuple(range(i, j + 1)) for i in xs for j in xs if i <= j]
        def blo(a):
            return max(mean([a[i] for i in d]) - min(a[i] for i in d) for d in intervals)
        K = blo(f)
        S = max(0, -min(f))
        lifted = tuple(max(S, v) for v in f)
        ck(blo(lifted) <= K, "truncation")
        M = []
        for i in xs:
            family = [d for d in intervals if i in d]
            for d in family:
                err = mean([max(abs(f[j]) - lifted[i], 0) for j in d])
                pos = mean([max(f[j] - f[i], 0) for j in d])
                ck(err <= pos <= K, "signed-local")
            v = max(mean([abs(f[j]) for j in d]) for d in family)
            ck(lifted[i] - K <= v <= lifted[i] + K, "signed-pointwise")
            M.append(v)
        ck(blo(M) <= 3 * K, "signed-output")
        count += 1
    return count


def run():
    return ("intervals=%s scales=%s tree=%s signed=%s" % (tents(), pair_bounds(), tree(), signed()))


# Patches consist of a source line and its replacement expression; exact line equality is checked.
MUT = [
    ("m = Q(b * n, b - 1)", "m = Q(b * n, b + 1)"),
    ("prim_a = (-a * N, -a * a, 0)", "prim_a = (-a * N, a * a, 0)"),
    ("prim_z = (0, 0, -1)", "prim_z = (0, 0, -2)"),
    ("core = Q(1, 2)", "core = Q(1, 3)"),
    ("tail = Q(1, 2 * (N + 2))", "tail = Q(1, 2 * (N + 3))"),
    ("loss = Q(1, 2) * (2 * core) * v", "loss = Q(1, 2) * core * v"),
    ("deficit = Q(1, 2) * events * (N - 1)", "deficit = Q(1, 4) * events * (N - 1)"),
    ("par = b[:-1]", "par = b[:-2]"),
    ("j = len(b) - len(ancestors[-1])", "j = len(b) - len(ancestors[-1]) + 1"),
    ("prob[b, x] = dens * mu[x]", "prob[b, x] = dens * mu[b]"),
    ("omega = Q(weight(j), 2 ** j) if j else Q(1)", "omega = Q(weight(j), 2 ** (j + 1)) if j else Q(1)"),
    ("q = 1 - sum(weight(j) for j in range(1, h + 1))", "q = 1 - sum(weight(j) for j in range(1, h))"),
    ("core = h + 1 - Q(1, 2 ** (D - h))", "core = h + 1 - Q(1, 2 ** (D - h + 1))"),
    ("ff = {x: L + 1 if x == rem else x.index(\"1\") for x in atoms}", "ff = {x: len(x) for x in atoms}"),
    ("S = max(0, -min(f))", "S = 0"),
    ("lifted = tuple(max(S, v) for v in f)", "lifted = tuple(min(S, v) for v in f)"),
]


def flags():
    f = sys.flags
    return ["-B"] * f.dont_write_bytecode + ["-S"] * f.no_site + ["-O"] * f.optimize


def mutate():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as tmp:
        for n, (old, new) in enumerate(MUT, 1):
            hits = [i for i, ln in enumerate(lines) if ln.strip() == old]
            ck(len(hits) == 1, "patch-target")
            i = hits[0]
            alt = lines[:]
            alt[i] = lines[i].replace(old, new)
            tgt = Path(tmp).joinpath("m%d.py" % n)
            tgt.write_bytes("".join(alt).encode("ascii"))
            mode = ",".join(flags())
            argv = [sys.executable, *flags(), os.fspath(tgt), "--child", mode]
            p = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            prefix = ("ValueError[%s]:" % mode).encode("ascii")
            ck(p.returncode == 17 and p.stdout.startswith(prefix) and p.stderr == b"", "unkilled-%d" % n)
    return len(MUT)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        if sys.argv[2] != ",".join(flags()):
            sys.exit(19)
        try:
            run()
        except ValueError as error:
            print("ValueError[%s]:%s" % (sys.argv[2], error))
            sys.exit(17)
    else:
        print(run())
        if sys.argv[1:] == ["--mutate"]:
            print("physical mathematical mutants killed: %d" % mutate())
