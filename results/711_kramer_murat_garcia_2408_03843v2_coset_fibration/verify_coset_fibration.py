"""Exact finite coset charts and cyclic-grid models for the coordinate winding obstruction."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def check(ok, label):
    if not ok:
        raise ValueError(label)


def times(p, q):
    return tuple(p[q[i]] for i in range(len(p)))  # M01


def cosets(points, group):
    return {frozenset(times(x, h) for h in group) for x in points}  # M02


def perm_model():
    s = set(itertools.permutations(range(4)))
    ident = tuple(range(4))
    l = {p for p in s if p[3] == 3}  # M03
    k = {p for p in l if p[0] == 0}  # M04
    h = {p for p in l if p[2] == 2}  # M05
    check((len(s), len(l), len(k), len(h)) == (24, 6, 2, 2), "subgroup orders")
    check((0, 2, 1, 3) in k and (1, 0, 2, 3) in h, "distinguished stabilizers")
    check(times((1, 0, 2, 3), (0, 2, 1, 3)) == (1, 2, 0, 3), "left composition convention")
    fibers = cosets(l, k)
    check(len(fibers) == 3 and all(len(x) == 2 for x in fibers), "three cosets")
    core = set(l)
    for a in l:
        inv = tuple(a.index(i) for i in range(4))
        conjugate = {times(times(a, b), inv) for b in k}  # M06
        core.intersection_update(conjugate)
    check(core == {ident}, "non-normal stabilizer core")
    def orb(x):
        return frozenset(times(t, y) for t in h for y in x)  # M07
    orbitsets = {orb(x) for x in fibers}  # M08
    check(sorted(map(len, orbitsets)) == [2, 4], "orbit sizes one and two")
    trans = {min(c) for c in cosets(s, l)}  # M09
    v = {times(t, b) for t in trans for b in h}  # M10
    check(len(trans) == 4 and len(v) == 8, "chart representatives")
    invv = {tuple(p.index(i) for i in range(4)) for p in v}
    diffs = {times(a, b) for a in invv for b in v}  # M11
    check(diffs & l == h, "overlap labels in H, H need not fix all fibers")
    domain = cosets(s, k)
    blocks = [{frozenset(times(t, z) for z in c) for t in trans for c in fibers if c <= o}
              for o in orbitsets]  # unions of K-cosets
    check(set.union(*blocks) == domain and not set.intersection(*blocks), "double-coset partition")
    for b in cosets(s, l):
        counts = sorted(sum(c <= b for c in z) for z in blocks)  # M12
        check(counts == [1, 2], "finite constant packet sizes")
    return len(domain)


def shift(x, n):
    return tuple(x[(j - n) % len(x)] for j in range(len(x)))  # M13


def grid(r, d):
    m = 2 * d  # M14
    a = tuple(itertools.product(range(m), repeat=r))
    signs = tuple(itertools.product((0, d), repeat=r))  # M15
    k = tuple(s for s in signs if s[0] == 0)  # M16
    check(len(signs) == 2 ** r and len(k) == 2 ** (r - 1), "sign subgroup orders")
    def plus(x, y):
        return tuple((u + v) % m for u, v in zip(x, y))  # M17
    def mul(g, z):
        x, n = g
        y, j = z
        return plus(x, shift(y, n)), (n + j) % r  # M18
    def base(x):
        return tuple(u % d for u in x)  # M19
    def sheet(x, n):
        return n, base(x), x[n]  # M20
    total = 0
    for n in range(r):
        allowed = {shift(t, n) for t in k}  # M21
        exact = {t for t in signs if t[n] == 0}
        check(allowed == exact, "shifted stabilizer")
        cos = {frozenset(mul((x, n), (t, 0)) for t in k) for x in a}
        check(len(cos) == 2 * d ** r, "coset count per component")
        labels = {}
        for c in cos:
            labs = {sheet(x, j) for x, j in c}
            check(len(labs) == 1, "coset labelling well-defined")
            key = next(iter(labs))
            check(key not in labels, "grid quotient labelling injective")
            labels[key] = c
            for x, j in c:
                if x == tuple(range(r)):
                    nxt = mul((x, n), ((1,) + (0,) * (r - 1), 1))
                    check(nxt[1] == (n + 1) % r, "cyclic multiplication carries the shift index")
        check(len(labels) == 2 * d ** r, "two grid lifts per base")
        for b in itertools.product(range(d), repeat=r):
            check(all((n, b, b[n] + eps) in labels for eps in (0, d)), "each packet has both sheets")
        for j in range(r):
            step = tuple(int(i == j) for i in range(r))  # M22
            start = (0,) * r
            path = [start]
            for _ in range(d):
                path.append(plus(path[-1], step))  # M23
            check(path[1] == step, "positive directed coordinate path")
            check(base(path[-1]) == base(start), "base coordinate loop")
            check(len(set(map(base, path))) == d, "base loop primitive")
            end = sheet(path[-1], n)
            changed = end != sheet(start, n)  # M24
            check(changed == (n == j), "monodromy detected exactly on conjugate coordinate")
            end_twice = plus(path[-1], path[-1])  # M25
            check(sheet(end_twice, n) == sheet(start, n), "two windings close")
        total += len(cos)  # M26
    return total


def main_check():
    check(perm_model() == 12, "S4 coset count")
    cases = ((2, 2), (3, 2), (4, 2), (2, 3), (3, 3))
    values = [grid(r, d) for r, d in cases]
    check(values == [16, 48, 128, 36, 162], "independent grid totals")
    print("S4: 12 cosets, 4 base points, 2 packets of degrees 1 and 2.")
    print("Cyclic grids (r,d)=(2,2),(3,2),(4,2),(2,3),(3,3): 390 total cosets.")
    print("42 coordinate-component loop pairs: 14 switch sheets, 28 close; double turns close.")
    print("Finite algebra and sampled windings only; the general lifting proof is analytic.")


CHANGES = (
    ("p[q[i]]", "q[p[i]]"), ("times(x, h)", "times(h, x)"), ("p[3] == 3", "p[2] == 2"),
    ("p[0] == 0", "p[1] == 1"), ("p[2] == 2", "p[1] == 1"), ("for b in k", "for b in l"),
    ("times(t, y)", "times(y, t)"), ("orb(x)", "x"), ("cosets(s, l)", "cosets(s, k)"),
    ("for b in h", "for b in l"), ("times(a, b)", "times(b, a)"), ("c <= b", "c == b"),
    ("j - n", "j + n"), ("2 * d", "3 * d"), ("(0, d)", "(0, 1)"),
    ("s[0] == 0", "s[-1] == 0"), ("u + v", "u - v"), ("(n + j) % r", "(n - j) % r"),
    ("u % d", "u % m"), ("x[n]", "x[0]"), ("shift(t, n)", "shift(t, 0)"),
    ("i == j", "i != j"), ("plus(path[-1], step)", "plus(start, step)"),
    ("end !=", "end =="), ("path[-1], path[-1]", "start, path[-1]"), ("+= len(cos)", "+= len(cos) + 1")
)


def modes():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def mutate():
    # A single tagged mathematical line changes in each real file. No injected kill switch.
    lines = pathlib.Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = []
    b, s, opt = modes()
    if b:
        flags.append("-B")
    if s:
        flags.append("-S")
    if opt:
        flags.append("-" + "O" * opt)
    ms = ",".join(map(str, modes()))
    with tempfile.TemporaryDirectory(prefix="coset_fibration_mut_") as scratch:
        for idx, (old, new) in enumerate(CHANGES, 1):
            tag = "# M%02d" % idx
            matches = [j for j, line in enumerate(lines) if line.rstrip().endswith(tag)]
            check(len(matches) == 1, "unique mutation target " + tag)
            j = matches[0]
            check(lines[j].count(old) == 1, "unique expression " + tag)
            copy = lines[:]
            copy[j] = copy[j].replace(old, new)
            filename = os.path.join(scratch, "mutation_%02d.py" % idx)
            pathlib.Path(filename).write_bytes("".join(copy).encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [filename, "--child", ms], capture_output=True)
            check(proc.returncode == 23 and proc.stdout.startswith(b"REJECT ") and not proc.stderr,
                  "survivor, crash, flag mismatch, or wrong failure type " + tag + ": " + repr(proc.stdout))
            print("M%02d %s" % (idx, proc.stdout.decode("ascii").strip()))
    print("%d physical one-line mathematical mutations rejected." % len(CHANGES))


def run():
    sys.stdout.reconfigure(encoding="ascii", newline="\n")
    sys.stderr.reconfigure(encoding="ascii", newline="\n")
    if sys.argv[1:2] == ["--child"]:
        if len(sys.argv) != 3 or sys.argv[2] != ",".join(map(str, modes())):
            return 11
        try:
            main_check()
        except ValueError as exc:
            print("REJECT " + str(exc))
            return 23
    elif sys.argv[1:] == ["--mutate"]:
        main_check()
        mutate()
    elif not sys.argv[1:]:
        main_check()
    else:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(run())
