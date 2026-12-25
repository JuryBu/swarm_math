import itertools
import subprocess
import sys
import tempfile
from pathlib import Path


class Reject(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Reject(why)


def imp(x, y, w):
    return (w ^ x) | y  # M01


def codes(box):
    w = len(box) - 1
    full = range(w + 1)
    n = box[w] == w  # M02
    d = box[0] == 0  # M03
    four = all((box[x] & box[x & box[x]]) == box[x] for x in full)  # M04
    negp = all(not ((box[x] & (w ^ box[y])) & (w ^ box[x & (w ^ box[y])]))  # M05
               for x in full for y in full)
    tv = {imp(box[x], x, w) for x in full}  # M06
    kv = {imp(box[imp(x, y, w)], imp(box[x], box[y], w), w) for x in full for y in full}  # M07
    def ins(values):
        return all(not (box[g] & (w ^ box[g & s])) for g in full for s in values)  # M08
    return (n, d, four, negp, ins(kv), ins(tv))


def frames(n):
    k = 1 << n
    choices = [r for r in range(1 << k) if all(not (r >> x & 1) or r >> y & 1
               for x in range(k) for y in range(k) if x & y == x)]
    for pts in itertools.product(choices, repeat=n):
        yield tuple(sum(((r >> x) & 1) << i for i, r in enumerate(pts)) for x in range(k))


def refbox(box):
    k = len(box)
    w = k - 1
    pts = list(range(w.bit_length()))
    def st(x):
        return frozenset(i for i in pts if x & (1 << i))
    sets = [st(x) for x in range(k)]
    top = sets[-1]
    op = dict(zip(sets, map(st, box)))
    n = op[top] == top
    d = not op[frozenset()]
    four = all(op[a] <= op[a & op[a]] for a in sets)
    negp = all(op[a] - op[b] <= op[a - op[b]] for a in sets for b in sets)
    tvals = {top - (op[a] - a) for a in sets}
    kvals = {top - (op[(top - a) | b] & (op[a] - op[b])) for a in sets for b in sets}
    ki = all(op[g] <= op[g & s] for g in sets for s in kvals)
    ti = all(op[g] <= op[g & s] for g in sets for s in tvals)
    return (n, d, four, negp, ki, ti)


def quick():
    for bx in itertools.chain(frames(1), frames(2), ((0, 0, 0, 1, 0, 2, 4, 7),)):
        need(codes(bx) == refbox(bx), "H_set_oracle")
    need(imp(6, 3, 7) == 3, "H_imp")


def modal_test():
    found = {}
    count = 0
    misses = ((0,), (1,), (2,), (3,), (4, 5))
    for n in (1, 2, 3):
        for box in frames(n):
            count += 1
            a = codes(box)
            need(not (a[0] and a[3] and a[5]) or a[4], "H_K_from_T")
            need(not all(a[:5]) or a[5], "H_T_from_K")
            m = tuple(i for i in range(6) if not a[i])
            if m in misses and m not in found:
                found[m] = box
    need(count == 8039 and set(found) == set(misses), "H_8039_five_models")
    return found


MUT = (
    ("(w ^ x) | y", "(w ^ x) & y"),
    ("== w", "!= w"),
    ("== 0", "!= 0"),
    ("box[x & box[x]]", "box[x]"),
    ("box[x & (w ^ box[y])]", "box[x]"),
    ("imp(box[x], x, w)", "imp(x, box[x], w)"),
    ("imp(box[x], box[y], w)", "imp(box[y], box[x], w)"),
    ("box[g & s]", "box[g | s]"),
)


def mutant_runs():
    rows = Path(__file__).read_bytes().decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as dd:
        dest = Path(dd).joinpath("variant.py")
        for i, (old, new) in enumerate(MUT, 1):
            tag = "# M" + str(i).zfill(2)
            hits = [j for j, row in enumerate(rows) if row.endswith(tag)]
            need(len(hits) == 1 and rows[hits[0]].count(old) == 1, "anchor_" + tag)
            copy = rows[:]
            copy[hits[0]] = copy[hits[0]].replace(old, new)
            dest.write_bytes((chr(10).join(copy) + chr(10)).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(dest), "--mutant"]
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            need(r.returncode == 19 and r.stdout.startswith(b"REJECT ") and not r.stderr, "survived_" + tag)
    return len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--mutant" in sys.argv:
        try:
            quick()
        except Reject as reason:
            print("REJECT", reason)
            return 19
        return 0
    quick()
    models = modal_test()
    killed = mutant_runs()
    print("KHAN 2612.32970v1: 8039 monotone frames & 5 countermodels verified", sorted(models.items()))
    print("Physical mathematical mutants rejected:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
