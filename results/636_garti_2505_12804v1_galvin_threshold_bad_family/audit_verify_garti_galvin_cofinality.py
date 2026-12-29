"""Independent finite incidence checks. No transfinite claims are tested by this script."""
import itertools
import os
import subprocess
import sys
import tempfile
from collections import Counter

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def ck(truth, tag):
    if not truth:
        raise Mismatch(tag)


def block(n, j, x):
    return x & (((1 << n) - 1) ^ ((1 << j) - 1))  # m01


def faces(n, x):
    return frozenset(a for a in range(n) if x & (1 << a))  # m35


def pack(s):
    return sum(1 << a for a in s)  # m34


def fixture():
    rows = ((0, 12), (0, 13), (1, 12), (1, 13), (2, 14), (3, 15))
    words = tuple(block(4, j, x) for j, x in rows)  # m02
    ck(words == (12, 13, 12, 12, 12, 8), "fixture tails")
    grand = 0
    visits = 0
    for sel in range(1 << len(rows)):  # m03
        chosen = [k for k in range(len(rows)) if (sel >> k) & 1]  # m04
        ck(len(chosen) == bin(sel).count("1"), "selection size")
        for w in range(1, 16):  # m05
            b = faces(4, w)
            lo = (w & -w).bit_length() - 1  # m06
            ck(lo == min(b), "minimum")
            got = sum((words[k] & w) == w for k in chosen)  # m07
            raw = sum(rows[k][0] <= lo and (rows[k][1] & w) == w for k in chosen)  # m08
            oracle = sum(b <= {a for a in faces(4, rows[k][1]) if a >= rows[k][0]} for k in chosen)
            ck(got == raw == oracle, "indexed incidence")
            grand += got  # m09
            visits += 1
    # A row with d surviving bits has 2**d-1 possible nonempty witnesses.
    weights = tuple((1 << len(faces(4, x))) - 1 for x in words)  # m10
    ck(weights == (3, 7, 3, 3, 3, 1), "row contribution")
    ck((visits, grand) == (960, 640) and grand == 32 * sum(weights), "fixture total")
    return grand


def local():
    profiles = 0
    capped = 0
    collision = 0
    for n in (2, 3, 4):
        anchor = 1 << (n - 1)  # m11
        pool = tuple(range(anchor, 2 * anchor))  # m12
        ck(set(pool) == {p for p in range(1 << n) if n - 1 in faces(n, p)}, "principal model")
        for code in range(1 << len(pool)):
            src = {p for k, p in enumerate(pool) if code & (1 << k)}  # m13
            ck(len(src) == bin(code).count("1"), "input family")
            for j in range(n):  # m14
                profiles += 1
                fiber = Counter(block(n, j, x) for x in src)  # m15
                labels = set(fiber)  # m16
                expected = {pack({a for a in faces(n, x) if a >= j}) for x in src}
                ck(labels == expected, "image range")
                ck(sum(fiber.values()) == len(src), "fiber partition")
                for y in labels:
                    above = {x for x in src if (x & y) == y}  # m17
                    pre = {x for x in src if block(n, j, x) == y}  # m18
                    ck(pre <= above and len(pre) == fiber[y], "fiber witness")
                    ck(above == {x for x in src if faces(n, y) <= faces(n, x)}, "superset list")
                    ck(y in pool, "image a witness")
                peak = max(fiber.values(), default=0)  # m19
                ck(peak == max([0] + [sum(block(n, j, x) == y for x in src) for y in expected]), "peak")
                multiplicity = len(src) - len(labels)  # m20
                ck(multiplicity == sum(a - 1 for a in fiber.values()), "within-level collapse")
                collision += multiplicity
                for threshold in (2, 3, 5):
                    # Only designated witnesses (principal filter) impose this cap.
                    counts = [sum((x & w) == w for x in src) for w in pool]  # m21
                    admissible = max(counts) < threshold  # m22
                    ck(admissible == (len(src) < threshold), "admissibility oracle")
                    if admissible:
                        capped += 1
                        ck(peak < threshold and len(src) <= len(labels) * (threshold - 1), "capacity")
    ck(profiles == 1080, "all single-level models")
    return profiles, capped, collision


def assembled():
    n = 3
    pool = range(4, 8)
    levels = []
    for j in range(n):
        level = []
        for c in range(16):
            s = {x for k, x in enumerate(pool) if c & (1 << k)}  # m23
            t = {block(3, j, x) for x in s}  # m24
            level.append((s, t))
        levels.append(level)
    cases = 0
    overlaps = 0
    lost = 0
    for triple in itertools.product(*levels):
        cases += 1
        src = [a for a, _ in triple]
        img = [a for _, a in triple]
        union = set().union(*img)  # m25
        pointsets = [{frozenset(k for k in faces(3, x) if k >= j) for x in src[j]} for j in range(3)]
        expected = set().union(*pointsets)
        ck(union == {pack(z) for z in expected}, "union oracle")
        tags = sum(map(len, img))  # m26
        ck(tags == sum(map(len, pointsets)), "tag count")
        overlaps += int(tags > len(union))  # m27
        lost += tags - len(union)  # m28
        for w in range(1, 8):
            b = faces(3, w)
            low = min(b)  # m36
            slots = [j for j in range(n) if any((v & w) == w for v in img[j])]  # m29
            ck(slots == [j for j in range(3) if any(b <= y for y in pointsets[j])], "occupied levels")
            ck(all(j <= low for j in slots), "minimum cuts off levels")
            rows = sum(sum((v & w) == w for v in s) for s in src[:low + 1])  # m30
            exact = sum(b <= faces(3, x) for j, s in enumerate(src) for x in s if min(b) >= j)
            ck(rows == exact, "preimage count")
            inc = sum(sum((v & w) == w for v in t) for t in img)  # m31
            distinct = sum((v & w) == w for v in union)  # m32
            ck(distinct == sum(b <= y for y in expected), "unlabelled count")
            ck(inc == sum(b <= y for group in pointsets for y in group), "tagged count")
            ck(distinct <= inc <= rows, "two kinds of duplicates")
            maxima = max(sum((x & w) == w for x in s) for s in src[:low + 1])  # m33
            wanted = max(sum(b <= faces(3, x) for x in src[j]) for j in range(1 + low))
            ck(maxima == wanted and rows <= (low + 1) * maxima, "finite witness bound")
    ck((cases, overlaps, lost) == (4096, 3696, 6432), "all level tuples and overlap fingerprint")
    return cases, overlaps, lost


def run():
    total = fixture()
    singles, capped, collapsed = local()
    cases, overlaps, lost = assembled()
    print("fixture=640 indexed_trials=960" if total == 640 else "incorrect")
    print("level_models=%d capped_cases=%d within_level_loss=%d" % (singles, capped, collapsed))
    print("triples=%d with_cross_duplicates=%d cross_level_loss=%d" % (cases, overlaps, lost))


# Each record edits one tagged calculation on disk. Only a caught mathematical mismatch counts as a kill.
EDITS = (
    (" - 1))", " - 0))"), ("block(4, j, x)", "block(4, 0, x)"), ("1 << len(rows)", "1 << (len(rows) - 1)"),
    ("(sel >> k) & 1", "(sel >> k) & 2"), ("1, 16", "1, 15"), (" - 1 ", " + 0 "),
    ("== w ", "!= w "), ("<= lo ", "< lo "), ("+= got", "+= 2 * got"), (" - 1 ", " + 1 "),
    ("(n - 1)", "(n - 2)"), ("range(anchor,", "range(anchor + 1,"), ("1 << k", "2 << k"),
    ("range(n)", "range(n - 1)"), ("block(n, j, x)", "x"), ("set(fiber)", "{k for k in fiber if k % 2}"),
    ("== y", "!= y"), ("== y", "!= y"), ("max(", "min("), ("len(src) - len(labels)", "len(src) + len(labels)"),
    ("== w", "!= w"), ("< threshold", "<= threshold"), ("1 << k", "2 << k"), ("block(3, j, x)", "x"),
    ("*img", "*img[:1]"), ("map(len, img)", "map(len, img[:1])"), ("> len(union)", ">= len(union)"),
    ("tags - len(union)", "tags + len(union)"), ("== w ", "!= w "), ("low + 1", "low"),
    ("== w ", "!= w "), ("== w ", "!= w "), ("max(", "min("),
    ("1 << a", "2 << a"), ("(1 << a)", "((1 << a) if a else x)"), ("min(b)", "max(b)"),
)


def mutate():
    with open(__file__, "rb") as f:
        original = f.read()
    lines = original.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "candidate.py")
        for i, (old, new) in enumerate(EDITS, 1):
            marker = " # m%02d\n" % i
            hits = [k for k, line in enumerate(lines) if line.endswith(marker)]
            if len(hits) != 1 or lines[hits[0]].count(old) != 1:
                raise ValueError("bad mutation site %d" % i)
            k = hits[0]
            copy = list(lines)
            copy[k] = lines[k].replace(old, new)
            with open(path, "wb") as f:
                f.write("".join(copy).encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [path]
                p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
                if p.returncode != 23 or not p.stdout.startswith(b"FAIL ") or p.stderr:
                    detail = (i, flags, p.returncode, p.stdout, p.stderr)
                    raise ValueError("mutant %d flags=%r rc=%d %r %r" % detail)
    print("physical=%d normal_killed=%d optimized_killed=%d" % ((len(EDITS),) * 3))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif len(sys.argv) == 1:
            run()
        else:
            raise SystemExit(2)
    except Mismatch as e:
        print("FAIL " + str(e))
        raise SystemExit(23)
