import itertools
import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def demand(ok):
    if not ok:
        raise ValueError("check failed")


def folded(path, side, steps):
    vals = [0] * (steps + 1)
    for x in path:
        for k in range(steps, 0, -1):
            sign = 1 if (side + steps - k) % 2 == 0 else -1
            vals[k] = max(vals[k], sign * x + vals[k - 1])
    return vals[steps]


def direct(path, side, steps):
    return max(sum((1 if (side + steps - j - 1) % 2 == 0 else -1) * v
                   for j, v in enumerate(z))
               for z in itertools.combinations_with_replacement(path, steps))


def ranks(word, core, bound):
    arr = [[core] * (bound + 1) for _ in range(2)]
    for colour, size in reversed(word):
        old = [r[:] for r in arr]
        arr[colour][0] += size
        for s in range(2):
            for k in range(1, bound + 1):
                if (s + k) % 2 == colour:
                    arr[s][k] = min(old[s][k] + size, old[s][k - 1])
    return arr


def path_word(path):
    word = []
    for left, right in zip(path, path[1:]):
        if left != right:
            word.append((int(right < left), abs(right - left)))
    return word


def all_profiles():
    cnt = 0
    for moves in itertools.product(range(-2, 3), repeat=4):
        path = [0]
        for d in moves:
            path.append(path[-1] + d)
        word = path_word(path)
        arr = ranks(word, 2, 6)
        for s in range(2):
            for k in range(1, 7):
                a = folded(path, s, k)
                demand(a == direct(path, s, k))
                demand(a == arr[s][0] - arr[s][k])
                cnt += 1
    return cnt


def apply(cols, value):
    ans = 0
    for i, col in enumerate(cols):
        if (value >> i) & 1:
            ans ^= col
    return ans


def image_rank(cols):
    piv = {}
    for v in cols:
        while v:
            top = v.bit_length() - 1
            if top not in piv:
                piv[top] = v
                break
            v ^= piv[top]
    return len(piv)


def measured(maps, bound):
    table = []
    for s in range(2):
        cols = [1 << i for i in range(len(maps[s]))]
        row = [len(cols)]
        for j in range(bound):
            cols = [apply(maps[(s + j) % 2], v) for v in cols]
            row.append(image_rank(cols))
        table.append(row)
    return table


def subs(n):
    result = {frozenset((0,))}
    for v in range(1, 1 << n):
        result |= {sp | frozenset(x ^ v for x in sp) for sp in result}
    return tuple(result)


def has_flag(maps, word):
    dims = [len(m) for m in maps]
    choices = [subs(d) for d in dims]
    states = [(frozenset((0,)), frozenset((0,)))]
    used = [0, 0]
    for c, size in word:
        used[c] += size
        new = []
        for pair in states:
            for sp in choices[c]:
                if len(sp) != 1 << used[c] or not pair[c] <= sp:
                    continue
                if all(apply(maps[c], v) in pair[1 - c] for v in sp):
                    q = list(pair)
                    q[c] = sp
                    new.append(tuple(q))
        states = new
    return bool(states)


def binary_tests():
    total = 0
    for core in range(3):
        count = 2 - core
        words = set(itertools.permutations((0,) * count + (1,) * count))
        opts = [(tuple((c, 1) for c in w)) for w in sorted(words)]
        caps = [ranks(w, core, 4) for w in opts]
        for four in itertools.product(range(4), repeat=4):
            maps = (four[:2], four[2:])
            actual = measured(maps, 4)
            for w, cap in zip(opts, caps):
                inside = all(x <= y for a, b in zip(actual, cap) for x, y in zip(a, b))
                demand(inside == has_flag(maps, w))
                total += 1
    return total


def wall():
    for c in (3, 6, 7):
        a = 4
        d = 2
        n = a + c
        b = n - d
        caps = ranks(((0, a), (1, b), (0, c), (1, d)), 0, 4)
        demand(caps[0] == [n, c, min(a, c), 0, 0])
        demand(caps[1] == [n, a + d, d, d, 0])
        if c > a:
            f = tuple(1 << i if i < 5 else 0 for i in range(n))
            g = tuple(1 << (i + 5) if i < 5 else 0 for i in range(n))
            tab = measured((f, g), 4)
            demand(tab[0] == [n, 5, 5, 0, 0])
            demand(tab[1] == [n, 5, 0, 0, 0])
            bad = [(s, k) for s in range(2) for k in range(1, 5) if tab[s][k] > caps[s][k]]
            demand(bad == [(0, 2)])
        else:
            f = tuple(1 << i if i < 4 else 0 for i in range(n))
            tab = measured((f, (0,) * n), 4)
            bad = [(s, k) for s in range(2) for k in range(1, 5) if tab[s][k] > caps[s][k]]
            demand(bad == [(0, 1)])
    for u, v, w in ((3, 8, 4), (4, 8, 3), (4, 9, 4)):
        arr = ranks(((0, u), (1, v), (0, w)), 0, 4)
        demand(arr[0][0] - arr[0][2] == max(u, w))


def main():
    wall()
    a = all_profiles()
    b = binary_tests()
    demand(a == 7500)
    demand(b == 2304)
    print("profiles:", a)
    print("binary flag comparisons:", b)
    print("wall witnesses: PASS")


def mutants():
    from pathlib import Path
    from subprocess import run, PIPE
    from tempfile import TemporaryDirectory

    edits = (
        (15, "in path:", "in path[:-1]:"),
        (17, "% 2 == 0", "% 2 == 1"),
        (18, "max(", "min("),
        (19, "[steps]", "[steps - 1]"),
        (23, "steps - j - 1", "steps - j"),
        (24, "enumerate(z)", "enumerate(reversed(z))"),
        (25, "(path, steps)", "(path[:-1], steps)"),
        (30, "reversed(word)", "word"),
        (32, "+= size", "-= size"),
        (33, "range(2)", "range(1)"),
        (35, "== colour", "!= colour"),
        (36, "min(", "max("),
        (42, "path[1:]", "path[2:]"),
        (44, "right < left", "right > left"),
        (68, "& 1", "& 2"),
        (69, "^= col", "^= col << 1"),
        (82, "len(piv)", "len(piv) + 1"),
        (88, "1 << i", "1 << (i + 1)"),
        (89, "len(cols)", "len(cols) + 1"),
        (91, "s + j", "s + j + 1"),
        (92, "image_rank(cols)", "len(cols)"),
        (99, "1 << n", "(1 << n) - 1"),
        (108, "[0, 0]", "[1, 0]"),
        (110, "+= size", "+= size + 1"),
        (114, "!= 1 <<", "== 1 <<"),
        (116, "in pair[1 - c]", "in pair[c]"),
        (118, "q[c]", "q[1 - c]"),
        (121, "bool(states)", "not bool(states)"),
        (135, "x <= y", "x < y"),
        (146, "n - d", "n + d"),
        (151, "i < 5", "i < 4"),
        (159, "i < 4", "i < 3"),
    )
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    with TemporaryDirectory() as td:
        for number, old, new in edits:
            part = lines[:]
            demand(part[number - 1].count(old) == 1)
            part[number - 1] = part[number - 1].replace(old, new)
            target = Path(td).joinpath("change_" + str(number) + ".py")
            target.write_bytes("".join(part).encode("ascii"))
            for option in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + option + [str(target)]
                p = run(args, stdout=PIPE, stderr=PIPE, timeout=30)
                if (p.returncode, p.stdout, p.stderr) != (1, b"FAIL\n", b""):
                    print("survivor or invalid:", number)
                    demand(False)
    print("mutants killed in both modes:", len(edits))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutants"]:
            mutants()
        else:
            main()
    except Exception:
        print("FAIL")
        sys.exit(1)
