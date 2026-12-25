import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path


class Refuted(Exception):
    pass


def ck(flag, label):
    if not flag:
        raise Refuted(label)


def pal(w):
    dp = [0]
    lengths = [0]
    for j, c in enumerate(w):
        ends = [1] + [s + 2 for s in lengths if j > s and w[j - s - 1] == c]
        val = 1 + min(dp[j + 1 - s] for s in ends)
        dp.append(val)
        lengths = [0] + ends
    return dp


def slow(w):
    d = [0]
    for j in range(1, len(w) + 1):
        d.append(1 + min(d[i] for i in range(j) if w[i:j] == w[i:j][::-1]))
    return d


@lru_cache(maxsize=32768)
def cached_pal(w):
    return tuple(pal(w))


def shortest(cap):
    found = {}
    def walk(w, d, suffix):
        j = len(w)
        found[d[-1]] = min(found.get(d[-1], cap + 1), j)
        if j == cap:
            return
        for c in "01":
            ends = [1] + [s + 2 for s in suffix if j > s and w[j - s - 1] == c]
            v = 1 + min(d[j + 1 - s] for s in ends)
            walk(w + c, d + [v], [0] + ends)
    walk("", [0], [0])
    return tuple(found[k] for k in sorted(found))


def quick_checks():
    for size in range(8):
        for v in range(1 << size):
            word = format(v, "b").zfill(size) if size else ""
            ck(pal(word) == slow(word), "pal_match")
    ck(shortest(6) == (0, 1, 2, 6), "m0_to_m3")
    x, y = "001101", "001011000100101100"
    ck(len(x + y) == 24 and max(slow(x + y)) == 4 and slow(y)[-1] == 7, "l4_24_witness")


def full_checks():
    ck(shortest(18) == (0, 1, 2, 6, 8, 11, 14, 18), "m0_to_m7")
    s = "110010"
    for phase in range(6):
        w = (s * 20)[phase:]
        ck(all(w[i:i + t] != w[i:i + t][::-1] for i in range(6) for t in (5, 6)), "pal_cap_4")
        d = pal(w)
        ck(all(d[j + 6] == d[j] + 2 for j in range(64, 68)), "periodic_kernel")
    for v in range(512):
        y = format(v, "09b") + s * 50
        d = pal(y)
        ck(all(d[j + 6] == d[j] + 2 for j in range(64, 68)), "header_kernel")
        ck(max(d[:70]) < 61, "early_max")
        for n in range(4, 34):
            j = d.index(2 * n - 1)
            ck(j >= 6 * n - 5, "first_endpoint")
            for t in range(23):
                if y[:t] != y[:t][::-1]:
                    continue
                for b in range(max(0, 9 * n - 11 - j)):
                    cut = b + t
                    ck(cut <= j and cached_pal(y[cut:j])[-1] >= n, "u9_barrier")
    y_up = "011000101" + s * 50
    for n in range(4, 36):
        j = 6 * n - 5
        cut = 3 * n - 2
        x = y_up[4:cut][::-1]
        b = y_up[cut:j]
        ck(pal(y_up[:j])[-1] == 2 * n - 1 and max(pal(b)) == n - 1, "upper_endpoints")
        ck(max(pal(x)[:-1]) <= n - 1 and max(pal(x + y_up[:4])) <= n, "upper_center")
        ck(max(pal(x + y_up[:j])) == n, "upper_direct")


def mutations():
    return [
        ("pal", "s + 2", "s + 1"),
        ("pal", "j > s", "j > s + 1"),
        ("pal", "== c", "!= c"),
        ("pal", "val = 1 + min", "val = 2 + min"),
        ("pal", "1 + min", "1 + max"),
        ("shortest", "if j == cap:", "if j + 1 == cap:"),
        ("shortest", 'in "01"', 'in "00"'),
        ("shortest", "j > s", "j > s + 1"),
        ("shortest", "== c", "!= c"),
    ]


def mutant_runs():
    src = Path(__file__).read_text(encoding="ascii")
    sep = chr(10)
    orig = src.split(sep + "def mutations():", 1)[0]
    with tempfile.TemporaryDirectory() as td:
        for j, (func, old, new) in enumerate(mutations()):
            i = orig.index("def " + func + "(")
            k = orig.find(sep + "def ", i + 1)
            if k < 0:
                k = len(orig)
            piece = orig[i:k]
            ck(old in piece, "missing_" + str(j))
            altered = src[:i] + piece.replace(old, new, 1) + src[k:]
            dest = Path(td).joinpath("mut" + str(j) + ".py")
            dest.write_bytes(altered.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(dest), "--probe"]
            res = subprocess.run(cmd, capture_output=True, timeout=20)
            ck(res.returncode == 1 and res.stdout.startswith(b"REJECT ") and not res.stderr, "survived_" + str(j))
    return len(mutations())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    quick_checks()
    if "--probe" in sys.argv:
        print("PASS probe")
        return
    full_checks()
    killed = mutant_runs()
    print("KHAZIEV 2612.34732v1: exact m(0..7)=(0,1,2,6,8,11,14,18), L4=24, and 512-header 9n-11 wall verified")
    print("Physical mathematical mutants rejected:", killed)


if __name__ == "__main__":
    try:
        main()
    except Refuted as exc:
        print("REJECT", exc)
        raise SystemExit(1)
