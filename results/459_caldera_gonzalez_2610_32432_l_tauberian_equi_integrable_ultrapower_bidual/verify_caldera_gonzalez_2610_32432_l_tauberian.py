"""Exact finite witnesses for truncation, disjoint extraction, slices and translated covers."""
import ast
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile


def clip(x, u):
    return max(-u, min(x, u))


def spill(x, u):
    return max(abs(x) - u, 0)


def packing(a, b, c):
    return max(0, a - max(b, c))


def overlap(a, b, c):
    return min(a, b) + min(a, c)


def dyad(n):
    return Q(1, 2 ** n)


def budget(k, n):
    return k * Q(1, 2 ** (n - 1))


def forward(x, y):
    return 2 * x - 3 * y


def gauge(x, y, t):
    return max(abs(x), abs(y), abs(forward(x, y)) * Q(1, t))


def in_slice(x, y, t):
    return max(abs(x), abs(y)) <= 1 and abs(forward(x, y)) <= t


def shifted_bound(u, r, centers):
    return 2 * r * u + sum(abs(c) for c in centers)


def threshold(r, t):
    return 2 * r * t


def max_error(r, eta):
    return 2 * r * eta


def mass(weights, mask):
    return sum(w for j, w in enumerate(weights) if mask & (1 << j))


def rnorm(x, w):
    return sum(abs(a) * b for a, b in zip(x, w))


def catch(ok, label):
    if not ok:
        raise ValueError(label)


def probe():
    counts = [0] * 5
    for x in range(-6, 7):
        for u in range(5):
            dist = min(abs(x - z) for z in range(-u, u + 1))
            y = clip(x, u)
            catch(abs(y) <= u and abs(y - x) == dist and spill(x, u) == dist, "nearest")
            for v in range(6):
                catch(spill(x, u) <= spill(x, v) + max(v - u, 0), "one-sided")
            counts[0] += 1
    for a, b, c in product(range(5), repeat=3):
        px = [packing(a, b, c), packing(b, c, a), packing(c, a, b)]
        q = [a, b, c]
        for j in range(3):
            other = [q[i] for i in range(3) if i != j]
            gap = sum(1 for h in range(1, q[j] + 1) if all(h > v for v in other))
            catch(px[j] == gap, "disjoint-extraction")
        catch(sum(w > 0 for w in px) <= 1, "disjoint")
        debt = sum(1 for h in range(1, a + 1) for z in (b, c) if h <= z)
        catch(overlap(a, b, c) == debt and 0 <= a - px[0] <= debt, "overlap")
        counts[1] += 1
    weights = (Q(1, 12), Q(1, 6), Q(1, 4), Q(1, 2))
    for m in range(16):
        selected = tuple((m >> j) % 2 for j in range(4))
        catch(mass(weights, m) == sum(x * w for x, w in zip(selected, weights)), "support")
        vector = tuple((-1) ** j * (j + 1) * selected[j] for j in range(4))
        want = sum(weights[j] for j in range(4) for _ in range(abs(vector[j])))
        catch(rnorm(vector, weights) == want, "weighted-norm")
        for mm in range(16):
            if not (mm & m):
                catch(mass(weights, m) + mass(weights, mm) == mass(weights, mm | m), "packing-mass")
    for n in range(1, 18):
        for k in range(1, 12):
            left = sum(dyad(j) for j in range(1, n))
            catch(dyad(n) == Q(1, 1 << n), "coefficient")
            catch(budget(k, n) == k * (1 - left), "tail-budget")
            for x in (Q(1, 3), Q(3, 4), Q(1)):
                s = left * x
                if n >= k:
                    catch(spill(x, n * s) <= spill(x, k * x) + budget(k, n), "monotone-tail")
            counts[2] += 1
    for i, j, g in product(range(-8, 9), range(-8, 9), (1, 2, 3, 5, 8)):
        x, y, t = Q(i, 4), Q(j, 4), Q(g, 4)
        hol = abs(2 * i - 3 * j)
        want = max(Q(abs(i), 4), Q(abs(j), 4), Q(hol, g))
        signed = x + x - y - y - y
        catch(forward(x, y) == signed and gauge(x, y, t) == want, "graph")
        catch(in_slice(x, y, t) == (-4 <= i <= 4 and -4 <= j <= 4 and -g <= 2*i-3*j <= g), "slice")
        catch((want <= 1) == in_slice(x, y, t), "graph-ball")
        counts[3] += 1
    for a, b, e, q in product(range(-2, 3), range(-2, 3), (1, 3), (1, 2)):
        centers = (a, b)
        r, u, eta, t = Q(q, 2), Q(e, 3), Q(1, 11), Q(e, 7)
        expected = (r + r) * u + max(a, -a) + max(b, -b)
        v = shifted_bound(u, r, centers)
        catch(v == expected, "translated-interval")
        catch(threshold(r, t) == q * t and max_error(r, eta) == q * eta, "scale")
        for c in centers:
            for s, sg in product((-u, u), (-1, 1)):
                z = c + q * (s + sg * eta)
                catch(abs(z - clip(z, v)) <= max_error(r, eta), "translated-error")
        counts[4] += 1
    return " ".join(map(str, counts))


# MUTATIONS
CHANGES = [
    ("max(-u, min(x, u))", "max(0, min(x, u))"),
    ("min(x, u)", "min(x, u + 1)"),
    ("abs(x) - u, 0", "x - u, 0"),
    ("abs(x) - u, 0", "abs(x) - u, 1"),
    ("a - max(b, c)", "a - min(b, c)"),
    ("a - max(b, c)", "a - max(b, c) - 1"),
    ("min(a, b) + min(a, c)", "min(a, b) + max(a, c)"),
    ("min(a, b) + min(a, c)", "min(a, b) - min(a, c)"),
    ("Q(1, 2 ** n)", "Q(1, 3 ** n)"),
    ("Q(1, 2 ** n)", "Q(1, 2 ** (n + 1))"),
    ("k * Q(1, 2 ** (n - 1))", "k * Q(1, 2 ** n)"),
    ("k * Q(1, 2 ** (n - 1))", "Q(1, 2 ** (n - 1))"),
    ("2 * x - 3 * y", "2 * x + 3 * y"),
    ("2 * x - 3 * y", "x - 3 * y"),
    ("abs(forward(x, y)) * Q(1, t)", "abs(forward(x, y)) * t"),
    ("max(abs(x), abs(y), abs(forward", "min(abs(x), abs(y), abs(forward"),
    ("max(abs(x), abs(y)) <= 1", "max(abs(x), abs(y)) < 1"),
    ("abs(forward(x, y)) <= t", "abs(forward(x, y)) < t"),
    ("sum(abs(c) for c in centers)", "sum(c for c in centers)"),
    ("2 * r * u + sum", "r * u + sum"),
    ("return 2 * r * t", "return r * t"),
    ("return 2 * r * t", "return 2 * t"),
    ("return 2 * r * eta", "return r * eta"),
    ("return 2 * r * eta", "return 2 * r"),
    ("if mask & (1 << j)", "if mask & (1 << (j+1))"),
    ("if mask & (1 << j)", "if not mask & (1 << j)"),
    ("abs(a) * b for a, b", "a * b for a, b"),
    ("abs(a) * b for a, b", "abs(a) + b for a, b"),
]


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    try:
        results = probe()
    except ValueError as exc:
        print("KILLED", exc)
        return 7
    if sys.argv[1:] == ["--probe"]:
        print(results)
        return 0
    catch(not sys.argv[1:], "usage")
    src = Path(__file__).read_bytes()
    catch(all(c < 128 for c in src) and b"\r" not in src and src.endswith(b"\n"), "ASCII LF")
    catch(max(map(len, src.splitlines())) <= 115 and not src.startswith(b"#!"), "style")
    tree = ast.parse(src)
    catch(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "forbidden syntax")
    catch(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "float")
    head, tail = src.decode("ascii").split("\n# MUTATIONS\n", 1)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    seen = set()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(CHANGES):
            catch(head.count(old) == 1 and old != new, "bad mutation")
            body = head.replace(old, new) + "\n# MUTATIONS\n" + tail
            catch(body not in seen, "duplicate")
            seen.add(body)
            name = Path(tmp).joinpath("case_%02d.py" % i)
            name.write_bytes(body.encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [str(name), "--probe"], capture_output=True)
            killed = proc.returncode == 7 and proc.stdout.startswith(b"KILLED ") and not proc.stderr
            catch(killed, "survivor %d" % i)
    print("finite cases [clip packing dyadic graph translated]:", results)
    print("physical source mutants killed:", len(seen))
    print("Finite checks are not proofs of compactness, dual density or order continuity.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
