import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path


class Mismatch(Exception):
    pass


def eq(actual, reference, label):
    if actual != reference:
        raise Mismatch(label)


def primitive(w):
    if len(w) == 0:
        return False
    for step in range(1, len(w)):
        times, rem = divmod(len(w), step)
        if rem == 0 and w == w[:step] * times:
            return False
    return True


def rotate_test(w):
    starts = range(1, len(w))
    return bool(w) and all(w[h:] + w[:h] != w for h in starts)


def mu_table(bound):
    result = [0, 1] + [0] * bound
    for d in range(1, bound + 1):
        for multiple in range(d + d, bound + 1, d):
            result[multiple] -= result[d]
    return result


def compose(t, u):
    return tuple(u[i] for i in t)


def power(t, exponent):
    value = tuple(range(len(t)))
    while exponent:
        if exponent & 1:
            value = compose(value, t)
        t = compose(t, t)
        exponent >>= 1
    return value


def monoid(letters):
    unit = tuple(range(len(letters[0])))
    elts = [unit]
    ids = {unit: 0}
    edges = []
    for t in elts:
        row = []
        for symbol in letters:
            nxt = compose(t, symbol)
            if nxt not in ids:
                ids[nxt] = len(elts)
                elts.append(nxt)
            row.append(ids[nxt])
        edges.append(tuple(row))
    return elts, edges


def walk(v, rows):
    out = [0] * len(rows)
    for count, row in zip(v, rows):
        for dst in row:
            out[dst] += count
    return out


def tree_of_counts(rows, length):
    v = [1] + [0] * (len(rows) - 1)
    levels = [v]
    for step in range(length):
        v = walk(v, rows)
        levels.append(v)
    return levels


def denominator(rows):
    size = len(rows)
    traces = [0] * (size + 1)
    for start in range(size):
        v = [int(i == start) for i in range(size)]
        for k in range(1, size + 1):
            v = walk(v, rows)
            traces[k] += v[start]
    coeff = [1]
    for k in range(1, size + 1):
        s = sum(coeff[k - i] * traces[i] for i in range(1, k + 1))
        q, r = divmod(-s, k)
        eq(r, 0, "newton-integer")
        coeff.append(q)
    return coeff


def root_counts(elts, levels, finals, d):
    accepts = [i for i, t in enumerate(elts) if power(t, d)[0] in finals]
    return [0] + [sum(level[i] for i in accepts) for level in levels[1:]]


def numerator(den, seq):
    return [sum(den[j] * seq[n - j] for j in range(n + 1)) for n in range(len(den))]


def evaluation(poly, order):
    return sum(Fraction(a * math.comb(j, order), 1 << (j - order))
               for j, a in enumerate(poly) if j >= order)


def density(den, num):
    order = next(i for i in range(len(den)) if evaluation(den, i))
    if order == 0:
        return Fraction(0)
    for i in range(order - 1):
        eq(evaluation(num, i), 0, "at-most-simple-pole")
    top = -2 * evaluation(num, order - 1)
    return Fraction(top, evaluation(den, order))


def shell_zero(den, prime, d):
    residues = [Fraction(0)] * prime
    for j, a in enumerate(den):
        times, index = divmod(j * d, prime)
        residues[index] += Fraction(a, 1 << times)
    return not any(residues)


def isprime(n):
    return n >= 2 and all(n % i for i in range(2, math.isqrt(n) + 1))


def shell_prime(size, states):
    period = math.factorial(states)
    n = max(size + 1, 3)
    while n % period != 1 % period or not isprime(n):
        n += 1
    return n


def count_primitive(seq_by_d, mob, n):
    total = 0
    for d in range(1, n + 1):
        quotient, rem = divmod(n, d)
        if rem == 0:
            total += mob[d] * seq_by_d[d][quotient]
    return total


def bounded_bit(blocks, counts, at):
    start = 0
    for word, number in zip(blocks, counts):
        end = start + len(word) * number
        if start <= at < end:
            return word[(at - start) % len(word)]
        start = end
    raise Mismatch("bad-position")


def bounded_q(blocks, counts):
    length = sum(len(w) * k for w, k in zip(blocks, counts))
    def same(s):
        return all(bounded_bit(blocks, counts, x) == bounded_bit(blocks, counts, (x + s) % length)
                   for x in range(length))
    return length > 0 and not any(same(s) for s in range(1, length))


def orbit(letters, word, start=0):
    for x in word:
        start = letters[x][start]
    return start


def direct(letters, finals, limit):
    totals = [0] * (limit + 1)
    for n in range(1, limit + 1):
        for word in itertools.product((0, 1), repeat=n):
            if orbit(letters, word) in finals and primitive(word):
                totals[n] += 1
    return totals


def inspect(letters, choices, limit, rows_to_log):
    elts, rows = monoid(letters)
    size = len(rows)
    den = denominator(rows)
    levels = tree_of_counts(rows, max(limit, size + 2))
    p = shell_prime(size, len(letters[0]))
    eq(all(not shell_zero(den, p, d) for d in range(1, p)), True, "small-index-shell")
    eq(shell_zero(den, p, p), True, "own-shell")
    eq(den[0], 1, "unit")
    rank = min(len(set(t)) for t in elts)
    for j, t in enumerate(elts):
        for x in (0, 1):
            target = tuple(letters[x][t[i]] for i in range(len(t)))
            eq(elts[rows[j][x]], target, "action-law")
        if len(set(t)) == rank:
            eq(power(t, p), t, "stable-power")
    eq([sum(v) for v in levels], [1 << k for k in range(len(levels))], "all-walks")
    mob = mu_table(limit)
    for finals in choices:
        seqs = {d: root_counts(elts, levels, finals, d) for d in range(1, limit + 1)}
        nums = numerator(den, seqs[1])
        for n in range(len(den), len(levels)):
            eq(sum(den[j] * seqs[1][n - j] for j in range(len(den))), 0, "resolvent")
        c = density(den, nums)
        other = numerator(den, root_counts(elts, levels, finals, p))
        eq(density(den, other), c, "principal-part")
        measured = direct(letters, finals, limit)
        formula = [0] + [count_primitive(seqs, mob, n) for n in range(1, limit + 1)]
        eq(formula, measured, "masked-mobius")
        if len(letters[0]) == 2 and c == 0:
            eq(sum(formula[2:]), 0, "two-state-sparse")
        rows_to_log.append((size, p, tuple(sorted(finals)), str(c), tuple(formula)))


def coded(w):
    bricks = ("10", "100")
    return "".join(bricks[i] for i in w)


def code_checks(limit):
    images = set()
    for n in range(limit + 1):
        for w in itertools.product((0, 1), repeat=n):
            c = coded(w)
            eq("11" in c, False, "code-admissible")
            eq(c.count("1"), n, "code-marks")
            eq(c in images, False, "code-unique")
            images.add(c)
            eq(primitive(w), rotate_test(c), "code-reflects")
    eq(coded((0, 1, 0)), "1010010", "code-order")


def golden_slice():
    letters = ((0, 0, 2), (1, 2, 2))
    elts, rows = monoid(letters)
    levels = tree_of_counts(rows, 28)
    den = denominator(rows)
    line = [1, 2]
    circle = [2, 1]
    for n in range(2, len(levels)):
        line.append(line[-1] + line[-2])
        circle.append(circle[-2] + circle[-1])
    for d in range(1, 29):
        seq = root_counts(elts, levels, {0, 1}, d)
        eq(seq[1:], (line if d == 1 else circle)[1:], "golden-root-counts")
    eq(density(den, numerator(den, [0] + line[1:])), 0, "golden-sparse")
    eq(circle[:6], [2, 1, 3, 4, 7, 11], "lucas")
    return letters


def audit(short):
    eq(mu_table(12)[:13], [0, 1, -1, -1, 0, -1, 1, -1, 0, 0, 1, -1, 0], "mu")
    eq(power((1, 2, 0), 0), (0, 1, 2), "zero-power")
    eq(power((1, 2, 0), 11), (2, 0, 1), "eleven-power")
    for n in range(9):
        for w in itertools.product((0, 1), repeat=n):
            eq(primitive(w), rotate_test(w), "cyclic-oracle")
    eq(primitive((0,)), True, "singleton")
    eq(primitive(()), False, "empty")
    eq(denominator([(0, 1), (0, 1)]), [1, -2, 0], "known-determinant")
    eq(root_counts([(0,)], [[1], [2]], {0}, 1), [0, 2], "no-empty")
    eq(numerator([1, -1, -1], [0, 1, 3]), [0, 1, 2], "known-numerator")
    eq(evaluation([2, 3, 4], 1), 7, "local-evaluation")
    eq(density([1, -2], [0, 2]), 1, "unit-density")
    eq(density([1, -2], [0, 1]), Fraction(1, 2), "half-density")
    eq(shell_zero([1, -2], 7, 7), True, "cyclotomic-eval")
    eq(shell_zero([1, -2], 7, 1), False, "cyclotomic-avoid")
    eq(shell_zero([1, 0, -4], 7, 7), True, "cyclotomic-quadratic")
    eq([isprime(n) for n in [1, 2, 4, 9, 17]], [False, True, False, False, True], "primes")
    eq([shell_prime(7, 3), shell_prime(3, 2), shell_prime(4, 4), shell_prime(1, 1)],
       [13, 5, 73, 3], "admissible-primes")
    code_checks(5 if short else 10)
    rows = []
    maps = list(itertools.product((0, 1), repeat=2))
    for letters in itertools.product(maps, repeat=2):
        inspect(letters, [set(), {0}, {1}, {0, 1}], 5 if short else 9, rows)
    for letters in [((1, 0, 2), (1, 2, 0)), ((1, 2, 0), (0, 0, 1)), ((1, 2, 2), (0, 0, 0))]:
        inspect(letters, [{0}, {1, 2}], 6 if short else 12, rows)
    inspect(golden_slice(), [{0, 1}], 7 if short else 14, rows)
    tested = 0
    for blocks in [("aa", "ab", "ba"), ("aba", "b", "aa"), ("ab", "ab", "ab"), ("a", "ab", "baa")]:
        for counts in itertools.product(range(3 if short else 5), repeat=3):
            w = "".join(s * n for s, n in zip(blocks, counts))
            eq(bounded_q(blocks, counts), primitive(w), "bounded-Presburger")
            eq("".join(bounded_bit(blocks, counts, x) for x in range(len(w))), w, "bounded-symbol")
            tested += 1
    return len(rows), tested, hashlib.sha256(repr(rows).encode("ascii")).hexdigest()


def changes():
    return [
        ("if len(w) " + "== 0:", "if len(w) <= 1:"),
        ("range(1, " + "len(w)):", "range(2, len(w)):"),
        ("rem == 0 and " + "w == w[:step]", "rem != 0 and w == w[:step]"),
        ("starts = " + "range(1,", "starts = range(0,"),
        ("return bool(w) " + "and all", "return True and all"),
        ("result = [0, " + "1] +", "result = [0, 2] +"),
        ("result[multiple] " + "-= result[d]", "result[multiple] += result[d]"),
        ("tuple(u[i] " + "for i in t)", "tuple(t[i] for i in u)"),
        ("value = tuple(" + "range(len(t)))", "value = t"),
        ("if exponent " + "& 1:", "if exponent & 0:"),
        ("t = compose(" + "t, t)", "t = tuple(t)"),
        ("out[dst] " + "+= count", "out[dst] += 2 * count"),
        ("v = [1] + " + "[0] *", "v = [2] + [0] *"),
        ("traces[k] " + "+= v[start]", "traces[k] += 2 * v[start]"),
        ("divmod(-s" + ", k)", "divmod(s, k)"),
        ("power(t, d)[0] " + "in finals", "power(t, 1)[0] in finals"),
        ("return [0] + " + "[sum(level[i]", "return [1] + [sum(level[i]"),
        ("den[j] * seq[" + "n - j]", "den[j] * seq[j]"),
        ("1 << (j " + "- order)", "1 << j"),
        ("top = -2 " + "* evaluation", "top = -1 * evaluation"),
        ("divmod(j * " + "d, prime)", "divmod(j, prime)"),
        ("Fraction(a, 1 << " + "times)", "Fraction(a, 1 << (2 * times))"),
        ("return n >= 2 " + "and all", "return n >= 3 and all"),
        ("period = math." + "factorial(states)", "period = 1"),
        ("n = max(size " + "+ 1, 3)", "n = max(size, 3)"),
        ("total += mob[d] " + "* seq_by_d[d][quotient]", "total += seq_by_d[d][quotient]"),
        ("end = start + " + "len(word) * number", "end = start + len(word) * (number + 1)"),
        ("word[(at - start) " + "% len(word)]", "word[at % len(word)]"),
        ("length > 0 and not " + "any(same(s)", "length > 1 and not any(same(s)"),
        ('bricks = ("10", ' + '"100")', 'bricks = ("10", "110")'),
        ('join(bricks[i] ' + 'for i in w)', 'join(bricks[0] for i in w)'),
        ("line = [1, " + "2]", "line = [1, 1]"),
        ("circle.append(circle[-2]" + " + circle[-1])", "circle.append(circle[-2] + circle[-2])"),
        ("(line if d == 1 " + "else circle)", "(line if d >= 1 else circle)"),
        ("(x + s) % " + "length)", "(x + 0) % length)"),
    ]


def physical():
    text = Path(__file__).read_bytes()
    eq(all(c < 128 and c not in (13, 47, 92) for c in text), True, "ascii-lf")
    eq(text.endswith(bytes([10])), True, "last-lf")
    eq(max(map(len, text.splitlines())) <= 115, True, "line-width")
    eq(bytes([42, 42]) in text, False, "double-star")
    entries = changes()
    eq(len(set(a for a, b in entries)), len(entries), "unique-changes")
    modes = [[], ["-O"]]
    with tempfile.TemporaryDirectory() as temp:
        for i, (a, b) in enumerate(entries):
            aa, bb = a.encode("ascii"), b.encode("ascii")
            eq(text.count(aa), 1, "unique-anchor-" + str(i + 1))
            mutant = Path(temp).joinpath("mutant" + str(i) + ".py")
            mutant.write_bytes(text.replace(aa, bb, 1))
            for flags in modes:
                args = [sys.executable] + flags + [str(mutant), "--probe"]
                run = subprocess.run(args, capture_output=True, timeout=45)
                eq(run.returncode, 3, "kill-code-" + str(i + 1))
                eq(run.stdout.startswith(b"MISMATCH "), True, "semantic-kill-" + str(i + 1))
                eq(run.stderr, b"", "clean-kill-" + str(i + 1))
    return len(entries)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["--probe"]:
        audit(True)
        return
    masks, bounded, digest = audit(False)
    print("masks", masks, "bounded", bounded)
    print("counts-sha256", digest)
    if sys.argv[1:] == ["--self-test"]:
        print("physical-mutants", physical(), "normal-and-optimized")
    elif sys.argv[1:]:
        raise Mismatch("unknown-mode")
    print("PRIMITIVE_WORDS_PRIME_SHELLS_VERIFIED")


if __name__ == "__main__":
    try:
        main()
    except Mismatch as exc:
        print("MISMATCH", exc)
        sys.exit(3)
