"""Independent finite checks for the regular prime manuscript; standard library only."""
from itertools import product
from pathlib import Path
import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, label):
    if not ok:
        raise ValueError(label)


# Multiplicative valuation representatives of Z_(2) x F3 in Q x F3.
# None means the EXACT zero, never a high-valuation tail.
def plus(v, w):
    return None if v is None or w is None else v + w


def mul(a, b):
    i, x = a
    j, y = b
    return plus(i, j), (x * y) % 3  # M01


def inside(a, threshold):
    return a[0] is None or a[0] >= threshold  # M02


def reg(a):
    return a[0] is not None and a[1] != 0  # M03


def product_rings():
    window = [(i, e) for i in [None, *range(-7, 8)] for e in range(3)]
    domain = [w for w in window if inside(w, 0)]
    need(mul((1, 0), (2, 1)) == (3, 0), "singular component annihilation")
    tests = singular = 0
    for j in range(-2, 4):
        # A single generator suffices for t^jD x F3 as an R-module.
        gen = (j, 1)
        polar = [a for a in window if inside(mul(a, gen), 0)]
        for t in [(v, e) for v in [None, *range(-2, 4)] for e in range(3)]:
            dr = []
            for w in domain:
                lhs = inside(mul(w, t), j)
                rhs = all(inside(mul(mul(w, t), h), 0) for h in polar)
                need(lhs == rhs, "double colon")
                intersect = j if t[0] is None else max(0, j - t[0])  # M04
                expected = True if t[0] is None else inside(w, intersect)
                need(lhs == expected, "preimage valuation")
                if lhs:
                    dr.append(w)
                tests += 1
            for w in dr:
                if j == 0 and not inside(mul(t, w), 1):
                    need(any(reg(a) and not inside(mul(t, a), 1) for a in dr), "regular selection")
    # Lift actual singular representatives of finite truncated rings
    # (Z/2^m) x F3 using exact integer lifts in Z_(2) x F3.
    # A finite ring alone has no regular nonunits. Never call an even
    # residue regular in the truncated first factor.
    for m in (3, 4):
        modulus = 1 << m
        for cpower in range(1, m):
            c = 1 << cpower
            rows = [(r, e) for r in range(modulus) if r % c for e in range(3)]
            for (aa, ae), (bb, be) in product(rows, repeat=2):
                for ss in (1, 3, 5):
                    if (ae * be) % 3 or (aa * bb) % ss:
                        continue
                    hh = (aa * bb) // ss
                    # (aa,ae)(bb,be) = (ss,0)(hh,1); ss is a DVR unit.
                    # Choose a=(aa,1), b=(bb,1), d=(ss,1).
                    dd = ss  # M05
                    regular_lift = aa > 0 and bb > 0 and hh > 0 and dd % 2 == 1
                    need(regular_lift and aa * bb == dd * hh, "exact singular lift")
                    need((aa * bb) % modulus == (ss * hh) % modulus, "truncated first component")
                    need(aa % c and bb % c, "nonmembership in cR")
                    need((ae == 0 or be == 0) and (ss % 2) != 0, "singular outside P")
                    singular += 1
    need(singular > 1000 and reg((2, 2)) and not reg((None, 1)) and not reg((2, 0)), "coverage")
    return tests, singular


# Finite Laurent polynomials over F2 as sets of exponents; no cutoff in products.
def pmul(a, b):
    res = set()
    for i in a:
        for j in b:
            res.symmetric_difference_update({i + j})  # M06
    return res


def dual(a, b):
    x, y = a
    z, w = b
    return pmul(x, z), pmul(x, w) ^ pmul(y, z)  # M07


def integ(p):
    return not p or min(p) >= 0  # M08


def dual_model():
    pol = [{i for i in range(4) if mask & (1 << i)} for mask in range(16)]
    ntest = 0
    for a, b in product(pol, repeat=2):
        for j in range(1, 7):
            witness = ({0}, {-j})
            z, nil = dual((a, b), witness)
            need(z == a, "scalar component")
            expected = not a or min(a) >= j  # no cancellation with b of negative terms
            need(integ(nil) == expected, "dual conductor boundary")
            if a and j == min(a) + 1:
                need(not integ(nil), "escape from each regular candidate")
            ntest += 1
            v = ({0}, set())
            for power in range(1, 7):
                v = dual(v, witness)
                need(v == ({0}, {-j} if power % 2 else set()), "dual powers")
                need(all(integ(p) for p in dual(({j}, set()), v)), "one denominator")
            a0, b0 = dual((set(), b), ({j}, {-j-5}))
            need(not a0 and integ(b0), "nil conductor survives")
    return ntest


def balance(a, n):
    x, s, f, g = a
    return x + n * f == s + n * g  # M09


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def divisors(top, n, in_d):
    out = []
    for d in product(*(range(t + 1) for t in top)):
        if balance(d, n):
            grade = d[0] + n * d[2]
            if not in_d or grade != 1:  # M10
                out.append(d)
    return out


def segre():
    states = 0
    for n in range(4, 19):
        zero = (0, 0, 0, 0)
        for atom in [(n, 0, 0, 1), (0, n, 1, 0)]:
            need(divisors(atom, n, False) == [zero, atom], "local atoms A and B")
        u = (2, 2, 0, 0)
        need(divisors(u, n, True) == [zero, u], "grade-two atom")
        top = (n - 2, n - 2, 1, 1)
        ds = divisors(top, n, True)
        need(all(a[0] == a[1] and a[2] == a[3] for a in ds), "balanced divisor classification")
        dsset = set(ds)
        lengths = {zero: 0}
        atoms = []
        for a in sorted(dsset - {zero}, key=sum):
            splits = [(b, minus(a, b)) for b in atoms if minus(a, b) in lengths]
            if not splits:
                lengths[a] = 1
                atoms.append(a)
            else:
                lengths[a] = min(lengths[c] + 1 for b, c in splits)
        pure = {a[0] for a in atoms if not a[2]}
        dec = {a[0] for a in atoms if a[2]}
        pc = 3  # M11
        dc = 1  # M12
        need(pure == set(range(2, min(pc, n - 2) + 1)) and dec == set(range(dc + 1)), "atomic exponent caps")
        bound = 2 + (n - 1) // 3  # M13
        need(bound == 2 + next(k for k in range(n) if 3 * k >= n - 3), "ceiling formula")
        need(1 + lengths[top] >= bound, "unbounded tame obstruction")
        states += len(ds)
    return states


def total(a, b):
    return tuple(x + y for x, y in zip(a, b))


def ins(a):
    return min(a) >= 0 and a[0] + a[1] == a[2] + a[3]


def ind(a):
    return ins(a) and a[0] + a[1] != 1


def prime_face():
    # Coefficients x,y,s,t. Colon (D:n) on balanced Laurent monomials.
    grades = [(i, k-i, j, k-j) for k in range(5) for i in range(k+1) for j in range(k+1)]
    tests = [r for r in grades if sum(r) == 4]
    shift = (-1, 1, 0, 0)  # M14
    frac = total(shift, (0, 2, 0, 2))
    count = 0
    for q in product(range(-2, 5), repeat=4):
        if q[0] + q[1] != q[2] + q[3]:
            continue
        need(all(ind(total(q, z)) for z in tests) == ins(q), "D:n")
        cond = ins(q) and sum(q) >= 4
        need(all(ind(total(q, z)) for z in grades) == cond, "D:S")
        # Exterior multiplier frac belongs to (D:L). For integral w, this
        # same multiplier separates every outside monomial from L_v.
        face = ind(q) and q[0] > 0  # M15
        need(face == (ind(q) and ins(total(shift, q))), "fractional-colon face")
        need(face == (ind(q) and ind(total(frac, q))), "divisorial separator")
        count += 1
    elements = [r for r in grades if ind(r)]
    for a, b in product(elements, repeat=2):
        need((total(a, b)[0] > 0) == (a[0] > 0 or b[0] > 0), "prime monomial face")
    need((2, 0, 2, 0) in elements and (0, 2, 0, 2) in elements, "strict containment witnesses")
    return count, len(elements) ** 2


def run():
    return product_rings(), dual_model(), segre(), prime_face()


CHANGES = (
    "return plus(i, j), (x + y) % 3",
    "return a[0] is None or a[0] > threshold",
    "return a[0] is not None or a[1] != 0",
    "intersect = j if t[0] is None else max(0, j + t[0])",
    "dd = 2 * ss",
    "res.symmetric_difference_update({i - j})",
    "return pmul(x, z), pmul(x, w) & pmul(y, z)",
    "return not p or min(p) > 0",
    "return x + n * f == s + (n - 1) * g",
    "if not in_d or grade != 2:",
    "pc = 4",
    "dc = 2",
    "bound = 2 + (n - 3) // 3",
    "shift = (1, -1, 0, 0)",
    "face = ind(q) and q[0] >= 0",
)


def mutations():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines()
    for i, replacement in enumerate(CHANGES, 1):
        tag = "# M%02d" % i
        idx, = (k for k, line in enumerate(lines) if line.endswith(tag))
        mutant = lines[:]
        indent = lines[idx][:len(lines[idx]) - len(lines[idx].lstrip())]
        mutant[idx] = indent + replacement
        env = {"__name__": "referee_variant", "__file__": __file__}
        exec(compile("\n".join(mutant), "<mutation-%d>" % i, "exec"), env)
        try:
            env["run"]()
        except ValueError:
            continue
        raise ValueError("survived: " + tag)
    print("edits killed with ValueError: %d/%d" % (len(CHANGES), len(CHANGES)))


if __name__ == "__main__":
    need(sys.argv[1:] in ([], ["--mutate"]), "usage: [--mutate]")
    print("product, dual, Segre, colon/prime:", run())
    if sys.argv[1:]:
        mutations()
