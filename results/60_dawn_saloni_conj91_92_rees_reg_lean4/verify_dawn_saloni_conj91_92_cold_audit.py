"""Definition-first integer audit. Standalone CPython 3.9+, standard library."""
import ast
import inspect
import itertools
import math
import pathlib
import sys


class CheckError(Exception):
    pass


def require(ok, note):
    if not ok:
        raise CheckError(note)


# The production arithmetic consists of the seven functions below.
def closure(coins, top):
    """Boolean bounded knapsack, unlimited multiplicity per denomination."""
    mask = (1 << (top + 1)) - 1
    bits = 1
    for a in coins:
        shift = a
        while shift <= top:
            bits |= (bits << shift) & mask
            shift *= 2
    return bits


def gaps(coins):
    """Complement on the nonnegative integers, as one integer bit set."""
    stride = min(coins)
    high = 2 * max(coins)
    require(math.gcd(*coins) == 1, "non-numerical semigroup")
    while True:
        reached = closure(coins, high)
        missing = ((1 << (high + 1)) - 1) ^ reached
        if missing.bit_length() <= high + 1 - stride:
            return missing
        high *= 2


def reverse(bits, width):
    """Mirror a zero-padded bit vector of exactly width bits."""
    nbytes = (width + 7) // 8
    table = bytes(int(format(i, '08b')[::-1], 2) for i in range(256))
    raw = bits.to_bytes(nbytes, 'little')
    flipped = int.from_bytes(raw.translate(table), 'big')
    return flipped >> (8 * nbytes - width)


def split(left, right, window):
    """Test both directions of a colour change between successive barriers."""
    wall = left & right
    free = window ^ wall
    a = left ^ wall
    b = right ^ wall
    for start, end in ((a, b), (b, a)):
        carry_in = (free + start) ^ free ^ start
        if carry_in & end:
            return True
    return False


def next_sum(current, positive):
    """One complete Minkowski step; 0 is always an available summand."""
    total = current
    for move in positive:
        total |= current << move
    return total


def audit(s, probes=(), least=0):
    """Full finite scan; no claimed invariant or family formula is input."""
    d = s[-1]
    require(tuple(sorted(set(s))) == s and s[0] == 0 and len(s) >= 3,
            "invalid exponent set")
    holes_s = gaps(s[1:])
    holes_t = gaps(tuple(d - a for a in s[:-1]))
    fs = holes_s.bit_length() - 1
    ft = holes_t.bit_length() - 1
    bound = (fs + ft + 1) // d
    last = max(least, 1, bound, max((n for n, x in probes), default=0))
    cap = max(last * d, ft)
    reversed_holes = reverse(holes_t, cap + 1)
    rj = rf = None
    split_ns, dims, obs = [], [], {}
    current = 1
    n = 0
    while True:
        nd = n * d
        win = (1 << (nd + 1)) - 1
        sside = win & ~holes_s
        tside = win & ~(reversed_holes >> (cap - nd))
        diamond = sside & tside
        require(current & ~diamond == 0, "sumset outside diamond")
        diff = diamond ^ current
        dims.append(bin(diff).count("1") if diff else 0)
        for level, x in probes:
            if level == n:
                require(0 <= x <= nd, "probe outside window")
                obs[(level, x)] = tuple((v >> x) & 1 for v in (sside, tside, current))
        if n >= 1 and n <= bound and split(sside, tside, win):
            split_ns.append(n)
        nxt = next_sum(current, s[1:])
        if rj is None and nxt == (current | (current << d)):
            rj = n
        if rf is None and rj is not None and diff == 0:
            rf = n
        if n == last:
            if rf is not None:
                break
            last = 2 * last + 1
            newcap = max(last * d, cap)
            reversed_holes <<= newcap - cap
            cap = newcap
        n += 1
        current = nxt
    largest = max(split_ns, default=0)
    rr = max(rf, largest + 1)
    return (fs, ft, rj, rf, largest, rr), tuple(dims), tuple(split_ns), obs


def family(m):
    """Evaluate and cross-check identities; independent of the enumeration."""
    require(m >= 2, "parameter domain")
    p = 2*m + 6
    q = 2*p - 1
    u = 8*m*m + 16*m - 12
    d = 32*m**3 + 164*m*m + 154*m - 151
    h = 8*m*m + 18*m - 17
    ell = p - 1
    ce = p*q - m - 3
    f = p*q - p - q
    require((q, ell, ce) == (4*m+11, 2*m+5, 8*m*m+45*m+63), "parameters")
    require(u == (4*m-2)*ell-2 and ell*d-ce*u == 1, "Bezout")
    require(0 < p*u < q*u < d and math.gcd(p*u, q*u, d) == 1, "domain")
    require(d == p*p + h*q and 0 < p < q-1 and h >= 51, "standard d")
    require(f == 8*m*m+40*m+49 and f > p, "Frobenius of P")
    require(h+1 == u+2*m-4 and p+h > 1+h >= u, "cost inequality")
    for i in range(q):
        j, carry = (i+p) % q, (i+p) // q
        delta = j+h+carry*p-i
        require(j*p + (h+carry*p)*q == i*p+d, "normalize d")
        require(delta == (p+h if i <= p-2 else 1+h), "cost increment")
    na = (q-1)*p + (h-1)*q
    nb = (p-1)*p + (h+p-1)*q
    ca, cb = q+h-2, 2*p+h-2
    require(na == d+f-p*p and nb == d+f and nb > na, "sector values")
    require((ca, cb) == (8*m*m+22*m-8, 8*m*m+22*m-7), "sector costs")
    va = (ca-1)*d-u*na
    vb = (cb-1)*d-u*nb
    require(d-q*u == 12*m*m+26*m-19 > 0 and
            d-p*u == 16*m**3+84*m*m+82*m-79 > 0, "slopes")
    require(va-vb == u*p*p-d == 32*m**4+224*m**3+460*m*m+134*m-281 > 0,
            "upper corner")
    fs, ft = u*nb-d, va
    k = 8*m*m+23*m-8
    rem = 28*m**3+142*m*m+131*m-129
    require(fs+ft+1 == (ca-2)*d+u*p*p+1 == k*d+rem, "upper bound")
    require(0 < rem < d and d-rem == 4*m**3+22*m*m+23*m-22, "remainder")
    n1 = (p-2)*p+(h+p-1)*q
    n2 = (q-1)*p+(h-m-4)*q
    c1, c2 = 2*p+h-3, q-1+h-m-4
    require((m+3)*(2*p-q) == p*p-(m+3)*q == m+3, "witness identity")
    require(n1 == nb-p and n1-ce == n2 and 0 < h-m-4 == 8*m*m+17*m-21 <= h-1,
            "witness coordinates")
    require(c1 == 8*m*m+22*m-8 and c2 == 8*m*m+21*m-11, "witness cost")
    x = u*n1-d
    require(x+1 == u*n2+(ell-1)*d and 0 <= x < x+1 <= k*d, "split range")
    require(c1-1 <= k and c2+ell-1 == k+1 and ell-1 == 2*m+4 >= 0, "split signs")
    require(k+1-cb == m, "prescribed gap")
    return (0, p*u, q*u, d), (fs, ft, cb, cb, k, k+1), x


# Independent tiny oracles used for contract and mutation checks, not by audit().
def oracle(name, fn):
    if name == 'closure':
        for coins, top in [((2, 5), 18), ((3,), 3), ((3, 7), 25)]:
            keep = {0}
            for i in range(1, top+1):
                if any(i-a in keep for a in coins):
                    keep.add(i)
            require(fn(coins, top) == sum(1 << i for i in keep), "knapsack oracle")
    elif name == 'gaps':
        for a, expected in [((4, 7), (1,2,3,5,6,9,10,13,17)),
                            ((1, 3), ()), ((3, 4), (1,2,5))]:
            require(fn(a) == sum(1 << i for i in expected), "conductor oracle")
    elif name == 'reverse':
        for width in (5, 8, 9, 21):
            for i in range(width):
                require(fn(1 << i, width) == 1 << (width-1-i), "mirror oracle")
    elif name == 'split':
        for states in itertools.product(range(4), repeat=4):
            left = sum((z & 1) << i for i, z in enumerate(states))
            right = sum((z >> 1) << i for i, z in enumerate(states))
            expect = any(1 in states[i:j] and 2 in states[i:j] and 3 not in states[i:j]
                         for i in range(4) for j in range(i+1, 5))
            require(fn(left, right, 15) == expect, "interval oracle")
    elif name == 'next_sum':
        for old, coins in [((0,), (3,)), ((0, 2, 5), (2, 5)), ((2, 6), (1, 4))]:
            ans = {v+w for v in old for w in (0,)+coins}
            require(fn(sum(1 << v for v in old), coins) == sum(1 << v for v in ans),
                    "sumset oracle")
    elif name == 'audit':
        require(fn((0, 1, 2))[0] == (-1, -1, 1, 1, 0, 1), "square oracle")
        raw, dim, levels, obs = fn((0,128,176,304,395), ((9,1280),(25,6678)), 30)
        require(raw == (7029,3288,25,25,25,26), "five-generator invariants")
        require(dim == (0,)*9+(1,)*16+(0,)*6 and 25 in levels and 26 not in levels,
                "five-generator levels")
        require(obs == {(9,1280):(1,1,0),(25,6678):(1,0,0)}, "membership oracle")
    elif name == 'family':
        s, inv, x = fn(2)
        require(s == (0,520,988,1069) and inv[2:] == (69,69,70,71), "family oracle")
        require(x >= 0, "nonnegative")
    else:
        raise CheckError("unclassified production function")


def hygiene(source):
    for t in ast.walk(ast.parse(source)):
        require(not isinstance(t, (ast.Div, ast.Assert)), "unsafe syntax")
        require(not (isinstance(t, ast.Constant) and type(t.value) is float), "float")
        if isinstance(t, ast.BinOp) and isinstance(t.op, ast.Pow):
            require(isinstance(t.right, ast.Constant) and type(t.right.value) is int
                    and t.right.value >= 0, "unverified exponent")
        require(not (isinstance(t, ast.Name) and t.id == 'globals'), "namespace bypass")
    require('\r' not in source, "non-LF source")


def mutations(source):
    # Only unique entire-line source anchors; line fragments avoid matching test data.
    cases = [
        (closure, "bits |="+" (bits << shift) & mask", "bits |= (bits << (shift+1)) & mask"),
        (closure, "while shift"+" <= top:", "while shift < top:"),
        (gaps, "return "+"missing", "return missing >> 1"),
        (gaps, "if missing.bit_length()"+" <= high + 1 - stride:", "if True:"),
        (reverse, "raw = bits.to_bytes"+"(nbytes, 'little')", "raw = bits.to_bytes(nbytes, 'big')"),
        (reverse, "return flipped"+" >> (8 * nbytes - width)", "return flipped"),
        (split, "wall = left"+" & right", "wall = left | right"),
        (split, "for start, end in "+"((a, b), (b, a)):", "for start, end in ((a,b),):"),
        (next_sum, "total = "+"current", "total = 0"),
        (next_sum, "total |= current"+" << move", "total |= current << (move+1)"),
        (audit, "rj = "+"n", "rj = n + 1"),
        (audit, "rr = max(rf,"+" largest + 1)", "rr = max(rf, largest)"),
        (family, "h = 8*m*m"+" + 18*m - 17", "h = 8*m*m + 18*m - 16"),
        (family, "n2 = (q-1)*p"+"+(h-m-4)*q", "n2 = (q-1)*p+(h-m-3)*q"),
    ]
    scope = dict(closure=closure, gaps=gaps, reverse=reverse, split=split,
                 next_sum=next_sum, require=require, math=math)
    seen = set()
    for function, old, new in cases:
        text = inspect.getsource(function)
        lines = source.splitlines()
        require(sum(row.strip() == old for row in lines) == 1 and
                sum(row.strip() == old for row in text.splitlines()) == 1, "ambiguous anchor")
        require(old not in seen, "duplicate mutation")
        seen.add(old)
        space = dict(scope)
        anchor = next(row for row in text.splitlines(True) if row.strip() == old)
        require(source.count(anchor) == 1, "nonunique full-source anchor")
        changed = text.replace(anchor, anchor.replace(old, new), 1)
        exec(compile(changed, '<mutant>', 'exec'), space)
        try:
            oracle(function.__name__, space[function.__name__])
        except CheckError:
            continue
        raise CheckError("surviving mutant: " + old)
    production = {closure, gaps, reverse, split, next_sum, audit, family}
    require({item[0] for item in cases} == production and
            all(sum(item[0] is fn for item in cases) >= 2 for fn in production),
            "incomplete mutation coverage")
    return len(seen)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    source = pathlib.Path(__file__).read_bytes().decode('utf-8')
    hygiene(source)
    for fn in (closure, gaps, reverse, split, next_sum, audit, family):
        oracle(fn.__name__, fn)
    killed = mutations(source)
    print("definition-first audit; exact integers; unique mutants: %d of %d" % (killed,killed))
    print("case | degree | phiS phiT reduction regF largestSplit regR | scanned levels")
    grid = [("five", (0,128,176,304,395)), ("zero", (0,1,2)), ("one", (0,65,182,227))]
    for tag, s in grid:
        samples = {"five": ((9,1280),(25,6677),(25,6678)),
                   "one": ((25,3256),(25,3257)), "zero": ()}[tag]
        inv, dims, levels, obs = audit(s, samples, 30)
        print(tag, s[-1], *inv, "0..%s" % (len(dims)-1))
        print("H1[0..30]", *dims[:31])
        print("split levels", *levels)
        if tag == "five":
            require(obs[(25,6677)] == (0,1,0) and obs[(25,6678)] == (1,0,0)
                    and obs[(9,1280)] == (1,1,0), "five-generator probes")
        if tag == "one":
            require(inv == (3387,2419,25,25,25,26) and not any(dims), "gap one")
            require(set(obs.values()) == {(0,1,0), (1,0,0)}, "base split witness")
        expect_levels = () if tag == "zero" else tuple(range(1,26))
        require(levels == expect_levels, "full split spectrum")
    smaller, dim, splits, obs = audit((0,64,88,152,235), ((9,640),(17,2197),(17,2198)))
    require(smaller == (2197,1797,17,17,17,18) and dim[9] == 1 and
            obs == {(9,640):(1,1,0),(17,2197):(0,1,0),(17,2198):(1,0,0)}, "bonus")
    print("smaller", 235, *smaller, "0..%s" % (len(dim)-1))
    for m in range(2, 51):
        s, target, x = family(m)
        if m <= 8:
            k = target[4]
            inv, dims, levels, obs = audit(s, ((k,x),(k,x+1)))
            require(inv == target and not any(dims), "family DP")
            require(obs == {(k,x):(0,1,0),(k,x+1):(1,0,0)}, "signed endpoint DP")
            print(m, s[-1], *inv, "0..%s" % (len(dims)-1))
    print("DP m=2..8; integer identities and inequalities m=2..50: PASS")


if __name__ == '__main__':
    main()
