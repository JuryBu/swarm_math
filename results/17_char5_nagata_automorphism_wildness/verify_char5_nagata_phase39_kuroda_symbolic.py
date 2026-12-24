"""Independent sparse symbolic checks for Phase 39. Python 3.9+, standard library."""
import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import pathlib

class CheckError(Exception):
    pass

def check(p, msg):
    if not p:
        raise CheckError(msg)

# a+bu with u^2=2, an irreducible quadratic over F5.
Z = (0, 0)
U = (0, 1)
O = (1, 0)
def add(a, b):
    return ((a[0] + b[0]) % 5, (a[1] + b[1]) % 5)

def neg(a):
    return ((-a[0]) % 5, (-a[1]) % 5)

def mul(a, b):
    return ((a[0]*b[0] + 2*a[1]*b[1]) % 5,
            (a[0]*b[1] + a[1]*b[0]) % 5)

def power(a, n):
    r = O
    while n:
        if n % 2:
            r = mul(r, a)
        a = mul(a, a)
        n //= 2
    return r

def insert(p, k, v):
    w = add(p.get(k, Z), v)
    if w == Z:
        p.pop(k, None)
    else:
        p[k] = w

def padd(p, q):
    r = p.copy()
    for k, v in q.items():
        insert(r, k, v)
    return r

def pmul(p, q):
    r = {}
    for k, v in p.items():
        for j, w in q.items():
            insert(r, tuple(a+b for a, b in zip(k, j)), mul(v, w))
    return r

def ppow(p, n):
    r = {(0, 0, 0): O}
    while n:
        if n % 2:
            r = pmul(r, p)
        p = pmul(p, p)
        n //= 2
    return r

def quotient(p):
    return {tuple(a//5 for a in k): v for k, v in p.items()
            if all(a % 5 == 0 for a in k)}

def tower(p, e):
    r = p
    for _ in range(e):
        r = quotient(r)
    return r

def frob(p, e):
    h = 5**e
    return {tuple(h*a for a in k): power(v, h) for k, v in p.items()}

def digit(k, e):
    return tuple((a//(5**e)) % 5 for a in k)

def determinant(a, b, c):
    pos = add(add(mul(a[0], mul(b[1], c[2])), mul(a[1], mul(b[2], c[0]))),
              mul(a[2], mul(b[0], c[1])))
    negs = add(add(mul(a[2], mul(b[1], c[0])), mul(a[1], mul(b[0], c[2]))),
               mul(a[0], mul(b[2], c[1])))
    return add(pos, neg(negs))

def const(c):
    return {} if c == Z else {(0, 0, 0): c}

def var(i):
    return {tuple(int(s == i) for s in range(3)): O}

def scale(p, c):
    return pmul(p, const(c))

def evaluate(p, frame):
    out = {}
    for k, c in p.items():
        row = const(c)
        for x, n in zip(frame, k):
            row = pmul(row, ppow(x, n))
        out = padd(out, row)
    return out

def write(letter, frame):
    i, c, p = letter
    r = list(frame)
    r[i] = padd(scale(r[i], c), evaluate(p, frame))
    return tuple(r)

def execute(word, f):
    for a in word:
        f = write(a, f)
    return f

def avoids(p, i):
    return all(k[i] == 0 for k in p)

def one(a, b):
    i, c, p = a
    j, d, q = b
    if i == j:
        return None
    vec = [var(i) for i in range(3)]
    if avoids(q, i):
        inv = power(d, 23)
        vec[j] = scale(padd(var(j), scale(q, neg(O))), inv)
        return b, (i, c, evaluate(p, vec))
    if avoids(p, j):
        vec[i] = padd(scale(var(i), c), p)
        return (j, d, evaluate(q, vec)), a
    return None

def merge(a, b):
    i, c, p = a
    j, d, q = b
    check(i == j, "same axis")
    return i, mul(d, c), padd(scale(p, d), q)

def expose(b, tail, limit=None):
    prefix = []
    for k, d in enumerate(tail):
        if limit is not None and k > limit:
            return None
        if b[0] == d[0]:
            i, c, p = merge(b, d)
            return prefix + [(i, O, const(O)), (i, c, padd(p, const(neg(c))))] + tail[k+1:]
        pair = one(b, d)
        if pair is None:
            return None
        u, b = pair
        prefix.append(u)
    return None

def fuse(a, word):
    prefix = []
    for k, b in enumerate(word):
        if a[0] == b[0]:
            return prefix + [merge(a, b)] + word[k+1:]
        pair = one(a, b)
        if pair is None:
            return None
        u, a = pair
        prefix.append(u)
    return None

def scan(a, word, depth=None):
    if not word:
        return None
    s = expose(word[0], word[1:], depth)
    return None if s is None else fuse(a, s)

def layered(word, key):
    keep = []
    j = 0
    while j < len(word):
        if j+2 < len(word) and word[j][0] == key:
            b,d,c = word[j:j+3]
            pair = one(b,d)
            if pair is not None and pair[1][0] == c[0]:
                u,v = pair
                keep.extend([u]+expose(v,[c]))
                j += 3
                continue
        keep.append(word[j])
        j += 1
    return keep

def coefficients(p, columns):
    return tuple(p.get(k, Z) for k in columns)

def tests():
    x, y, z = (var(i) for i in range(3))
    check(add((1, 4), (3, 4)) == (4, 3), "field addition")
    check(mul((1, 3), (2, 4)) == (1, 0), "field multiplication")
    check(neg((1, 2)) == (4, 3), "field sign")
    check(power(U, 5) == (0, 4) and power(U, 25) == U, "nonprime Frobenius")
    check(padd(x, scale(x, neg(O))) == {}, "coincident monomials cancel")
    check(evaluate(pmul(x, y), (z, const(U), y)) == scale(z, U), "evaluation")
    check(ppow(y, 3) == {(0, 3, 0): O}, "integer power")
    for d in (1, 2, 3, 8):
        carrier = (0, O, ppow(y, 2))
        block = (1, O, x)
        bridge = (2, O, padd(y, scale(x, neg(O))))
        unwind = (1, O, padd(scale(x, neg(O)), z))
        exit_x = (0, (2, 3), y)
        word = [block]+[bridge]*d+[unwind, exit_x]
        short = scan(carrier, word)
        check(fuse(carrier, word) is None, "blocked boundary")
        check((scan(carrier, word, 1) is None) == (d > 1), "bounded scanner")
        check(short is not None and len(short) == len(word), "strict fusion")
        for frame in ((x, y, z), (padd(x, z), scale(y, U), padd(z, const((1, 1))))):
            check(execute([carrier]+word, frame) == execute(short, frame), "all-row deep action")
    for cells in (2,3,6,9):
        passive = [block,bridge,unwind]
        spacer = (2,O,y)
        word = passive + ([spacer] + passive)*(cells-1) + [exit_x]
        check(fuse(carrier,word) is None and scan(carrier,word,1) is None, "all old scans stuck")
        check(scan(carrier,word) is None, "one passive refactor is insufficient")
        expanded = layered(word,block[0])
        check(len(expanded) == len(word), "layer length preserved")
        short = fuse(carrier,expanded)
        check(short is not None and len(short) == len(word), "multicell shortening")
        frame = (padd(x, z),scale(y,U),padd(z,const((1,2))))
        check(execute([carrier]+word,frame) == execute(short,frame), "all alternating cells")
    a = (0, (2, 3), ppow(y, 2))
    b = (1, U, z)
    for left, right in ((a, b), (b, a)):
        u, v = one(left, right)
        check(execute([left, right], (x, y, z)) == execute([u, v], (x, y, z)), "transport scales")
    first = (1, U, x)
    last = (1, (2, 3), z)
    split = expose(first, [last])
    check(execute([first, last], (x,y,z)) == execute(split, (x,y,z)), "rescaled refactor")
    v = (padd(x, ppow(y, 2)), y, z)
    start = write((0, O, ppow(y, 2)), v)
    check(write((0, O, scale(ppow(y, 2), neg(O))), start) == v, "entered frame")
    w = write((1, O, ppow(z, 2)), v)
    end = write((1, O, scale(ppow(z, 2), neg(O))), w)
    check(end == v, "crossed and exited")
    cols = [(0,2,0), (0,0,2), (0,0,3)]
    left, right = ppow(y, 2), scale(ppow(z, 2), neg(O))
    # Remaining high indices are all zero, so this finite quotient is exact.
    for i in cols:
        for k in cols:
            for j in cols:
                for m in cols:
                    u = mul(left.get(i,Z), right.get(m,Z)) == mul(left.get(k,Z), right.get(j,Z))
                    v0 = mul(v[0].get(i,Z), w[1].get(m,Z)) == mul(v[0].get(k,Z), w[1].get(j,Z))
                    check(u == v0, "all two-by-two equality patterns")
    anchor = coefficients(ppow(w[2], 3), cols)
    dl = determinant(coefficients(left, cols), anchor, coefficients(right, cols))
    dr = determinant(coefficients(v[0], cols), anchor, coefficients(w[1], cols))
    check((dl, dr) == (O, neg(O)), "anchored oriented determinant")
    check(determinant((O,U,Z), (U,O,O), (Z,O,U)) == (4,4), "full determinant")
    for e in (1, 2, 3):
        h = 5**e
        j = (2, 1, 3)
        k = tuple(h*n for n in j)
        p = {k: U, (h*5,0,0): (2,2), (1,3,0): O}
        q = {(1,0,0): U, (0,1,0): (2,3)}
        check(digit(k,e) == j and digit(k,e-1) == (0,0,0), "exact digit depth")
        check(tower(p, e) == {j:U, (5,0,0):(2,2)}, "zero bucket quotient")
        check(tower(frob(q,e),e) == {a:power(c,h) for a,c in q.items()}, "tower retains coefficient Frobenius")
        check(frob(q,e) == ppow(q,h), "freshman dream independent power")
        check(tower(padd(p,frob(q,e+1)),e).get(j,Z) == U, "higher-power obstruction")
        root = {tuple(a//5 for a in k): neg(power(U,5))}
        check(k not in padd(p, frob(root,1)), "unrestricted lower power can cancel")

# Each entry is a production-expression source replacement, never a test or message.
MUTATIONS = [
    ("(a[1] + b[1]) % 5", "(a[1] - b[1]) % 5"),
    ("(-a[1]) % 5", "a[1] % 5"),
    ("2*a[1]*b[1]", "a[1]*b[1]"),
    ("a[1]*b[0]) % 5", "a[1]*b[1]) % 5"),
    ("r = mul(r, a)", "r = add(r, a)"),
    ("p.pop(k, None)", "p[k] = Z"),
    ("a+b for a, b in zip(k, j)", "a*b for a, b in zip(k, j)"),
    ("r = pmul(r, p)", "r = padd(r, p)"),
    ("a//5 for a in k", "a%5 for a in k"),
    ("all(a % 5 == 0 for a in k)", "any(a % 5 == 0 for a in k)"),
    ("r = quotient(r)", "r = quotient(p)"),
    ("power(v, h) for k, v", "v for k, v"),
    ("h*a for a in k", "h+a for a in k"),
    ("(a//(5**e)) % 5", "(a//(5**e)) % 3"),
    ("return add(pos, neg(negs))", "return add(pos, negs)"),
    ("mul(b[1], c[2])", "mul(b[2], c[1])"),
    ("row = pmul(row, ppow(x, n))", "row = pmul(row, ppow(x, 1))"),
    ("r[i] = padd(scale(r[i], c)", "r[i] = padd(scale(r[i], O)"),
    ("inv = power(d, 23)", "inv = O"),
    ("padd(var(j), scale(q, neg(O)))", "padd(var(j), q)"),
    ("vec[i] = padd(scale(var(i), c), p)", "vec[i] = var(i)"),
    ("mul(d, c), padd(scale(p, d), q)", "c, padd(scale(p, d), q)"),
    ("(i, c, padd(p, const(neg(c))))", "(i, c, padd(p, const(c)))"),
    ("k > limit", "k >= limit"),
    ("prefix + [merge(a, b)] + word[k+1:]", "[merge(a, b)] + word[k+1:]"),
    ("prefix.append(u)", "prefix.append(b)"),
    ("word[j][0] == key", "word[j][0] != key"),
    ("keep.extend([u]+expose(v,[c]))", "keep.extend(expose(v,[c])+[u])"),

]

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    check(sys.version_info[:2] >= (3, 9), "Python 3.9+ required")
    tests()
    source = pathlib.Path(__file__).read_text(encoding="utf-8")
    production = source[:source.index("def tests():")]
    suite = source[source.index("def tests():"):source.index("# Each entry")]
    for old, new in MUTATIONS:
        check(old in production and old != new, "missing source mutation: "+old)
        env = {}
        exec(compile(production.replace(old, new, 1)+suite, "<symbolic-control>", "exec"), env)
        try:
            env["tests"]()
        except env["CheckError"]:
            continue
        raise CheckError("surviving mutation: "+old)
    print("Deep passive rewrites: up to 9 alternating cells; full frames and nonunit scales.")
    print("Cross roof: all old products agree; actual oriented minors 1 and -1.")
    print("F25: zero buckets at depths 1, 2, 3; Frobenius verified by direct multiplication.")
    print("Symbolic production mutations rejected by CheckError: {0}/{0}.".format(len(MUTATIONS)))

if __name__ == "__main__":
    main()
