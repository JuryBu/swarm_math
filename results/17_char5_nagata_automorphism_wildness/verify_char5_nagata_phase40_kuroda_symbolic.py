"""Independent sparse symbolic checks for Phase 40. Python 3.9+, standard library."""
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

def invert(a):
    i, c, p = a
    v = power(c, 23)
    return i, v, scale(p, neg(v))

def inverse_word(s):
    return [invert(a) for a in reversed(s)]

def sweep(s, right, key):
    if right:
        return inverse_word(layered(inverse_word(s), key))
    return layered(s, key)

def peel(s, plan):
    for right, key in plan:
        s = sweep(s, right, key)
    return s

def hunt(a, s, plan):
    v = fuse(a, s)
    if v is not None:
        return v, 0
    for n, (right, key) in enumerate(plan, 1):
        s = sweep(s, right, key)
        v = fuse(a, s)
        if v is not None:
            return v, n
    return None, None

def exact_layer(k,e,d):
    h = 5**e
    return d != (0,0,0) and all(a % h == 0 for a in k) and digit(k,e) == d

def select_layer(p,e,d):
    return {k:v for k,v in p.items() if exact_layer(k,e,d)}

def grid_gap(p,e):
    h = 5**e
    return all(any(a % h != 0 for a in k) for k in p)

def deep_enough(s,e):
    return all(h >= e+1 for h,q in s)

def stream(s):
    out = {}
    for h,q in s:
        out = padd(out, frob(q,h))
    return out

def perturb(p,r,s):
    return padd(padd(p,r), stream(s))

def minor3(p,b,q,cols):
    return determinant(coefficients(p, cols), coefficients(b, cols), coefficients(q, cols))

def minor4(c,p,b,q,cols):
    v = Z
    for n,k in enumerate(cols):
        t = mul(c.get(k,Z), minor3(p,b,q,cols[:n]+cols[n+1:]))
        v = add(v, t if n%2 == 0 else neg(t))
    return v


def tests():
    x,y,z = (var(i) for i in range(3))
    f = (x,y,z)
    a = (0,O,ppow(y,2))
    block = (1,O,x)
    bridge = (2,O,padd(y,scale(x,neg(O))))
    relay = (2,O,padd(y,scale(x,(3,0))))
    end = (0,O,y)
    s = [block,bridge,block,relay,(1,O,scale(x,(3,0))),end]
    plan = [(False,1),(False,1)]
    p1 = peel(s,plan[:1])
    p2 = peel(s,plan)
    check(p1==layered(s,1) and p1[0][0]==2,"first sweep emits the z bridge")
    check(fuse(a,s) is None and scan(a,s,1) is None and scan(a,s) is None,"older direct/short/deep-single guards")
    check(fuse(a,p1) is None and fuse(a,p2) is not None,"shared-tip cascade; not one pass")
    check(hunt(a,s,[]) == (None,None) and hunt(a,s,plan)[1] == 2,"round counter")
    check(hunt(a,s,plan)[0] == fuse(a,p2),"first coincident boundary")
    check(hunt(a,[end],plan) == (fuse(a,[end]),0),"initial fusion")
    check(len(p2)==len(s) and len(fuse(a,p2))==len(s),"strict shortening")
    check(p1 != p2 and sweep(s,False,0) == s,"axis selection")
    for frame in [f,(padd(x,y),scale(y,U),padd(z,x))]:
        check(execute([a]+s,frame)==execute(fuse(a,p2),frame),"all row substitutions")
    check(sweep(inverse_word(s),True,1) == inverse_word(p1),"right conjugate")
    check(peel(inverse_word(s),[(True,1),(True,1)]) == inverse_word(p2),"successive right peels")
    l = (1,(2,3),padd(x,z))
    w = [l,(2,U,x),end]
    check(inverse_word(inverse_word(w))==w and execute(inverse_word(w),execute(w,f))==f,"inverse with nonunit scales")
    check(peel(w,[])==w and hunt(a,s,[(False,0)])==(None,None),"budget and wrong axis")
    v = (padd(x,ppow(y,2)),y,z)
    mid = [(1,O,ppow(z,2)),(2,neg(O),{}),(0,O,const(O))]
    w = execute(mid,v)
    check(all(v[j]!=w[j] for j in range(3)),"all coordinates changed")
    check(execute(inverse_word(mid),w)==v,"invertible relay")
    b = ppow(z,2)
    check(evaluate(b,v)==evaluate(b,w) and w[2]!=v[2],"noncoordinate anchor")
    anchor = ppow(evaluate(b,w),2)
    cols=[(0,2,0),(0,0,4),(0,0,2)]
    c1,c2=ppow(y,2),scale(ppow(z,2),neg(O))
    check(minor3(c1,anchor,c2,cols)==neg(O) and minor3(v[0],anchor,w[1],cols)==O,"opposite actual 3-minors")
    import itertools
    eye=[(9,0,0),(0,9,0),(0,0,9),(3,3,3)]
    rows=[{k:O} for k in eye]
    check(minor4({},*rows[1:],eye)==Z and minor4({eye[0]:U},*rows[1:],eye)==U,"fourth row amplitude")
    for perm in itertools.permutations(range(4)):
        inv=sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
        check(minor4(*rows,[eye[j] for j in perm]) == (O if inv%2==0 else neg(O)),"all oriented four-column switches")
    for e in (0,1,2):
        h=5**e
        q={(1,0,0):U,(0,1,0):(2,1)}
        ts=[(e+1,q),(e+2,{(0,1,1):U})]
        k=(h*2,h,0)
        d=(2,1,0)
        r={} if e==0 else {(0,1,0):U}
        p={k:U,(5*h,0,0):O}
        check(exact_layer(k,e,d) and not exact_layer(k,e,(1,2,0)) and not exact_layer((0,0,0),e,(0,0,0)), "exact nonzero bucket")
        if e:
            check(not exact_layer((k[0]+1,k[1],0),e,d),"ungrounded fractional grid")
        check(grid_gap(r,e) and not grid_gap({(h,0,0):U},e),"support gap")
        check(deep_enough(ts,e) and not deep_enough([(e,q)],e),"mixed source depths")
        direct=padd(ppow(q,5**(e+1)),ppow(ts[1][1],5**(e+2)))
        check(stream(ts)==direct and stream([])=={},"multisource direct multiplication")
        mixed=perturb(p,r,ts)
        check(mixed==padd(p,padd(r,direct)),"actual mixed perturbation")
        check(select_layer(mixed,e,d)=={k:U} and select_layer(mixed,e,(1,0,2))=={},"specified-layer stability")
        cancel={tuple(a//h for a in k):neg(power(U,5 if e%2 else 1))}
        check(k not in perturb(p,{},[(e,cancel)]),"unrestricted matching depth cancels")
    check(power(U,5)==neg(U) and power(U,5)!=U,"F25 Frobenius is nontrivial")


# Each entry is a production replacement.
MUTATIONS = [
    ('v = power(c, 23)', 'v = c'),
    ('scale(p, neg(v))', 'scale(p, v)'),
    ('for a in reversed(s)', 'for a in s'),
    ('if right:', 'if not right:'),
    ('inverse_word(layered(inverse_word(s), key))', 'layered(inverse_word(s), key)'),
    ('return layered(s, key)', 'return s'),
    ('s = sweep(s, right, key)', 's = sweep(s, right, (key+1)%3)'),
    ('return v, 0', 'return v, 1'),
    ('enumerate(plan, 1)', 'enumerate(plan, 0)'),
    ('return v, n', 'return v, n+1'),
    ('return None, None', 'return None, 0'),
    ('return d != (0,0,0)', 'return d == (0,0,0)'),
    ('all(a % h == 0 for a in k)', 'any(a % h == 0 for a in k)'),
    ('digit(k,e) == d', 'digit(k,e) != d'),
    ('if exact_layer(k,e,d)', 'if not exact_layer(k,e,d)'),
    ('any(a % h != 0 for a in k)', 'all(a % h != 0 for a in k)'),
    ('h >= e+1', 'h >= e'),
    ('frob(q,h))', 'frob(q,h+1))'),
    ('out = padd(out, frob(q,h))', 'out = frob(q,h)'),
    ('padd(padd(p,r), stream(s))', 'padd(p, stream(s))'),
    ('padd(padd(p,r), stream(s))', 'padd(r, stream(s))'),
    ('coefficients(p, cols), coefficients(b, cols)', 'coefficients(b, cols), coefficients(p, cols)'),
    ('c.get(k,Z), minor3', 'O, minor3'),
    ('cols[:n]+cols[n+1:]', 'cols[:3]'),
    ('t if n%2 == 0 else neg(t)', 't if n%2 else neg(t)'),
    ('v = add(v, t if', 'v = add(Z, t if'),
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
    print("Phase 40 coupled relay: old gates fail, two overlapping rounds shorten seven to six.")
    print("Nonlinear invariant z*z on an all-coordinate relay: opposite directed minors; 24 four-column switches.")
    print("F25: stratified multisource stability, direct products, low-support gap and matching-depth counterexamples.")
    print("Rejected production expression mutations: {0}/{0}.".format(len(MUTATIONS)))

if __name__ == "__main__":
    main()
