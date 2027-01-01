"""Exact, dependency-free verification. Run without options, with or without -O."""
import ast
import hashlib
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path
from collections import Counter
from fractions import Fraction


class Failure(Exception):
    pass


def need(ok, tag):
    if not ok:
        raise Failure(tag)


class Ring:
    def __init__(self, dim, ch=0, cap=0):
        self.dim, self.ch, self.cap = dim, ch, cap
        self.unit = (0,) * dim

    def poly(self, terms):
        data = Counter()
        for m, c in terms:
            if self.cap and m[2] >= self.cap:
                continue
            data[m] += c
        if self.ch:
            data = {m: c % self.ch for m, c in data.items()}
        return P(self, {m: c for m, c in data.items() if c})

    def c(self, v):
        return self.poly([(self.unit, v)])

    def var(self, k):
        exps = list(self.unit)
        exps[k] = 1
        return self.poly([(tuple(exps), 1)])


class P:
    def __init__(self, ring, data):
        self.r, self.d = ring, data

    def lift(self, v):
        return self.r.c(v) if isinstance(v, int) else v

    def __eq__(self, v):
        v = self.lift(v)
        return self.r is v.r and self.d == v.d

    def __add__(self, v):
        v = self.lift(v)
        return self.r.poly(itertools.chain(self.d.items(), v.d.items()))

    __radd__ = __add__

    def __neg__(self):
        return self.r.poly((m, -c) for m, c in self.d.items())

    def __sub__(self, v):
        return self + -self.lift(v)

    def __rsub__(self, v):
        return self.lift(v) + -self

    def __mul__(self, v):
        v = self.lift(v)
        terms = ((tuple(a + b for a, b in zip(i, j)), c * e)
                 for i, c in self.d.items() for j, e in v.d.items())
        return self.r.poly(terms)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = self.r.c(1)
        for _ in range(n):
            out = out * self
        return out

    def diff(self, k):
        ts = []
        for m, c in self.d.items():
            if m[k]:
                q = list(m)
                q[k] -= 1
                ts.append((tuple(q), c * m[k]))
        return self.r.poly(ts)


def det(a, b, c):
    return (a[0] * (b[1]*c[2] - b[2]*c[1]) - a[1] * (b[0]*c[2] - b[2]*c[0])
            + a[2] * (b[0]*c[1] - b[1]*c[0]))


class J:
    def __init__(self, v, x=0, y=0):
        self.v, self.x, self.y = v, x, y

    def __add__(self, b):
        return J(self.v+b.v, self.x+b.x, self.y+b.y)

    def __sub__(self, b):
        return J(self.v-b.v, self.x-b.x, self.y-b.y)

    def __mul__(self, b):
        return J(self.v*b.v, self.x*b.v+self.v*b.x, self.y*b.v+self.v*b.y)


def jac(a, b):
    return a.x*b.y-a.y*b.x


def column(a, k):
    return tuple(getattr(v, k) for v in a)


def d0(a, b):
    return det(column(a, 'x'), column(a, 'y'), column(b, 'v'))


def d1(a, b):
    return (det(column(a, 'x'), column(b, 'y'), column(b, 'v'))
            + det(column(b, 'x'), column(a, 'y'), column(b, 'v')))


def jets():
    r = Ring(17)
    v = [r.var(i) for i in range(17)]
    s, u, a, b, c = [J(*v[i:i+3]) for i in range(0, 15, 3)]
    one, two = J(r.c(1)), J(r.c(2))
    fp, fv = v[15:]
    col = (one, s, s*s)
    h = s*s*a-two*s*b+c
    need(d1((a,b,c),col) == jac(s,h), 'jet iia1')
    cp = J(fv, fp*s.x, fp*s.y)+two*s*b-s*s*a
    w = b-s*a
    need(d0((a,b,cp),col) == (2*w.v+fp)*jac(w,s), 'jet iia0')
    col = (u*u, u*s, s*s)
    h = s*s*a-two*u*s*b+u*u*c
    dx, dy = u.x*s.v-u.v*s.x, u.y*s.v-u.v*s.y
    ex, ey = h.x*s.v*s.v-2*s.v*s.x*h.v, h.y*s.v*s.v-2*s.v*s.y*h.v
    need(s.v*s.v*d1((a,b,c),col) == dy*ex-dx*ey, 'jet iib1')
    q = s*a-u*b
    need(d0((two*u*a,s*a+u*b,two*s*b),col) == 2*q.v*(u.v*jac(q,s)-s.v*jac(q,u)), 'jet iib0')
    return 4


def collapse():
    r = Ring(17)
    vs = [r.var(i) for i in range(17)]
    s, u = J(*vs[:3]), J(*vs[3:6])
    p, q, p1, p2, q1, q2, kp, beta, b1, b2, h1 = vs[6:]
    w, wp, k = p*q1-q*p1, p*q2-q*p2, p2*q1-p1*q2
    a = J(p1,p2*s.x,p2*s.y)*u
    b = J(q1,q2*s.x,q2*s.y)*u+J(beta,b1*s.x,b1*s.y)
    cs = (k*wp-kp*w)*u.v**2+2*((p2*b1+p1*b2)*w-p1*b1*wp)*u.v+h1*w*w
    cu = 2*(p1*b1-k*u.v)*w
    dc = J(0,cs*s.x+cu*u.x,cs*s.y+cu*u.y)
    h = ((w*kp-3*k*wp)*u.v**2+(4*wp*p1*b1-2*p*b1*k-2*(p2*b1+p1*b2)*w)*u.v
         + 2*p*p1*b1*b1-w*w*h1)
    need(p*jac(b,dc)-q*jac(a,dc) == jac(s,u)*w*h, 'cleared collapse')


def beta():
    r = Ring(4)
    x, y, c, lam = [r.var(i) for i in range(4)]
    fake = x+x*x*y
    def deriv(p):
        return -x*x*p.diff(0)+(1+2*x*y)*p.diff(1)
    checked = 0
    for d, s, weights, residual in ((5,1,[12,-6,4,-3],-12), (6,1,[60,-30,20,-15,12],-60),
                                    (6,2,[30,-10,5,-3,2],-60)):
        q = (fake-c)*x**s
        top = lam*x**(2*s)
        def read(poly):
            return r.poly(((0,0,ic,il), z*weights[j])
                          for (i,j,ic,il),z in poly.d.items() if i==j+s+1 and j<len(weights))
        for i in range(d+1):
            for j in range(d-i+1):
                m = x**i*y**j
                need(read(-2*top*deriv(m)) == 0, 'beta q')
                if i+j < d:
                    want = residual*c if (i,j)==(0,0) else 0
                    need(read(deriv(m)*q-m*deriv(q)) == want, 'beta p')
                checked += 1
    return checked


def recurrence():
    ck = Fraction(-1)
    seen_k = set()
    for k in range(24):
        seen_k.add(k)
        cn = -ck*Fraction(2*k+2,2*k+3)
        need(cn and (2*k+3)*cn+(2*k+2)*ck == 0, 'recurrence')
        ck = cn
    need(seen_k == set(range(24)), 'recurrence.count')


def anick(p):
    x,y,z,t = p
    d = x*z+y*t
    return (x+d*t,y+d*z,z,t)


def split1(p):
    x,y,z,t = p
    d = x*z+y*t
    return x+d*y,y,z,t+d*z


def split2(p):
    x,y,z,t = p
    d = x*z+y*t
    return x+d*(y+t)+d*d*z,y+d*z,z,t+d*z


def stable(p):
    x,y,z,t,w = p
    w = w+x*z+y*t
    y = y+w*z
    x = x+w*t
    w = w+x*z+y*t
    x = x+w*t
    y = y+w*z
    return x,y,z,t,w


def splits():
    r = Ring(5,2)
    x,y,z,t,w = vs = tuple(r.var(i) for i in range(5))
    p = vs[:4]
    a,b,_,_ = ap = anick(p)
    need(a*z+b*t == x*z+y*t and anick(ap) == p, 'involution')
    need(split1(split2(p)) == ap and split2(split1(p)) == ap, 'commutation')
    need(split1(split1(p)) == p and split2(split2(p)) == p, 'two involutions')
    need(stable(vs) == ap+(w,), 'stable six')


def jets8():
    seen_k = []
    for k in range(1,14):
        seen_k.append(k)
        r = Ring(4,2,k)
        x,y,z,t = (r.var(i) for i in range(4))
        u, a = r.c(0), 1+z*t
        for j in range(k):
            u = u+(z*t)**j
        need(a*u == 1, 'geometric inverse')
        def up(b, p):
            return p[0]+b*p[1],p[1]
        def lo(b, p):
            return p[0],p[1]+b*p[0]
        word = ((lo,z*z*u),(up,a),(lo,u),(up,a),(up,1),(lo,1),(up,1),(up,u*t*t))
        pair = (x,y)
        for op, v in reversed(word):
            pair = op(v,pair)
        need(pair == anick((x,y,z,t))[:2], 'eight factors')
    need(seen_k == list(range(1, 14)), 'jets8.orders')


def point(i):
    bits = [(i >> j) & 1 for j in range(4)]
    x,y,z,t = bits
    d = (x & z) ^ (y & t)
    return (x ^ (d & t)) + 2*(y ^ (d & z)) + 4*z + 8*t


def shear(i, target, mask):
    a,b,c = [(i >> j) & 1 for j in range(4) if j != target]
    terms = (1,a,b,c,a*b,a*c,b*c)
    toggle = sum(v*((mask >> j) & 1) for j,v in enumerate(terms)) % 2
    return i ^ (toggle << target)


def parity(v):
    return sum(1 for i in range(len(v)) for j in range(i+1,len(v)) if v[i]>v[j]) % 2


def points():
    ids = tuple(range(16))
    a = tuple(map(point,ids))
    need(sorted(a)==list(ids) and parity(a)==1, 'odd permutation')
    swaps = {(i,j) for i,j in enumerate(a) if i<j}
    need(swaps=={(5,7),(10,11),(13,14)}, 'named pairs')
    seen = set()
    for target,mask in itertools.product(range(4),range(128)):
        s = tuple(shear(i,target,mask) for i in ids)
        need(tuple(s[i] for i in s)==ids and parity(s)==0, 'even shear')
        seen.add((target,s))
        need(parity(tuple(a[i] for i in s))==1, 'composition')
    need(len(seen)==512, 'enumeration')


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            p = v.bit_length()-1
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    return len(pivots)


def polars():
    need(rank([12,10,9,8])==4, "non-coordinate basis elimination")
    def bits(v):
        return [(v >> j) & 1 for j in range(4)]
    def delta(v):
        a,b,c,d = bits(v)
        return a*c ^ b*d
    def matrix(q):
        return [sum((q((1<<i) ^ (1<<j)) ^ q(1<<i) ^ q(1<<j) ^ q(0)) << j
                    for j in range(4)) for i in range(4)]
    need(matrix(delta)==[4,8,1,2] and rank(matrix(delta))==4, 'nondegenerate')
    seen_m = set()
    for m in range(8):
        seen_m.add(m)
        def sep(v):
            a,b,c,_ = bits(v)
            return ((m&1)*a*b) ^ (((m>>1)&1)*a*c) ^ (((m>>2)&1)*b*c)
        need(rank(matrix(sep))==(2 if m else 0), 'alternating three')
    need(seen_m == set(range(8)), 'polars.sep.count')

def verify():
    n = jets()
    collapse()
    b = beta()
    recurrence()
    splits()
    jets8()
    points()
    polars()
    print("PASS jets=%d collapse=1 beta_monomials=%d recurrence=24" % (n, b))
    print("PASS symbolic_char2=split/involution/stable6 nilpotent_orders=1..13")
    print("PASS shears=512 points=16 anick_pairs=3 polar_rank=4 separated_forms=8")


# Physical implementation mutations: no expected-value or failure-gate replacements.
EXPECTED_MUTANT_COUNT = 25


def controls():
    return [
        (
            'M01',
            'Ring',
            'if self.cap and m[2] >= self.cap:',
            'if self.cap and m[2] > self.cap:',
            'geometric inverse',
        ),
        ('M02', 'Ring', 'data[m] += c', 'data[m] -= c', 'jet iia1'),
        (
            'M03',
            'P',
            'return self.r.poly((m, -c) for m, c in self.d.items())',
            'return self.r.poly((m, c) for m, c in self.d.items())',
            'jet iia1',
        ),
        ('M04', 'P', 'q[k] -= 1', 'q[k] += 1', 'beta p'),
        ('M05', 'jac', 'return a.x*b.y-a.y*b.x', 'return a.x*b.y+a.y*b.x', 'jet iia1'),
        (
            'M06',
            'J',
            'return J(self.v*b.v, self.x*b.v+self.v*b.x, self.y*b.v+self.v*b.y)',
            'return J(self.v*b.v, self.x*b.v-self.v*b.x, self.y*b.v+self.v*b.y)',
            'jet iia1',
        ),
        ('M07', 'jets', 'h = s*s*a-two*s*b+c', 'h = s*s*a+two*s*b+c', 'jet iia1'),
        ('M08', 'jets', 'w = b-s*a', 'w = b+s*a', 'jet iia0'),
        (
            'M09',
            'jets',
            'dx, dy = u.x*s.v-u.v*s.x, u.y*s.v-u.v*s.y',
            'dx, dy = u.x*s.v+u.v*s.x, u.y*s.v-u.v*s.y',
            'jet iib1',
        ),
        ('M10', 'jets', 'q = s*a-u*b', 'q = s*a+u*b', 'jet iib0'),
        (
            'M11',
            'collapse',
            'w, wp, k = p*q1-q*p1, p*q2-q*p2, p2*q1-p1*q2',
            'w, wp, k = p*q1+q*p1, p*q2-q*p2, p2*q1-p1*q2',
            'cleared collapse',
        ),
        ('M12', 'collapse', 'cu = 2*(p1*b1-k*u.v)*w', 'cu = 2*(p1*b1+k*u.v)*w', 'cleared collapse'),
        (
            'M13',
            'beta',
            'return -x*x*p.diff(0)+(1+2*x*y)*p.diff(1)',
            'return x*x*p.diff(0)+(1+2*x*y)*p.diff(1)',
            'beta p',
        ),
        ('M14', 'beta', 'q = (fake-c)*x**s', 'q = (fake+c)*x**s', 'beta p'),
        (
            'M15',
            'recurrence',
            'cn = -ck*Fraction(2*k+2,2*k+3)',
            'cn = ck*Fraction(2*k+2,2*k+3)',
            'recurrence',
        ),
        ('M16', 'anick', 'return (x+d*t,y+d*z,z,t)', 'return (x+d*z,y+d*t,z,t)', 'involution'),
        ('M17', 'split1', 'return x+d*y,y,z,t+d*z', 'return x+d*t,y,z,t+d*z', 'commutation'),
        (
            'M18',
            'split2',
            'return x+d*(y+t)+d*d*z,y+d*z,z,t+d*z',
            'return x+d*(y+t),y+d*z,z,t+d*z',
            'commutation',
        ),
        (
            'M19',
            'stable',
            'w = w+x*z+y*t\n    x = x+w*t\n    y = y+w*z',
            'w = w+x*z+y*t\n    x = x+w*z\n    y = y+w*z',
            'stable six',
        ),
        ('M20', 'jets8', 'u = u+(z*t)**j', 'u = u+(z*t)**(j+1)', 'geometric inverse'),
        (
            'M21',
            'jets8',
            'word = ((lo,z*z*u),(up,a),(lo,u),(up,a),(up,1),(lo,1),(up,1),(up,u*t*t))',
            'word = ((lo,z*z*u),(up,a),(lo,u),(up,a),(up,1),(lo,1),(up,1),(up,u*z*z))',
            'eight factors',
        ),
        ('M22', 'point', 'd = (x & z) ^ (y & t)', 'd = (x & y) ^ (z & t)', 'odd permutation'),
        (
            'M23',
            'shear',
            'return i ^ (toggle << target)',
            'return i ^ (toggle << ((target + 1) % 4))',
            'even shear',
        ),
        ('M24', 'polars', 'return a*c ^ b*d', 'return a*b ^ c*d', 'nondegenerate'),
        (
            'M25',
            'polars',
            '(((m>>2)&1)*b*c)',
            '(((m>>2)&1)*b*c ^ (a*b ^ c*bits(v)[3]))',
            'alternating three',
        ),
    ]


def ast_fingerprint(src_text):
    tree = ast.parse(src_text)
    dumped = ast.dump(tree, include_attributes=False).encode("utf-8")
    return hashlib.sha256(dumped).hexdigest()


def top_def_map(src_text):
    tree = ast.parse(src_text)
    out = {}
    for i, node in enumerate(tree.body):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            key = node.name
        else:
            key = "__stmt_%d__" % i
        out[key] = ast.dump(node, include_attributes=False)
    return out


def mutants():
    source = Path(__file__).read_text(encoding="ascii")
    payload, tail_part = source.split("# Physical implementation mutations:", 1)
    base_ast = ast_fingerprint(source)
    base_defs = top_def_map(payload)
    items = controls()
    need(len(items) == EXPECTED_MUTANT_COUNT, "mutation.count")
    seen_ids = set()
    seen_old = set()
    seen_sha = set()
    seen_ast = {base_ast}
    opt = ["-O"] if sys.flags.optimize else []
    with tempfile.TemporaryDirectory() as fresh:
        for n, (cid, target_fn, old, new, expected_label) in enumerate(items, 1):
            need(cid == ("M%02d" % n) and cid not in seen_ids, "mutation.id.%d" % n)
            seen_ids.add(cid)
            need(old != new and old not in seen_old and payload.count(old) == 1,
                 "mutation.anchor.%d" % n)
            seen_old.add(old)
            mut_payload = payload.replace(old, new)
            mut_defs = top_def_map(mut_payload)
            changed = [k for k in base_defs if base_defs[k] != mut_defs.get(k)]
            need(changed == [target_fn], "mutation.target.%d" % n)
            mutant = mut_payload + "# Physical implementation mutations:" + tail_part
            f = Path(fresh).joinpath("mutant_%02d.py" % n)
            f.write_bytes(mutant.encode("ascii"))
            raw = f.read_bytes()
            digest = hashlib.sha256(raw).hexdigest()
            need(digest == hashlib.sha256(mutant.encode("ascii")).hexdigest(), "mutation.write")
            need(digest not in seen_sha, "mutation.unique.sha.%d" % n)
            seen_sha.add(digest)
            mast = ast_fingerprint(mutant)
            need(mast not in seen_ast, "mutation.unique.ast.%d" % n)
            seen_ast.add(mast)
            launch = (
                "import runpy,sys;v=sys.argv[1:];"
                "sys.stdout.reconfigure(encoding='utf-8',newline='\\n');"
                "sys.stderr.reconfigure(encoding='utf-8',newline='\\n');"
                "mode=(sys.flags.optimize,sys.flags.no_site,sys.flags.dont_write_bytecode);"
                "sys.exit(97) if mode!=(%d,1,1) else None;"
                "ns=runpy.run_path(v[0],run_name='__mutant__')\n"
                "try:\n ns['verify']()\n"
                "except ns['Failure'] as exc:\n print('REJECT:'+str(exc));sys.exit(1)"
            ) % sys.flags.optimize
            cmd = [sys.executable, "-B", "-S"] + opt + ["-c", launch, str(f)]
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            want = ("REJECT:" + expected_label + "\n").encode("ascii")
            need(proc.returncode == 1 and proc.stdout == want and not proc.stderr,
                 "mutation.label-or-crash.%d" % n)
            print("KILL", cid, digest, proc.stdout.decode("ascii").strip())
    need(len(seen_sha) == EXPECTED_MUTANT_COUNT, "mutation.final.sha")
    need(len(seen_ast) == EXPECTED_MUTANT_COUNT + 1, "mutation.final.ast")
    print("PHYSICAL", len(seen_sha))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:]:
        print("CLI_USAGE")
        sys.exit(2)
    try:
        verify()
        mutants()
    except Failure as exc:
        print("REJECT:" + str(exc))
        sys.exit(1)
