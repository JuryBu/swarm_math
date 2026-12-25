"""Exact finite algebra for the tetrahedral five-partition. Run with Python 3.9 or later."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from pathlib import Path
import subprocess
import sys
import tempfile


class Gate(Exception):
    pass


def need(condition, label):
    if not condition:
        raise Gate(label)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y))


def minus(x, y):
    return tuple(a - b for a, b in zip(x, y))


def times(c, x):
    return tuple(c * a for a in x)


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return (b * f - c * e, c * d - a * f, a * e - b * d)


def tetra():
    return ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def pole(a, b, n):
    return minus(times(Q(2, 3), plus(a, b)), n)


def gap_certificate():
    return Q(9, 64) - Q(1, 9)


def support_lower():
    return Q(3, 8)


def turn_poly(x):
    return 4 * x * x + 2 * x - 1


def edge_remainder(gi, gj, ui, uj, c, b):
    return (gi - 2*c)*ui + (gj + 2*c)*uj + 2*c*b - gi*ui - gj*uj


def parity(x):
    return sum(a > b for a, b in combinations(x, 2)) % 2


def oriented(i, j):
    k, l = (p for p in range(4) if p not in (i, j))
    return (l, k) if parity((i, j, k, l)) else (k, l)


def incidence(v, edge):
    return int(edge[1] == v) - int(edge[0] == v)


def rank(rows):
    a = [list(map(Q, row)) for row in rows]
    s = 0
    for j in range(len(a[0])):
        p = next((i for i in range(s, len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[s], a[p] = a[p], a[s]
        inv = Q(1, a[s][j])
        a[s] = [v * inv for v in a[s]]
        for i in range(len(a)):
            if i != s:
                c = a[i][j]
                a[i] = [v - c*w for v, w in zip(a[i], a[s])]
        s += 1
    return s


def laguerre(k, j):
    return k + 2*j, -2*j*(k+j)


def tetra_characters():
    return ((1, 1, 1, 1, 1), (1, -1, 1, 1, -1), (2, 0, 2, -1, 0),
            (3, 1, -1, 0, -1), (3, -1, -1, 0, 1))


def radial(a, q):
    return 1+q, a*(1-q), a*(a-1)+a*(a+1)*q


def upper_loss(a, q):
    return Q(2*a*q, 1+q)


def base_ratio(t):
    return Q(1, (1+t)*(1+t))


def moment_loss(t):
    return Q(t, 1+t)


def series_constants(a3, b5):
    return 3*a3, Q(5, 2)*b5


def mass_fifth(cap_s_squared, moment):
    return -2*cap_s_squared - Q(moment, 2)


def certified(k, tau):
    return Q(k - tau, 1 + tau) - 1


def geometry_factor(d, err):
    low = Q(3,8)
    loss = Q(d*d, low*low)
    recover = Q(1,2) + Q(1,18*low)
    return Q(17,576)*Q(1-loss,recover) - Q(2*d*d,low) - err


def finite_bound(k, c, eta, penalty):
    return Q(k-(k+c)*eta, 1+penalty+(k+c)*eta)-1


def scalar_endpoint(edges):
    return [int((v,w) in ((0,1),(2,3))) - int((v,w) in ((1,2),(0,3))) for v,w in edges]


def geometric():
    p = tetra()
    need(all(dot(a,a) == 3 for a in p) and len(set(p)) == 4, "seed")
    need(all(dot(a,b) == -1 for a,b in combinations(p,2)), "seed")
    low = support_lower()
    need(low == Q(3,8) and (1-low)*(1-low) > Q(3,8), "support")
    need(gap_certificate() == Q(17,576) > 0, "robin")
    need(turn_poly(Q(1,3)) == Q(1,9) and Q(1,3) < Q(1,2), "turn")
    eye = [(int(i == 0),int(i == 1),int(i == 2)) for i in range(3)]
    for i,j,k,l in permutations(range(4)):
        a,b,n = [minus(p[i],p[v]) for v in (j,k,l)]
        need(dot(a,b) == dot(a,n) == dot(b,n) == 4 and dot(n,n) == 8, "gram")
        x = pole(a,b,n)
        need(dot(x,x) == 8 and dot(x,a) == dot(x,b) == 4 and dot(x,n) == Q(-8,3), "pole")
        grad = minus(times(2,a),n)
        other = minus(times(2,b),n)
        need(3*dot(grad,other) == dot(grad,grad) == 24, "angle")
        need(dot(p[i],a) == 4, "support_identity")
        exterior = minus(n,times(2,a))
        need(-dot(p[i],exterior) == 8-dot(p[i],n), "support_identity")
        for z in eye:
            gi,gj,c = dot(z,n),dot(z,minus(n,a)),dot(z,a)
            for ui,uj in product(range(-1,2),repeat=2):
                need(edge_remainder(gi,gj,ui,uj,c,ui-uj) == 0, "polarize")


def spectral():
    p = tetra()
    edges = list(combinations(range(4),2))
    dirs = [oriented(i,j) for i,j in edges]
    mat = [[incidence(v,d) for d in dirs] for v in range(4)]
    need(rank(mat) == 3, "incidence")
    for i in range(4):
        cuts = [int(i == u)-int(i == v) for u,v in edges]
        need(all(dot(row,cuts) == 0 for row in mat), "cut_orientation")
    rot_rows = []
    deriv = [[] for v in range(4)]
    for (i,j),(k,l) in zip(edges,dirs):
        m = minus(p[i],p[j])
        u,v = times(-1,p[k]),times(-1,p[l])
        at_start,at_end = plus(times(3,v),u),minus(times(-1,v),times(3,u))
        for t in (u,v):
            rot_rows.append(cross(t,m))
        deriv[k].append(cross(at_start,m))
        deriv[l].append(cross(at_end,m))
    need(rank(rot_rows) == 3, "rot_rank")
    need(all(len(row) == 3 and len(set(row)) == 1 for row in deriv), "rot_trace")
    ones = (1,1,1,1)
    basis = [(1,-1,0,0),(0,1,-1,0),(0,0,1,-1)]
    for v in [ones]+basis:
        av = tuple(sum(v)-x for x in v)
        need(av == times(3 if v == ones else -1,v), "adjacency")
    amp = scalar_endpoint(edges)
    uns = [[int(i in e) for e in edges] for i in range(4)]
    need(rank(uns) == 4 and any(amp) and not any(dot(amp,row) for row in uns), "endpoint")
    chars = tetra_characters()
    size = (1,6,3,8,6)
    for i,j in product(range(5),repeat=2):
        need(sum(n*x*y for n,x,y in zip(size,chars[i],chars[j])) == 24*int(i == j), "character")
    for perm in permutations(range(4)):
        fixed = sum(i == perm[i] for i in range(4))
        inv = all(perm[perm[i]] == i for i in range(4))
        cls = {4:0,2:1,1:3}.get(fixed,2 if inv else 4)
        sign = 1-2*parity(perm)
        need(chars[3][cls] == fixed-1 and chars[4][cls] == sign*(fixed-1), "group_action")
    need(all(x*y == z for x,y,z in zip(chars[1],chars[3],chars[4])), "axial")
    for k,j in product([Q(0),Q(1),Q(5,3),Q(9,4)],range(8)):
        diag,down = laguerre(k,j)
        for t in (Q(1,2), Q(2), Q(5)):
            g = pow(t,j)
            gp = j*pow(t,j-1)
            gpp = j*(j-1)*pow(t,j-2)
            need(diag*g+down*pow(t,j-1) == k*g-2*(t*gpp+(1+k-t)*gp), "laguerre")
    need(Q(5,4)<Q(3,2) and Q(-1,2)<Q(-1,3)<0, "ordering")


def variational():
    for a in (Q(1),Q(3,2),Q(7,4),Q(2)):
        for q in (Q(1),Q(1,5),Q(1,31)):
            h,d,dd = radial(a,q)
            need(h == 1+q and dd+d == a*a*h, "euler")
            need(q != 1 or d == 0, "cut_neumann")
            need(Q(d,h) + upper_loss(a,q) == a, "supersolution")
            need(upper_loss(a,q) <= 2*a*q, "loss_bound")
    for t in (Q(1),Q(1,2),Q(1,7),Q(1,99)):
        h = 1+t
        need(base_ratio(t)*h*h == 1 and 1-base_ratio(t) <= 2*t, "variance")
        need((1-moment_loss(t))*h == 1 and 0 <= moment_loss(t) <= t, "moment")
    for a,b in product((1,Q(2,3)),(Q(-1,4),Q(-2,7))):
        p2,p4 = series_constants(a,b)
        need(2*p2 == 6*a and 4*p4 == 10*b, "pressure")
        need(2*mass_fifth(a,-b) == -4*a+b, "volume")
    for d in (Q(0),Q(1,100),Q(1,20)):
        low = Q(3,8)
        energy = Q(17,576)
        scale = Q(1,2) + Q(1,18) * Q(1,low)
        err = Q(1,200)
        c = geometry_factor(d,err)
        need((c+err+Q(2*d*d,low))*scale*low*low == energy*(low*low-d*d), "cap_bound")
    for k,e,n,t in product((Q(5,3),Q(9,5)),(Q(1,5),Q(1,4)),(Q(1,70),Q(1,40)),(Q(1,9),Q(0))):
        m = 1
        energy = finite_bound(k,e,n,t)+1
        mi = n*(m+energy)
        need((1+t)*energy == k*(m-mi)-e*mi, "finite_bound")
    for k in (Q(8,5),Q(5,3),Q(7,4)):
        t = Q(4,9)*(k-Q(5,4))
        need(certified(k,t) == Q(1,4) and certified(k,0) == k-1, "coercivity")


def checks():
    geometric()
    spectral()
    variational()


def run_child(path, opt):
    cmd = [sys.executable,"-B","-S"] + (["-O"] if opt else [])
    return subprocess.run(cmd+[str(path),"core"],capture_output=True,timeout=30)


MUTANTS = (
    ("(-1, -1, 1))", "(-1, 1, 1))", "seed"),
    ("Q(2, 3), plus(a, b)", "Q(1, 3), plus(a, b)", "pole"),
    ("Q(9, 64) - Q(1, 9)", "Q(9, 64) + Q(1, 9)", "robin"),
    ("return Q(3, 8)", "return Q(3, 7)", "support"),
    ("+ 2 * x - 1", "- 2 * x - 1", "turn"),
    ("(gi - 2*c)*ui", "(gi + 2*c)*ui", "polarize"),
    ("(gj + 2*c)*uj", "(gj - 2*c)*uj", "polarize"),
    ("+ 2*c*b", "- 2*c*b", "polarize"),
    ("if parity((i, j, k, l))", "if i > j", "cut_orientation"),
    ("- int(edge[0] == v)", "+ int(edge[0] == v)", "incidence"),
    ("times(3,v),u", "times(2,v),u", "rot_trace"),
    ("times(-1,v),times(3,u)", "times(1,v),times(3,u)", "rot_trace"),
    ("(0,1),(2,3)", "(0,1),(1,3)", "endpoint"),
    ("k + 2*j,", "k + j,", "laguerre"),
    ("-2*j*(k+j)", "-2*j*(k+j+1)", "laguerre"),
    ("(2, 0, 2, -1, 0)", "(2, 0, 2, 1, 0)", "character"),
    ("(3, -1, -1, 0, 1)", "(3, 1, -1, 0, 1)", "character"),
    ("return 1+q, a*", "return 1-q, a*", "euler"),
    ("a*(1-q),", "a*(1+q),", "euler"),
    ("a*(a+1)*q", "a*(a-1)*q", "euler"),
    ("2*a*q, 1+q", "a*q, 1+q", "supersolution"),
    ("(1+t)*(1+t)", "(1+t)*(1+2*t)", "variance"),
    ("Q(t, 1+t)", "Q(t, 2+t)", "moment"),
    ("return 3*a3,", "return 2*a3,", "pressure"),
    ("Q(5, 2)*b5", "Q(3, 2)*b5", "pressure"),
    ("return -2*cap_s_squared", "return -cap_s_squared", "volume"),
    ("- Q(moment, 2)", "+ Q(moment, 2)", "volume"),
    ("Q(d*d, low*low)", "Q(d*d, 2*low*low)", "cap_bound"),
    ("Q(1,18*low)", "Q(1,17*low)", "cap_bound"),
    ("1+penalty+(k+c)*eta", "1+penalty+k*eta", "finite_bound"),
    ("k-(k+c)*eta", "k-(k-c)*eta", "finite_bound"),
    ("Q(k - tau, 1 + tau)", "Q(k - tau, 1 + 2*tau)", "coercivity"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8",newline=chr(10))
    if sys.argv[1:] == ["core"]:
        try:
            checks()
        except Gate as exc:
            print("FAIL",exc)
            return 17
        print("CORE OK")
        return 0
    need(not sys.argv[1:], "arguments")
    path = Path(__file__)
    data = path.read_bytes()
    need(data.isascii() and 13 not in data and data.endswith(bytes([10])), "ascii_lf")
    need(not data.startswith(bytes([35,33])) and max(map(len,data.splitlines())) <= 115, "columns")
    for token in (bytes([47]),bytes([92]),bytes([42,42]),b"flo"+b"at",b"ass"+b"ert",b".bit_"+b"count("):
        need(token not in data, "tokens")
    prefix,sep,tail = data.decode("ascii").partition("MUTANTS = (")
    need(bool(sep), "manifest")
    lf = bytes([10])
    for opt in (False,True):
        cp = run_child(path,opt)
        need((cp.returncode,cp.stdout,cp.stderr) == (0,b"CORE OK"+lf,b""), "baseline")
    print("Exact geometry, directed link, radial and perturbation checks: PASS")
    with tempfile.TemporaryDirectory() as tmp:
        for i,(old,new,label) in enumerate(MUTANTS,1):
            need(prefix.count(old) == 1 and old != new, "anchor "+old)
            candidate = Path(tmp).joinpath("variant"+str(i)+".py")
            candidate.write_bytes((prefix.replace(old,new,1)+sep+tail).encode("ascii"))
            want = ("FAIL "+label).encode("ascii")+lf
            for opt in (False,True):
                cp = run_child(candidate,opt)
                need((cp.returncode,cp.stdout,cp.stderr) == (17,want,b""), "mutation "+str(i)+":"+repr(cp))
            print("M%02d"%i,label)
    print("Physical source mutants killed in both modes:",len(MUTANTS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
