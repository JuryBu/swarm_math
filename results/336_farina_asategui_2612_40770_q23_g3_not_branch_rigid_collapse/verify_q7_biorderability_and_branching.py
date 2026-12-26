"""Exact certificate replay; correctness for all levels uses the accompanying proofs."""
import ast
import functools
import itertools
import json
import os
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(ok, tag):
    if not ok:
        raise Failure(tag)


def inv(w):
    return w[::-1].swapcase()


def red(w):
    # Normalization using only inverse cancellation and [a,c]=1.
    out = []
    for s in w:
        if out and out[-1] == s.swapcase():
            out.pop()
        elif out and s.lower() in "ac" and out[-1].lower() in "ac":
            i = len(out)
            while i and out[i-1].lower() in "ac":
                i -= 1
            block = "".join(out[i:]) + s
            a = block.count("a") - block.count("A")
            c = block.count("c") - block.count("C")
            out[i:] = "a"*a + "A"*(-a) + "c"*c + "C"*(-c)
        else:
            out.append(s)
    return "".join(out)


def conj(x, g):
    return red(inv(g) + x + g)


def comm(x, g):
    return red(inv(x) + conj(x, g))


GEN = {"a": ("a", "b", ""), "b": ("", "b", "c"), "c": ("a", "", "c")}


def section(w, i):
    loc, state = i, ""
    for s in w:
        jump = int(s.lower() == "b")
        if s.isupper():
            loc = (loc - jump) % 3
            state += inv(GEN[s.lower()][loc])
        else:
            state += GEN[s][loc]
            loc = (loc + jump) % 3
    return red(state), loc


def act(w, v):
    out = ""
    for d in v:
        w, pos = section(w, int(d)-1)
        out += str(pos+1)
    return out, w


def killed_by_sections(w):
    # A closed finite list of states, all root-trivial, fixes every word.
    stack, seen = [red(w)], set()
    while stack:
        s = stack.pop()
        if not s or s in seen:
            continue
        need(len(seen) < 30 and len(s) < 500, "state budget")
        seen.add(s)
        for i in range(3):
            u, j = section(s, i)
            need(i == j, "nontrivial section permutation")
            stack.append(u)
    return len(seen)


def g3():
    # Check [a,c]=1 BEFORE using the rewriting rule: corresponding generator
    # sections at each coordinate either agree or one is the empty word.
    need(all(u == v or not u or not v for u, v in zip(GEN["a"], GEN["c"])), "ac")
    a, b = "a", "b"
    g = "Ab"
    h = comm(a, b)
    t = conj(a, inv(b))
    u = comm(a, t)
    x = comm(a, conj(inv(u), inv(t)))
    y = comm(x, g)
    need([section(g, i) for i in range(3)] == [("A", 1), ("", 2), ("c", 0)], "mover")
    need([act(g*m, "11")[0] for m in range(4)] == ["11", "21", "31", "11"], "orbit")
    need(act(g*3, "11") == ("11", ""), "return section")
    need([section(u, i) for i in range(3)] == [(h, 0), ("", 1), ("", 2)], "lift one")
    need([section(x, i) for i in range(3)] == [(u, 0), ("", 1), ("", 2)], "lift two")
    need(act(y, "1121")[0] == "1122", "nonidentity")
    rel = red(y + conj(y, g) + conj(y, g*2))
    states = killed_by_sections(rel)
    need(states == 2, "identity certificate shape")
    return {"orbit": [11, 21, 31], "nonidentity": [1121, 1122], "closed_states": states}


def hn():
    # Root cycles are stored as exponents, positions 1 to D. None denotes the
    # directed state, distinct from any bare cycle. Check H_n parameter cases.
    cases = 0
    for p, d1 in [(2, 4), (3, 3), (5, 5)]:
        for vec in itertools.product((-1, 0, 1), repeat=d1-1):
            for i in range(1, d1):
                j = d1-i
                if vec[i-1] % p == 0 or vec[j-1] % p != 0:
                    continue
                for d in [d1, d1*p]:
                    dn = d*p
                    table = list(vec) + [0]*(d-d1) + [None]
                    k = (i-j) % d
                    src = (i-1-k) % d
                    need(src == j-1 and table[src] is not None, "GGS source")
                    change = (table[src] - table[i-1]) % dn
                    need(change % p != 0, "GGS displacement")
                    orbit = {(r*change) % dn for r in range(dn)}
                    need(len(orbit) == dn and (dn*change) % dn == 0, "GGS cycle")
                    need(vec[i-1] % p != vec[j-1] % p, "commutator marker")
                    cases += 1
    need(cases > 100, "GGS cases")
    return cases


@functools.lru_cache(None)
def bits(r, n):
    # Restrict the global diagonal order to coordinates 1 through r.
    seq, diagonal = [], 1
    while len(seq) < n:
        for i in range(1, min(diagonal, r)+1):
            seq.append((i-1, diagonal-i))
            if len(seq) == n:
                break
        diagonal += 1
    return tuple(seq)


def stream(z, n):
    return tuple((z[i] >> k) & 1 for i,k in bits(len(z), n))


def near(z, n):
    i,k = bits(len(z), n+1)[n]
    t = list(z)
    t[i] ^= 1 << k
    return tuple(t)


def radial(a, z, j):
    if a == z:
        return 0
    # Some coordinate differs, hence finite loop on integer centers.
    n = 0
    while True:
        i,k = bits(len(a), n+1)[n]
        if ((a[i] ^ z[i]) >> k) & 1:
            return (1 << n) if n >= j else 0
        n += 1


def shifted(z, j, a, coeff):
    t = list(z)
    delta = 1 if a is None else radial(a, z[:j-1], j)
    t[j-1] += coeff * delta
    return tuple(t)


def basis_key(a):
    return (0,) if a is None else (1,)+a


def sign(f):
    nz = [a for a in f if f[a]]
    if not nz:
        return 0
    lead = f[max(nz, key=basis_key)]
    return 1 if lead > 0 else -1


def add(f, g):
    return {a: f.get(a,0) + g.get(a,0) for a in set(f) | set(g)}


def triangular():
    need(bits(3,6) == ((0,0),(0,1),(1,0),(0,2),(1,1),(2,0)), "bit schedule")
    prefix_tests = 0
    for j in range(2, 6):
        a = tuple(0 for _ in range(j-1))
        for n in range(17):
            seq = bits(j, n)
            before = [(i,k) for i,k in seq if i != j-1]
            d = sum(i == j-1 for i,k in seq)
            need(tuple(before) == bits(j-1, len(before)) and len(before) >= d, "prefix budget")
            for m in range(n, n+3):
                v = tuple(0 for _ in range(j))
                w = near(v, m)
                need(stream(shifted(v,j,a,1),n) == stream(shifted(w,j,a,1),n), "prefix shear")
                need(shifted(shifted(w,j,a,1),j,a,-1) == w, "inverse shear")
                prefix_tests += 1
        # Distinct centers have distinct isolated singularities.
        centers = [a, near(a,0), near(a,1), near(a,2)]
        for center in centers:
            w = near(center,j+5)
            for b in centers:
                diff = radial(b,w,j)-radial(b,center,j)
                need(diff == ((1 << (j+5)) if b == center else 0), "basis independence")
        z = near(a,j+3)
        trans = tuple(2*i-1 for i in range(j-1))
        def move(q):
            return tuple(v+u for v,u in zip(q,trans))
        need(radial(move(a),move(z),j) == radial(a,z,j), "center covariance")
    # Nonconstant earlier shears, not just translations, must preserve centers.
    for a in itertools.product(range(-2,3), repeat=2):
        for z in [near(a,0),near(a,3),near(a,6),a]:
            aa = shifted(a,2,(0,),1)
            zz = shifted(z,2,(0,),1)
            need(radial(aa,zz,3) == radial(a,z,3), "nonlinear covariance")
    # Exhaust finite sign/addition projections on sample of a kernel.
    indices = [None,(-2,),(0,),(3,)]
    forms = [dict(zip(indices,v)) for v in itertools.product((-1,0,1), repeat=4)]
    good = [f for f in forms if sign(f) == 1]
    for f in forms:
        need(sign(f) == -sign({a:-v for a,v in f.items()}), "trichotomy")
        tr = {(None if a is None else (a[0]+1,)):v for a,v in f.items()}
        need(sign(tr) == sign(f), "conjugation invariant kernel")
    for f in good:
        for g in good:
            need(sign(add(f,g)) == 1, "cone product")
    need(len(good) == 40 and sign({None:99,(0,):-1}) == -1, "leading index")
    cylinders = 0
    for n in range(8):
        j = n+2
        for word in itertools.product((0,1), repeat=n):
            cen = [0]*(j-1)
            for s,(i,k) in zip(word,bits(j-1,n)):
                cen[i] |= s << k
            cen = tuple(cen)
            z = near(cen,j)
            need(stream(z,n) == word and radial(cen,z,j) == 1 << j, "nonzero rigid action")
            for m in range(n):
                need(radial(cen,near(cen,m),j) == 0, "off-cylinder")
            # Congruences for a translation to the complement word.
            dst = near(cen,0)
            delta = tuple(w-u for w,u in zip(dst,cen))
            need(stream(tuple(u+v for u,v in zip(cen,delta)),n) == stream(dst,n), "transitivity")
            cylinders += 1
    return {"prefix_pairs":prefix_tests, "positive_sums":len(good)**2, "rigid_cylinders":cylinders}



def branch_models():
    def m(x,y):
        return tuple(y[s] for s in x)
    def iv(x):
        return tuple(x.index(s) for s in range(len(x)))
    def pw(x,n):
        t = tuple(range(len(x)))
        for _ in range(n):
            t = m(t,x)
        return t
    def cj(x,g):
        return m(iv(g),m(x,g))
    identity = tuple(range(9))
    flags = []
    for twist in [0,1]:
        # Each of the three factors consists of arbitrary permutations on its
        # three leaves. A twist in one block makes the return nonidentity.
        g = tuple(3*((v+1)%3)+(u+twist*int(v==2))%3 for v in range(3) for u in range(3))
        ret = pw(g,3)
        factor = tuple(ret[s] if s < 3 else s for s in range(9))
        x = factor if factor != identity else (1,0,2,3,4,5,6,7,8)
        y = m(iv(x),cj(x,g))
        need(cj(x,ret) == x and y != identity, "rigid return factor")
        need(m(y,m(cj(y,g),cj(y,pw(g,2)))) == identity, "branch product")
        flags.append(factor != identity)
    need(flags == [False,True], "both branch cases")
    return 2


def split_cone_checks():
    # Right actions: shear f first, then translation s in coordinate one.
    def pull(f,s):
        return {(None if a is None else (a[0]-s,)):v for a,v in f.items()}
    def prod(x,y):
        f,s = x
        h,t = y
        return add(f,pull(h,s)), s+t
    def inverse(x):
        f,s = x
        return {a:-v for a,v in pull(f,-s).items()}, -s
    def sg(x):
        f,s = x
        return (1 if s>0 else -1) if s else sign(f)
    def ev(x,z):
        f,s = x
        q,t = z
        val = sum(c*(1 if a is None else radial(a,(q,),2)) for a,c in f.items())
        return q+s,t+val
    ms = list(itertools.product((-1,0,1),repeat=2))
    elems = [({None:v,(0,):w},s) for v,w in ms for s in (-1,0,1)]
    pairs = 0
    for x in elems:
        need(sg(x) == -sg(inverse(x)), "extension sign inverse")
        need(sg(prod(x,inverse(x))) == 0, "extension inverse")
        for y in elems:
            pairs += 1
            h = prod(x,y)
            if sg(x)>0 and sg(y)>0:
                need(sg(h)>0, "extension sign product")
            need(sg(prod(inverse(y),prod(x,y))) == sg(x), "extension conjugation")
            for z in [(0,0),(1,-4),(8,1),(-8,0)]:
                need(ev(h,z) == ev(y,ev(x,z)), "extension action")
    return pairs


MUTATIONS = [
    ('g = "Ab"', 'g = "ab"'),
    ('conj(a, inv(b))', 'conj(a, b)'),
    ('comm(a, conj(inv(u), inv(t)))', 'comm(a, conj(u, inv(t)))'),
    ('rel = red(y + conj(y, g) + conj(y, g*2))', 'rel = red(y + conj(y, g))'),
    ('== "1122", "nonidentity"', '== "1121", "nonidentity"'),
    ('loc = (loc - jump) % 3', 'loc = (loc + jump) % 3'),
    ('"c": ("a", "", "c")', '"c": ("b", "", "c")'),
    ('k = (i-j) % d', 'k = (j-i) % d'),
    ('change = (table[src] - table[i-1]) % dn', 'change = (table[src] - table[src]) % dn'),
    ('src = (i-1-k) % d', 'src = (i-k) % d'),
    ('if n >= j else 0', 'if n > j else 0'),
    ('if a == z:\n        return 0', 'if a == z:\n        return 1'),
    ('seq.append((i-1, diagonal-i))', 'seq.append((i-1, diagonal-i+1))'),
    ('t[j-1] += coeff * delta', 't[j-1] += delta'),
    ('lead = f[max(nz, key=basis_key)]', 'lead = f[min(nz, key=basis_key)]'),
    ('(0,) if a is None else (1,)+a', '(2,) if a is None else (1,)+a'),
    ('if n >= j else 0', 'if n >= 0 else 0'),
    ('(1 << n) if n >= j', '(1 << (n+1)) if n >= j'),
    ('states == 2', 'states == 3'),
    ('x = factor if factor != identity', 'x = identity if factor != identity'),
    ('return add(f,pull(h,s)), s+t', 'return add(f,pull(h,-s)), s+t'),
    (
        'return (1 if s>0 else -1) if s else sign(f)',
        'return sign(f) if sign(f) else ((1 if s>0 else -1) if s else 0)',
    ),
]


def audit(raw):
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ASCII-LF")
    need(not raw.startswith(b"#!"), "shebang")
    for node in ast.walk(ast.parse(raw)):
        need(not isinstance(node, (ast.Assert, ast.Div)), "forbidden expression")
        if isinstance(node, ast.Constant):
            need(not isinstance(node.value, (float, complex)), "inexact constant")


def run():
    return {
        "G3": g3(),
        "Hn_samples": hn(),
        "triangular": triangular(),
        "branch_cases": branch_models(),
        "semidirect_pairs": split_cone_checks(),
    }


def mutants(raw):
    src = raw.decode("ascii")
    head, mark, tail = src.partition("\nMUTATIONS = [")
    need(bool(mark), "mutation boundary")
    baseline = json.dumps(run(),sort_keys=True)
    count = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp, "candidate.py")
        for number, (before, after) in enumerate([("", "")]+MUTATIONS):
            if number:
                need(head.count(before) == 1, "nonunique target "+str(number))
            mod = head.replace(before,after,1) if number else head
            path.write_bytes((mod+mark+tail).encode("ascii"))
            for flags in [("-B","-S"),("-B","-S","-O")]:
                proc = subprocess.run([sys.executable,*flags,os.fspath(path)],capture_output=True,timeout=20)
                if not number:
                    ok_b = proc.returncode == 0 and proc.stdout.decode("ascii").strip() == baseline
                    need(ok_b, "baseline subprocess")
                else:
                    ok_m = proc.returncode == 1 and proc.stderr.startswith(b"FAIL: ")
                    need(ok_m, "surviving or invalid mutant " + str(number))
                    count += 1
    return {"mutants":len(MUTATIONS),"rejections":count,"baselines":2}


def main():
    raw = pathlib.Path(__file__).read_bytes()
    audit(raw)
    if sys.argv[1:] == ["--mutate"]:
        result = mutants(raw)
    elif not sys.argv[1:]:
        result = run()
    else:
        raise Failure("usage: optional --mutate")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except Failure as err:
        print("FAIL: "+str(err), file=sys.stderr)
        sys.exit(1)
