"""Exact two-root corner coupling and separated dyadic block controls (stdlib)."""
import ast
import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path


class CheckError(Exception):
    pass


# === BEGIN PRODUCTION CORE ===
def sum_mult(a):
    counts = Counter()
    for u, v in combinations_with_replacement(a, 2):
        counts[u + v] += 1
    return counts


def legal_subsets(points):
    points = tuple(points)
    for mask in range(1 << len(points)):
        a = tuple(x for i,x in enumerate(points) if mask & (1<<i))
        if max(sum_mult(a).values(),default=0)<=2:
            yield a


def atlas(a):
    a = set(a)
    arms, full = {}, {}
    for x in sorted(a):
        rays = sorted(z - x for z in a if z != x)
        for h, k in combinations(rays, 2):
            arms.setdefault((h, k), set()).add(x)
            if x + h + k in a:
                full.setdefault((h, k), set()).add(x)
    return arms, full


def profiles(a):
    a = set(a)
    freq = Counter()
    trip = Counter()
    for x, y in combinations(sorted(a), 2):
        d = y - x
        freq[d] += 1
        if y + d in a:
            trip[d] += 1
    return freq, trip


def projected_star(a, x, y):
    step = y - x
    if 2 * y - x not in a:
        return set()
    return {tuple(sorted((step,z-x))) for z in a if z not in (x,y) and z + step in a}


def overlap_sum(freq, trip):
    return 2 * sum(n * (freq[d] - 2) for d,n in trip.items())


def defects(arms, full):
    dirty = set()
    amb = 0
    for (h, k), xs in full.items():
        for x in xs:
            others = arms[h, k] - {x}
            require(others <= {x + h, x + k}, "translated L violates coupling")
            if others:
                amb += 1
            if others or h == -k:
                dirty.add(2 * x + h + k)
    return amb, dirty


def rows(a):
    starts = {}
    for x, y in combinations(sorted(a), 2):
        starts.setdefault(y - x, []).append(x)
    result = {}
    for h, bases in starts.items():
        result[h] = tuple(sorted(u + v + h for u, v in combinations(bases, 2)))
    return result


def gap_deck(a):
    deck = {}
    for x,y,z in combinations(sorted(a),3):
        deck.setdefault((y-x,z-y),set()).add(x)
    return deck


def mirror_stats(deck):
    flux = shapes = product_sum = diagonal = ap_pairs = 0
    tags = {(min(h,k),max(h,k)) for h,k in deck}
    for u,v in tags:
        roots = deck.get((u,v),set())
        mates = deck.get((v,u),set())
        a,b = len(roots),len(mates)
        if u == v:
            diagonal += a
            ap_pairs += a*(a-1)//2
        else:
            flux += abs(a-b)
            if a and b:
                require(all(y-x in {-v,0,u} for x in roots for y in mates), "reflected roots")
                require(min(a,b)==1 and a*b<=3,"reflected multiplicity")
                product_sum += a*b
                shapes += 1
    return flux,shapes,product_sum,diagonal,ap_pairs


def dirty_mass(rowmap, bad):
    loss = Fraction(0)
    for ss in rowmap.values():
        if not ss:
            continue
        lost = sum(t - s for s, t in combinations(ss, 2) if t in bad or s in bad)
        loss += Fraction(2 * lost, len(ss))
    return loss


def factors(p):
    return tuple(2 * p * i + (i * i % p) for i in range(p))


def grid(p):
    s = factors(p)
    base = 4 * p * p + 1
    return tuple(sorted(h + base * v for h, v in product(s, repeat=2)))


def horizontal_mass(p, removed, span):
    s = factors(p)
    upper = sorted(a+b for a,b in combinations(s,2))
    e = len(upper)
    gap = sum((2*i+1-e)*z for i,z in enumerate(upper))
    left = max(0,e-removed)
    return Fraction(left * (4*p*p+1) * gap, span * e)


def lift(numbers, used, precision):
    width = (2 * max(numbers)).bit_length()
    end = max(used, precision) + width
    return tuple(Fraction(n * ((1 << end) + 1), 1 << end) for n in numbers), end


def twin(p, used, precision):
    g = grid(p)
    size = p ** 4
    low, mark = lift(tuple(10 * size + n for n in g), used, precision)
    high, stop = lift(tuple(30 * size + n for n in g), mark, precision)
    return low, high, stop


def bins(lo, hi):
    counts = Counter()
    vals = set()
    for u, v in product(lo, hi):
        z = u + v
        counts[z.numerator // z.denominator] += 1
        vals.add(z)
    return counts, len(vals)
# === END PRODUCTION CORE ===


def require(ok, reason):
    if not ok:
        raise CheckError(reason)


def direct(a):
    a = tuple(sorted(a))
    if not a:
        return {}, {}, {}, {}, {}, set(), 0
    directions = sorted({x-y for x in a for y in a if x != y})
    lo, hi = {}, {}
    dirty, amb = set(), 0
    for h,k in combinations(directions, 2):
        roots = {x for x in a if x+h in a and x+k in a}
        completed = {x for x in roots if x+h+k in a}
        if roots:
            lo[h,k] = roots
        if completed:
            hi[h,k] = completed
        for x in completed:
            copies = sum(y != x for y in roots)
            amb += int(copies > 0)
            if copies or h+k == 0:
                dirty.add(x+(x+h+k))
    freq = {h:sum(x+h in a for x in a) for h in directions if h > 0}
    trip = {h:n for h in freq for n in [sum(x-h in a and x+h in a for x in a)] if n}
    rm = {h:tuple(sorted(i+j+h for i in a for j in a if i<j and i+h in a and j+h in a)) for h in freq}
    return lo, hi, freq, trip, rm, dirty, amb


def tests(env):
    fs = env
    universe = (0,1,2,3,4,5,6,7)
    reference = [t for k in range(len(universe)+1) for t in combinations(universe,k)
                 if all(sum(x<=s-x and s-x in t for x in t)<=2 for s in range(15))]
    found = list(fs["legal_subsets"](universe))
    require(len(set(found))==len(found) and set(found)==set(reference),"entire small exact domain")
    for a in [(), (0,), (0,1,2,3), (0,1,2,4,5), (0,1,2,3,6,8), (0,1,3,4), (0,1,2,5,6,10), (-5,-3,1,3)]:
        sums = {s:sum(x <= s-x and s-x in a for x in a) for s in {x+y for x in a for y in a}}
        require(fs["sum_mult"](a) == sums, "unordered exact")
        lo,hi,f,t,rm,dirty,amb = direct(a)
        require(fs["atlas"](a) == (lo,hi), "signed atlas")
        require(fs["profiles"](a) == (f,t), "step profiles")
        require(fs["rows"](a) == rm, "raw rows")
        if max(sums.values(),default=0) <= 2:
            require(fs["defects"](lo,hi) == (amb,dirty), "defects and label")
            dd = fs["gap_deck"](a)
            brute = {(h,k):{x for x in a if x+h in a and x+h+k in a} for h in f for k in f}
            require(dd=={t:rs for t,rs in brute.items() if rs},"positive gap deck")
            flux,shapes,xprod,nap,ap2 = fs["mirror_stats"](dd)
            tris = list(combinations(sorted(a),3))
            mirror_pairs = [(u,v) for u,v in combinations(tris,2) if u[0]+v[2]==u[1]+v[1]==u[2]+v[0]]
            ng = sum(1 for u,v in mirror_pairs if u[1]-u[0]!=u[2]-u[1])
            nb = sum(v*(v-1)//2 for v in t.values())
            require(xprod==ng and nap==sum(t.values()) and ap2==nb, "mirror totals")
            grouped = Counter((v-u,w-v) for u,v,w in tris)
            bn = {(min(h,k),max(h,k)) for h,k in grouped if h!=k and (k,h) in grouped}
            require(shapes==len(bn) and flux==len(tris)-2*len(bn)-nap,"directional imbalance")
            actual = sum(len(lo[tag])-1 for tag,xs in hi.items() for _ in xs)
            require(fs["overlap_sum"](f,t)==actual,"correlation identity")
            for x,y in product(a,repeat=2):
                if x!=y:
                    want = {tag for tag,xs in hi.items() if x in xs and y in lo[tag]}
                    require(fs["projected_star"](set(a),x,y)==want, "ordered star")
        cost = Fraction(0)
        for rr in rm.values():
            if rr:
                cost += Fraction(sum(abs(x-y) for x in rr for y in rr if x in dirty or y in dirty),len(rr))
        require(fs["dirty_mass"](rm,dirty) == cost, "weighted removal")
    neg = (-25,-5,-1,1,5,25)
    _,negfull = atlas(neg)
    require(all(not all(x in negfull.get(e,set()) for e in combinations(ds,2))
                for x in neg for ds in combinations(sorted(y-x for y in neg if y!=x),3)), "all links triangle-free")
    require(sum_mult(neg)[0]==3, "three mirror pairs")
    try:
        fs["mirror_stats"](gap_deck(neg))
    except CheckError:
        pass
    else:
        raise CheckError("disjoint mirrored open wedges must fail")
    invalid = (0,2,4,8,10,12)
    l,r = atlas(invalid)
    try:
        fs["defects"](l,r)
    except CheckError:
        pass
    else:
        raise CheckError("translated 3AP must fail")
    for p in (3,5,7):
        s = tuple(2*p*i + pow(i,2,p) for i in range(p))
        g = sorted(x+(4*p*p+1)*y for x in s for y in s)
        require(fs["factors"](p)==s, "Sidon coords")
        require(list(fs["grid"](p))==g, "product coords")
    for p in (3,5):
        g = grid(p)
        f = factors(p)
        dirs = sorted(v-u for u,v in combinations(f,2))
        m = rows(g)
        for deleted in (0,1,len(dirs)):
            remain = {d:m[d] for d in dirs[deleted:]}
            labels = set().union(*(set(row) for row in remain.values()))
            want = dirty_mass(remain,labels) * Fraction(1,40*p**4)
            require(fs["horizontal_mass"](p,deleted,20*p**4)==want, "literal row dispersion")
    for nums,used,bits in [((2,5),0,6),((3,8),19,2)]:
        pts,end = fs["lift"](nums,used,bits)
        target = max(used,bits)+(max(nums)*2).bit_length()
        require(end==target and all(y==n+Fraction(n,2**target) for n,y in zip(nums,pts)), "residue slice")
    p = 3
    g = grid(p)
    lo,hi,stop = fs["twin"](p,0,5)
    ints1 = tuple(810+x for x in g)
    ints2 = tuple(2430+x for x in g)
    b1 = 5+(2*max(ints1)).bit_length()
    b2 = b1+(2*max(ints2)).bit_length()
    require(stop==b2 and lo==tuple(x+Fraction(x,2**b1) for x in ints1), "low twin")
    require(hi==tuple(x+Fraction(x,2**b2) for x in ints2), "high twin")
    freq,distinct = fs["bins"](lo,hi)
    truth = Counter(x+y for x in ints1 for y in ints2)
    require(freq==truth and distinct==len(lo)*len(hi), "bin versus equality")


def exhaustive():
    nsets = corners = dirtytotal = edgeuses = pairs = starpairs = maxcopy = maxlen = 0
    for pts in legal_subsets(range(13)):
        nsets += 1
        n = len(pts)
        arms,full = atlas(pts)
        m,b = profiles(pts)
        amb,bad = defects(arms,full)
        rm = rows(pts)
        trip = sum(b.values())
        corr = sum(len(arms[tag])-1 for tag,rs in full.items() for _ in rs)
        require(corr==overlap_sum(m,b), "all-star sum")
        require(amb<=corr<=2*amb, "root multiplicity")
        require(trip <= n and max(b.values(),default=0)<=2, "AP packing")
        require(2*sum(i*i for i in m.values())<=3*n*n, "energy")
        require(amb <= 2*sum(b[h]*m[h] for h in b) and amb**2<=12*n**3, "incidence cost")
        require(len(bad)<=trip+amb, "defect support")
        counted = sum(sum(s in bad for s in rr) for rr in rm.values())
        require(counted<=2*len(bad), "two row labels")
        require(dirty_mass(rm,bad)<=2*24*counted, "loss on diameter 12")
        for (h,k),roots in full.items():
            maxlen = max(maxlen,len(arms[h,k]))
            if h != -k:
                require(len(roots)==1, "four corners distinct")
            maxcopy = max(maxcopy,len(roots))
        conflict = set()
        for tag,roots in full.items():
            for x in roots:
                for y in arms[tag]-{x}:
                    require(y-x in tag and (2*y-x) in pts, "star center")
                    conflict.add(tuple(sorted((x,y))))
        require(len(conflict)<=2*trip, "most pairs edgeless")
        for x,y in combinations(pts,2):
            for u,v in ((x,y),(y,x)):
                target = {tag for tag,rs in full.items() if u in rs and v in arms[tag]}
                require(projected_star(set(pts),u,v)==target, "full ordered pair scan")
        nonfold = sum(len(xs) for (h,k),xs in full.items() if h != -k)
        require(nonfold%4==0, "corner symmetry")
        D = nonfold//4
        flux,shapes,pm,ap,ap2 = mirror_stats(gap_deck(pts))
        require(pm+ap2==2*D and ap==trip,"rectangle ledger")
        charge = sum(b[h]*m[h] for h in b)
        require(0<=pm-shapes<=charge, "multiple mirror charge")
        balance = flux-n*(n-1)*(n-2)//6+4*D
        require(-n<=balance<=2*charge, "near chiral deck")
        corners += D
        dirtytotal += len(bad)
        pairs += n*(n-1)//2
        starpairs += len(conflict)
        edgeuses += amb
    require(maxlen==3 and maxcopy>=1 and edgeuses>0 and dirtytotal>0, "sharp L examples")
    return [nsets,corners,dirtytotal,edgeuses,pairs,starpairs,maxlen]


def blocks():
    output = []
    universe = []
    for p in (3,5,7,11):
        used = (len(universe)+3)*4
        lo,hi,_end = twin(p,used,10)
        freq,nval = bins(lo,hi)
        cnt4 = sum(z==4 for z in freq.values())
        require(cnt4==(p*(p-1)//2)**2 and nval==p**4 and max(freq.values())==4, "twin collapse")
        require(max(sum_mult(lo+hi).values())==2, "rational twins")
        require(all(c<d and d-c>=1 for c,d in zip(lo+hi,(lo+hi)[1:])), "unit spaced")
        ln = [x.numerator//x.denominator for x in lo]
        s = factors(p)
        shifts = [v-u for u,v in combinations(s,2)]
        require(len(set(shifts))==p*(p-1)//2, "many horizontal directions")
        for h in shifts:
            origins = [x for x in ln if x+h in ln]
            require(len(origins)==p and len({a+b+h for a,b in combinations(origins,2)})==p*(p-1)//2, "faithful rows")
        if p<=5:
            universe.extend(lo+hi)
            require(max(sum_mult(universe).values())==2,"nested distinct slices")
            small,full = atlas(lo)
            require(all(len(small[tag])==1 for tag in full), "all corners private")
        mass = horizontal_mass(p,len(shifts)//2,20*p**4)
        output.append([p,nval,cnt4,mass.numerator,mass.denominator])
    return output


MUTATIONS = (
    ("sum((2*i+1-e)*z","sum((2*i-e)*z"),
    ("max(0,e-removed)","max(0,e+removed)"),
    ("setdefault((y-x,z-y),set())","setdefault((z-y,y-x),set())"),
    ("(y-x,z-y),set()).add(x)","(y-x,z-y),set()).add(y)"),
    ("range(1 << len(points))","range(1 << (len(points)-1))"),
    ("max(sum_mult(a).values(),default=0)<=2","max(sum_mult(a).values(),default=0)<=1"),
    ("flux += abs(a-b)","flux += a+b"),
    ("product_sum += a*b","product_sum += a+b"),
    ("all(y-x in {-v,0,u}","all(True or y-x in {-v,0,u}"),
    ("if 2 * y - x not in a:","if 2 * x - y not in a:"),
    ("and z + step in a}","and z - step in a}"),
    ("2 * sum(n * (freq[d] - 2)","sum(n * (freq[d] - 2)"),
    ("(freq[d] - 2) for","(freq[d] - 1) for"),
    ("combinations_with_replacement(a, 2)", "combinations(a, 2)"),
    ("counts[u + v] += 1", "counts[u - v] += 1"),
    ("if z != x)", "if z > x)"),
    ("if x + h + k in a:", "if x + h - k in a:"),
    ("freq[d] += 1", "freq[d] += 2"),
    ("if y + d in a:", "if x + d in a:"),
    ("others <= {x + h, x + k}", "others <= set(arms[h, k])"),
    ("others or h == -k", "others and h == -k"),
    ("2 * x + h + k", "x + h + k"),
    ("starts.setdefault(y - x, []).append(x)", "starts.setdefault(y - x, []).append(y)"),
    ("sorted(u + v + h for", "sorted(u + v - h for"),
    ("if t in bad or s in bad", "if t in bad and s in bad"),
    ("2 * lost, len(ss)", "lost, len(ss)"),
    ("2 * p * i + (i * i % p)", "2 * p * i - (i * i % p)"),
    ("for i in range(p))", "for i in range(p-1))"),
    ("4 * p * p + 1", "2 * p * p + 1"),
    ("sorted(h + base * v for", "sorted(h + (base+1) * v for"),
    ("max(used, precision) + width", "min(used, precision) + width"),
    ("n * ((1 << end) + 1)", "n * ((1 << end) - 1)"),
    ("10 * size + n", "11 * size + n"),
    ("30 * size + n", "31 * size + n"),
    ("mark, precision)", "used, precision)"),
    ("counts[z.numerator // z.denominator] += 1", "counts[z.numerator // z.denominator] += 2"),
    ("vals.add(z)", "vals.add(z.numerator // z.denominator)"),
)

def mutations(source):
    src = source.split("# === BEGIN PRODUCTION CORE ===\n",1)[1].split("# === END PRODUCTION CORE ===\n",1)[0]
    tree = ast.parse(src)
    lines = src.splitlines(True)
    funcs = {n.name:"".join(lines[n.lineno-1:n.end_lineno]) for n in tree.body if isinstance(n,ast.FunctionDef)}
    covered = Counter()
    for old,new in MUTATIONS:
        require(src.count(old) == 1 and new!=old, "nonunique "+old)
        owners = [f for f,body in funcs.items() if old in body]
        require(len(owners)==1,"wrong owner "+old)
        env = {"CheckError":CheckError,"require":require,"Counter":Counter,"Fraction":Fraction,"product":product}
        env.update(combinations=combinations,combinations_with_replacement=combinations_with_replacement)
        exec(compile(src.replace(old,new),"<mutant>","exec"), env)
        try:
            tests(env)
        except CheckError:
            covered[owners[0]]+=1
        else:
            raise CheckError("survived "+old)
    require(set(funcs)==set(covered) and min(covered.values())>=2,"core coverage")
    return dict(sorted(covered.items()))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes()
    src = raw.decode("utf-8")
    require(b"\r" not in raw and not raw.startswith(b"\xef\xbb\xbf") and raw.endswith(b"\n"),"encoding")
    require(max(map(len,raw.splitlines()))<=240,"line width")
    for node in ast.walk(ast.parse(src,feature_version=9)):
        require(not isinstance(node,(ast.Div,ast.Assert,ast.Lambda)), "syntax")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value,float),"float")
        if isinstance(node,ast.Attribute):
            require(node.attr!="bit_count","bit_count")
        if isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow):
            require(not isinstance(node.right,ast.UnaryOp), "signed power")
    tests(globals())
    print(json.dumps(dict(blocks=blocks(),subsets=exhaustive(),mutations=mutations(src)),sort_keys=True,separators=(",",":")))


if __name__=="__main__":
    main()
