"""Exact certificates for B2[2] rectangle routing, local links, and finite density bottlenecks."""
import ast
import hashlib
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path


class CheckError(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise CheckError(reason)


# BEGIN PRODUCTION
def sum_table(points):
    result = defaultdict(list)
    for a,b in combinations_with_replacement(sorted(points),2):
        result[a+b].append((a,b))
    return dict(result)


def local_link(points,x):
    offsets = sorted(u-x for u in points if u != x)
    return {(h,k) for h,k in combinations(offsets,2) if x+h+k in points}


def free_model(n,edges):
    digits = [5**i for i in range(n)]
    words = {0,*digits}
    words.update(digits[i]+digits[j] for i,j in edges)
    return tuple(digits),words


def raw_rows(points,width):
    fam = defaultdict(list)
    for a,b in combinations(sorted(points),2):
        if (a-1)//width == (b-1)//width:
            fam[b-a].append(a)
    return {h:tuple(line) for h,line in fam.items()}


def rich_roots(fam,threshold):
    trims = {}
    fans = defaultdict(set)
    for h,line in fam.items():
        used = set()
        keep = []
        for a in line:
            if a not in used:
                keep.append(a)
                used.update((a,a+h))
        trims[h] = tuple(keep)
        if len(keep) >= threshold:
            for a in keep:
                fans[a].add(h)
    return trims,dict(fans)


def route_pairs(fam,cut):
    bills = Counter()
    hits = [0,0,0]
    for h,line in fam.items():
        if h < cut or len(line) < 3:
            continue
        for a,b in combinations(line,2):
            step = b-a
            if step >= cut:
                bills[h,a,b] += 1
                hits[0] += 1
            elif len(fam[step]) >= 3:
                bills[step,a,a+h] += 1
                hits[1] += 1
            else:
                hits[2] += 1
    return dict(bills),tuple(hits)


def wings(fam,cut,order):
    found = {}
    rejected = 0
    for h,line in fam.items():
        if len(line)>=2*order and line[-order]-line[order-1]>=cut:
            found[h] = (line[:order],line[-order:])
        else:
            rejected += sum(b-a>=cut for a,b in combinations(line,2))
    return found,rejected


def wire(data):
    seq = sorted(data)
    return sum((2*i+1-len(seq))*v for i,v in enumerate(seq))


def row_stats(h,line,span,eps):
    vals = sorted(a+b+h for a,b in combinations(line,2))
    size = len(vals)
    if not size:
        return Fraction(0),Fraction(0)
    spread = Fraction(2*wire(vals),size*span)
    far = sum((t-s)*eps.denominator >= span*eps.numerator for s,t in combinations(vals,2))
    return spread,Fraction(2*far,size)


def global_bands(fam,span,count):
    byrow = {}
    stock = Counter()
    for h,line in fam.items():
        ls = [a+b+h for a,b in combinations(line,2)]
        if not ls:
            continue
        grid = defaultdict(list)
        for t in ls:
            grid[min(count-1,t*count//span)].append(t)
        byrow[h] = grid
        for i,j in combinations(sorted(grid),2):
            if j-i >= 2:
                stock[i,j] += Fraction(2*len(grid[i])*len(grid[j]),len(ls))
    if not stock:
        return (),Fraction(0),0,()
    win = max(sorted(stock),key=stock.get)
    used = set()
    out = []
    total = 0
    for h,g in sorted(byrow.items()):
        for a,b in zip(sorted(g.get(win[0],())),sorted(g.get(win[1],()))):
            total += 1
            if a not in used and b not in used:
                used.update((a,b))
                out.append((h,a,b))
    return win,stock[win],total,tuple(out)


def exact_front(limit,num,den):
    # Scan every integer and include/omit, without fixing the first point.
    # score numerator & denominator are carried separately, not packed into ranks.
    old = [(0,0,0,0,64,1)]
    scores = []
    visits = 0
    for j in range(1,limit+1):
        new = []
        top,piv,wit = 0,1,0
        bit = 1 << j
        for m,once,twice,k,u,v in old:
            for take in (0,1):
                nk = k+take
                square = nk*nk
                if j >= 8 and square*den < num*j:
                    continue
                n,o,t = m,once,twice
                if take:
                    n |= bit
                    extra = n << j
                    if extra & twice:
                        continue
                    o,t = once|extra,twice|(once&extra)
                a,b = u,v
                if j >= 8 and square*v < u*j:
                    a,b = square,j
                new.append((n,o,t,nk,a,b))
                if a*piv > top*b:
                    top,piv,wit = a,b,n
        old = new
        visits += len(old)
        if j >= 8:
            scores.append((Fraction(top,piv),wit))
        if not old:
            break
    return scores,visits
# END PRODUCTION


def test_quick(f):
    A = {1,2,3,4,7,8,11,16}
    zz = f["sum_table"](A)
    oracle = defaultdict(list)
    for a in sorted(A):
        for b in sorted(A):
            if b >= a:
                oracle[a+b].append((a,b))
    need(zz == dict(oracle),"sum table")
    for H in ({(0,1),(1,2),(2,3),(0,3)}, {(0,1),(0,2),(1,2)}):
        digits,Y = f["free_model"](4,H)
        need(digits == (1,5,25,125),"digits")
        need(Y == {0,1,5,25,125}|{5**a+5**b for a,b in H},"model support")
        want = {(digits[i],digits[j]) for i,j in H}
        need(f["local_link"](Y,0)==want,"generator link exact")
    need(f["local_link"]({1,3,5},3)=={(-2,2)},"folded zero fourth corner")
    blocks = f["raw_rows"](A,8)
    ref = {h:tuple(v for v in sorted(A) if v+h in A and (v-1)//8==(v+h-1)//8) for h in range(1,8)}
    need(blocks == {h:v for h,v in ref.items() if v},"short rows")
    fam = {1:(1,2,3,7),3:(1,4,15),10:(1,22)}
    trim,stars = f["rich_roots"](fam,3)
    need(trim=={1:(1,3,7),3:(1,15),10:(1,22)} and stars=={1:{1},3:{1},7:{1}},"root trimming threshold")
    # Construct independent direct and transposed bills from the occupied four points.
    line_cases = [({2,3,8,9,19,20},32,4), ({1,2,6,7,18,19},24,5),
                  ({1,2,3,6,7,8},12,4), ({1,2,4,7,8,10},16,5)]
    # Three parallel long disjoint dominoes, two close starts with or without a third dual start.
    line_cases.extend([({1,2,11,12,25,35},40,6),({1,2,11,12,25,35,51,52},60,6)])
    total = [0,0,0]
    for pts,w,d in line_cases:
        rows = f["raw_rows"](pts,w)
        got,stat = f["route_pairs"](rows,d)
        want,ww = test_route_oracle(pts,w,d,rows)
        need((got,stat)==(want,ww),"routed origins or tallies")
        total = [r+s for r,s in zip(total,stat)]
    need(min(total)>0,"fixture has wide/flip/defect")
    lanes = {1:(2,4,10,12),2:(1,3,4,8),3:(1,5,7),4:(3,4)}
    good,exc = f["wings"](lanes,6,2)
    need(good=={1:((2,4),(10,12))} and exc==2,"two wings and rejected long pairs")
    need(f["wire"]([8,1,5,-2,7])==sum(abs(a-b) for a,b in combinations([8,1,5,-2,7],2)),"wire kernel")
    for h,rr,z,cut in [(2,(3,5,12,20),42,Fraction(1,6)),(3,(4,14,44),100,Fraction(2,5)),(1,(3,),10,Fraction(1,4))]:
        w,far = f["row_stats"](h,rr,z,cut)
        tags = [a+b+h for a,b in combinations(rr,2)]
        dif = [abs(s-t) for s,t in combinations(tags,2)]
        need(w==Fraction(2*sum(dif),max(1,len(tags))*z),"row linear dispersion")
        need(far==Fraction(2*sum(Fraction(i,z)>=cut for i in dif),max(1,len(tags))),"row large-gap mass")
    Z = {2+a+b for a in (0,1,4) for b in (0,20,70)}
    zrows = f["raw_rows"](Z,100)
    bb = f["global_bands"](zrows,2*max(Z),12)
    need(bb==test_band_oracle(zrows,2*max(Z),12),"band fees and disjoint extraction")
    need(bb[1]>0 and len(bb[3])>0,"nonempty gap slice")
    for limit,p,q in [(10,3,1),(12,5,2),(11,4,1)]:
        got,nn = f["exact_front"](limit,p,q)
        expect,visits = test_brute_prefix(limit,Fraction(p,q))
        need([v for v,unused in got]==expect and nn==visits,"prefix exact projector")
        for j,(v,m) in enumerate(got,8):
            need(not v or test_mask_value(m,j)==v,"prefix witness")
    return tuple(total)


def test_route_oracle(A,w,cut,rows):
    base = Counter()
    counts = [0,0,0]
    for h in range(cut,w):
        roots = sorted(a for a in A if a+h in A and (a-1)//w==(a+h-1)//w)
        if len(roots)<3:
            continue
        for a in roots:
            for b in roots:
                if a>=b:
                    continue
                e = b-a
                if e>=cut:
                    counts[0] += 1
                    base[(h,a,b)] += 1
                else:
                    dual = {v for v in A if v+e in A and (v-1)//w==(v+e-1)//w}
                    need({a,a+h}<=dual,"same block after flipping")
                    if dual!={a,a+h}:
                        counts[1] += 1
                        base[(e,a,a+h)] += 1
                    else:
                        counts[2] += 1
    return dict(base),tuple(counts)


def test_mask_value(m,j):
    vals = [v for v in range(1,j+1) if m>>v&1]
    sums = Counter(a+b for a,b in combinations_with_replacement(vals,2))
    need(max(sums.values(),default=0)<=2,"witness third original representation")
    k = 0
    seq = []
    for v in range(1,j+1):
        k += int(v in vals)
        if v>=8:
            seq.append(Fraction(k*k,v))
    return min(seq)


@lru_cache(None)
def test_brute_prefix(limit,low):
    out = []
    total = 0
    for j in range(1,limit+1):
        top = Fraction(0)
        for mask in range(1<<j):
            vals = [a+1 for a in range(j) if mask>>a&1]
            counts = Counter(a+b for a,b in combinations_with_replacement(vals,2))
            if max(counts.values(),default=0)>2:
                continue
            v = min((Fraction(sum(a<=t for a in vals)**2,t) for t in range(8,j+1)),default=Fraction(64))
            if v>=low:
                total += 1
                top = max(top,v)
        if j>=8:
            out.append(top)
            if not top:
                break
    return out,total


def test_band_oracle(fam,span,n):
    by = {h:sorted(a+b+h for a,b in combinations(row,2)) for h,row in fam.items()}
    most,win,books = Fraction(0),(),[]
    for i in range(n):
        for j in range(i+2,n):
            score = Fraction(0)
            pack = []
            for h,z in sorted(by.items()):
                if not z:
                    continue
                lo = [s for s in z if i*span<=s*n and (i+1==n or s*n<(i+1)*span)]
                hi = [s for s in z if j*span<=s*n and (j+1==n or s*n<(j+1)*span)]
                score += Fraction(2*len(lo)*len(hi),len(z))
                pack.extend((h,a,b) for a,b in zip(lo,hi))
            if score>most:
                most,win,books = score,(i,j),pack
    marked = []
    for h,a,b in books:
        if all(a not in (u,v) and b not in (u,v) for g,u,v in marked):
            marked.append((h,a,b))
    return win,most,len(books),tuple(marked)


def test_graph_models():
    edges = list(combinations(range(6),2))
    legal = 0
    for m in range(1<<len(edges)):
        G = {e for k,e in enumerate(edges) if m>>k&1}
        v,S = free_model(6,G)
        triangles = sum((a,b) in G and (a,c) in G and (b,c) in G for a,b,c in combinations(range(6),3))
        need(local_link(S,0)=={(v[i],v[j]) for i,j in G},"entire link plus isolated codes")
        need((max(map(len,sum_table(S).values()))<=2)==(not triangles),"graph spectrum iff")
        legal += not triangles
    return legal


def test_arithmetic():
    hit = [0]*8
    for mask in range(1<<13):
        A = {a for a in range(1,14) if mask>>(a-1)&1}
        reps = sum_table(A)
        if any(len(row)>2 for row in reps.values()):
            continue
        hit[0] += 1
        D4,D3 = 0,0
        for row in reps.values():
            if len(row)==2:
                if any(a==b for a,b in row):
                    D3 += 1
                else:
                    D4 += 1
        edges = 0
        for x in A:
            graph = local_link(A,x)
            edges += len(graph)
            for i,j,k in combinations(sorted(a-x for a in A if a!=x),3):
                need(not {(i,j),(i,k),(j,k)}<=graph,"three original pairs triangle")
        need(edges==4*D4+D3,"global folded-link edge count")
        for width in (4,7,13):
            fam = raw_rows(A,width)
            hit[1] += 1
            energy = sum(len(z)**2 for z in fam.values())
            need(2*energy<=3*len(A)**2,"short direction energy")
            for cut in (2,3):
                bills,(direct,flip,loss) = route_pairs(fam,cut)
                need(loss<cut and max(bills.values(),default=0)<=2,"two-to-one flip and q=2 loss")
                need(all(u in fam[h] and v in fam[h] and len(fam[h])>=3 and v-u>=cut for h,u,v in bills),"valid target bills")
                need(sum(bills.values())==direct+flip,"complete accounting")
                W = sum(row_stats(h,row,26,Fraction(1,10))[0] for h,row in fam.items())
                need(W*24*13>=cut*(direct+flip),"finite density-to-dispersion bridge")
                hit[2] += direct
                hit[3] += flip
                hit[4] += loss
                for ord2 in (2,3):
                    wide,exc = wings(fam,cut,ord2)
                    need(exc<=2*(ord2-1)*sum(map(len,fam.values())),"outlier budget")
                    for h,(lo,hi) in wide.items():
                        need(len(lo)==len(hi)==ord2 and not set(lo)&set(hi) and min(hi)-max(lo)>=cut,"true separated starts")
            used = Counter()
            for h,line in fam.items():
                tags = [a+b+h for a,b in combinations(line,2)]
                need(len(tags)==len(set(tags)),"same-row label injection")
                used.update(tags)
                q = len(line)
                if q>=3:
                    W,F = row_stats(h,line,26,Fraction(1,10))
                    need(W*26*2*q >= (q-2)*wire(line),"conditional mean spread")
                    need(W <= F+Fraction(len(tags),10),"separated suffix estimate")
                    hit[5] += 1
                    if q>=4:
                        U,unused = row_stats(h,line[:-1],26,Fraction(1,10))
                        need(U<=W,"metric dispersion monotone")
            need(max(used.values(),default=0)<=2,"global label incidence")
            iso,hubs = rich_roots(fam,2)
            for h,line in fam.items():
                al,chosen = set(iso[h]),len(iso[h])
                need(chosen>=len(line)-1 and not al&{v+h for v in al},"matched dominoes")
                need(all(len(v)==1 for v in sum_table(al).values()),"lower endpoints one Sidon color after one hole")
                for a,b in combinations(iso[h],2):
                    need(sorted(reps[a+b+h])==sorted([tuple(sorted((a,b+h))),tuple(sorted((a+h,b)))]),"crown partner")
            for x,D in hubs.items():
                H = local_link(A,x)
                deg = Counter(a for e in H for a in e)
                need(all(deg[h]>=len(iso[h])-1 for h in D),"many simultaneous hub degrees")
                miss = [(h,k) for h,k in combinations(sorted(D),2) if x+h+k not in A]
                need(4*len(miss)>=len(D)*(len(D)-2),"Mantel projected holes")
                need(2*len({x+h+k for h,k in miss})>=len(miss),"hole multiplicity")
                hit[6] += len(D)
    Z = {2+a+b for a in (0,1,4) for b in (0,20,70)}
    F = raw_rows(Z,100)
    _,p = route_pairs(F,6)
    need(max(map(len,sum_table(Z).values()))==2 and p[1]>0,"genuine flipped positive control")
    win,val,tot,matching = global_bands(F,2*max(Z),12)
    need(3*len(matching)>=tot and 2*tot>=val and len({s for h,a,b in matching for s in (a,b)})==2*len(matching),"disjoint label matching")
    hit[7] = len(matching)
    # Two real separated rectangles: each active row has exactly one tag and zero dispersion.
    S = {1,2,5,6,101,108,121,128}
    weak = raw_rows(S,256)
    need(max(map(len,sum_table(S).values()))==2 and all(len(r)<=2 for r in weak.values()),"separated rectangles control")
    need(all(row_stats(h,r,256,Fraction(1,2))==(0,0) for h,r in weak.items()),"variance zero boundary")
    return tuple(hit)


MUT = {
    "sum_table": (
        ("combinations_with_replacement(sorted(points),2)","combinations(sorted(points),2)"),
        ("result[a+b].append((a,b))","result[a+b].append((b,a))")),
    "local_link": (
        ("u-x for u in points if u != x","u-x for u in points if u > x"),
        ("if x+h+k in points","if x+h-k in points")),
    "free_model": (
        ("digits = [5**i","digits = [7**i"),
        ("words = {0,*digits}","words = {*digits}")),
    "raw_rows": (
        ("if (a-1)//width == (b-1)//width","if a//width == b//width"),
        ("fam[b-a].append(a)","fam[b-a].append(b)")),
    "rich_roots": (
        ("used.update((a,a+h))","used.update((a,))"),
        ("len(keep) >= threshold","len(keep) > threshold")),
    "route_pairs": (
        ("if h < cut or len(line) < 3","if h < cut or len(line) < 4"),
        ("bills[step,a,a+h] += 1","bills[step,a,b] += 1"),
        ("hits[2] += 1","hits[2] += 2")),
    "wings": (
        ("line[-order]-line[order-1]>=cut","line[-order]-line[order-1]>cut"),
        ("rejected += sum(b-a>=cut","rejected += sum(b-a>cut")),
    "wire": (
        ("seq = sorted(data)","seq = list(data)"),
        ("(2*i+1-len(seq))*v","(2*i-len(seq))*v")),
    "row_stats": (
        ("Fraction(2*wire(vals),size*span)","Fraction(wire(vals),size*span)"),
        (">= span*eps.numerator","> span*eps.numerator")),
    "global_bands": (
        ("if j-i >= 2:","if j-i == 1:"),
        ("2*len(grid[i])*len(grid[j])","len(grid[i])*len(grid[j])"),
        ("out.append((h,a,b))","out.append((h,b,a))")),
    "exact_front": (
        ("if extra & twice:","if extra & once:"),
        ("if j >= 8 and square*v < u*j:","if j >= 8 and square*v > u*j:"),
        ("if j >= 8 and square*den < num*j:","if j >= 8 and square*den <= num*j:"),
        ("o,t = once|extra,twice|(once&extra)","o,t = once|extra,twice")),
}


def test_mutations(src):
    src = src.split("# BEGIN PRODUCTION\n",1)[1].split("# END PRODUCTION\n",1)[0]
    tree = ast.parse(src)
    defns = {n.name:ast.get_source_segment(src,n) for n in tree.body if isinstance(n,ast.FunctionDef)}
    need(defns.keys()==MUT.keys(),"AST production inventory")
    kills = 0
    baseline = test_quick(globals())
    for name,spec in MUT.items():
        need(len({a for a,b in spec})==len(spec)>=2,"independent anchor count")
        for old,new in spec:
            need(old!=new and src.count(old)==1 and defns[name].count(old)==1,"unique scoped " + name)
            ns = dict(globals(),CheckError=CheckError)
            exec(compile(src.replace(old,new),"<mutant>","exec"),ns)
            try:
                test_quick(ns)
            except CheckError:
                kills += 1
            else:
                raise CheckError("survived: "+name+" "+old)
    need(test_quick(globals())==baseline,"unchanged production after mutations")
    return len(defns),kills


def test_style(data):
    need(not data.startswith(bytes((239,187,191))) and b"\r" not in data and data.endswith(b"\n"),"UTF-8/LF")
    src = data.decode("utf-8")
    need(max(map(len,data.splitlines()))<=240,"line byte limit")
    tree = ast.parse(src,feature_version=(3,9))
    for n in ast.walk(tree):
        need(not isinstance(n,ast.Assert) and type(n).__name__!="Match","assert/match")
        need(not isinstance(n,ast.Constant) or type(n.value).__name__!="float","floating literal")
        need(not isinstance(n,ast.Attribute) or n.attr!="bit_count","post-3.9 API")
        if isinstance(n,ast.BinOp):
            need(not isinstance(n.op,ast.Div),"true division")
            need(not (isinstance(n.op,ast.Pow) and isinstance(n.right,ast.UnaryOp) and isinstance(n.right.op,ast.USub)),"negative power")
    return src


def test_deep_prefix():
    result,visits = exact_front(460,141,50)
    need(len(result)==453 and result[-1]==(0,0),"first impossible cutoff")
    rows = []
    for j,(v,m) in enumerate(result[:-1],8):
        need(test_mask_value(m,j)==v,"functional witness at every j")
        if rows and rows[-1][2:]==(v.numerator,v.denominator):
            rows[-1] = (rows[-1][0],j,v.numerator,v.denominator)
        else:
            rows.append((j,j,v.numerator,v.denominator))
    encoded = "".join("%d %d %d/%d\n"%row for row in rows).encode("ascii")
    sha = hashlib.sha256(encoded).hexdigest()
    need(sha=="1affef43664fa7359350a9a2574eb0c2fd1aa618b45b96248fff942b59a9f745","independent complete plateau map")
    return visits,sha


INPUTS = {
    "context_e158_l459.md":"52085c929ff486f9bcd7d2cc8db15acf1f0a6dfe1ef1d1a9a77218cca565132d",
    "Python 3.9 cross-platform hygiene":"5a3ce4d6b8500245be19f5952bc9f18096cf4b565f3b1deeee11d51700801641",
    "e158_nondeg-open_problems_track-erdos158-stage.md":"05cf60b5006aeec10e591543bc48d54455bfbbefc3528305e886395075df249e",
    "verify_erdos158_b22_nondegenerate_and_slope.py":"7e8f832669d4f6ca7261f48f5a66602d2b648da84449799845196cb6c9fe1834",
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    if "--inputs" in args:
        i = args.index("--inputs")
        folder = Path(args[i+1])
        for fn,sha in sorted(INPUTS.items()):
            need(hashlib.sha256(folder.joinpath(fn).read_bytes()).hexdigest()==sha,"input hash "+fn)
        del args[i:i+2]
    need(args in ([],["--quick"]),"usage: [--quick] [--inputs FOLDER]")
    src = test_style(Path(__file__).read_bytes())
    other = Path(__file__).with_name("engine_e158_l459.py")
    if other.is_file():
        test_style(other.read_bytes())
    n,k = test_mutations(src)
    print("production=%d mutations=%d/%d" % (n,k,k))
    print("arithmetic=%s" % (test_arithmetic(),))
    print("graph_models=32768 triangle_free=%d" % test_graph_models())
    if not args:
        z,sha = test_deep_prefix()
        print("unnormalized_frontier_states=%d table_sha256=%s" % (z,sha))
    print("PASS")


if __name__ == "__main__":
    main()
