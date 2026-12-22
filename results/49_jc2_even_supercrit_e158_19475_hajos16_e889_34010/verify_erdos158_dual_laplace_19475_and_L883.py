"""Integer slots, displacement hypergraph, separated rich bands, and exact small-frontier oracle."""
import argparse
import ast
import hashlib
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path


class CheckError(RuntimeError):
    pass


# Every mathematical production function, including the independent general prefix search.
def hyperedges(low):
    table = {}
    for i,x in enumerate(low):
        for y in low[i:]:
            table.setdefault(x+y, []).append((x,y))
    return {s:frozenset(z for pair in reps for z in pair) for s,reps in table.items() if len(reps)==2}


def overlap_cap(low, picked):
    return all(len(picked.intersection(q))<=2 for q in hyperedges(low).values())


def support_bill(low, high):
    sums = Counter(x+y for x in low for y in high)
    diffs = Counter(y-x for x in low for y in high)
    cp = sum((n-1)*(n-2)//2 for n in sums.values())
    cm = sum((n-1)*(n-2)//2 for n in diffs.values())
    return len(sums),len(diffs),cp,cm


def diagonal_bands(p, k, tags):
    axis = tuple(2*p*i+(i*i)%p for i in range(p))
    radix = 4*p*p+1
    width = 20*p**4
    bands = []
    side = p//k
    for j in range(k):
        part = axis[j*side:(j+1)*side]
        bands.append(tuple(tags[j]*width+x+radix*y for y in part for x in part))
    return tuple(bands)


def paired_labels(axis, radix, offset):
    q = len(axis)//4
    first = tuple(combinations(axis[:q],2))
    last = tuple(combinations(axis[-q:],2)) if q else ()
    out = []
    for i,j in combinations(axis,2):
        for (a,b),(c,d) in zip(first,last):
            origin = 2*offset+i+j
            out.append((j-i,origin+radix*(a+b),origin+radix*(c+d)))
    return out


def dyadic_twins(p):
    original = diagonal_bands(p,1,(0,))[0]
    low = [10*p**4+x for x in original]
    high = [30*p**4+x for x in original]
    e1 = 3+(2*max(low)).bit_length()
    e2 = max(e1,4)+(2*max(high)).bit_length()
    return tuple(x+Fraction(x,1<<e1) for x in low),tuple(y+Fraction(y,1<<e2) for y in high)


def score(points, limit):
    if len(points)!=len(set(points)) or any(x<1 or x>limit for x in points):
        return None
    sums = Counter(x+y for x,y in combinations_with_replacement(points,2))
    if max(sums.values(),default=0)>2:
        return None
    return min(Fraction(sum(x<=j for x in points)**2,j) for j in range(8,limit+1))


def frontier(limit, cutoff):
    # Binary include/exclude. No normalization, no jump tree and no encoded objective values.
    best = [Fraction(0) for _ in range(limit+1)]
    states = [(1,(),{},None)]
    while states:
        pos,pts,used,saved = states.pop()
        if pos>limit:
            continue
        new = (pos+pos,) + tuple(pos+x for x in pts)
        for take in (False,True):
            if take and any(used.get(s,0)>=2 for s in new):
                continue
            nxt = pts+(pos,) if take else pts
            mark = saved
            if pos>=8:
                now = Fraction(len(nxt)**2,pos)
                mark = now if saved is None else min(saved,now)
                if mark<cutoff:
                    continue
                best[pos] = max(best[pos],mark)
            freq = used
            if take:
                freq = used.copy()
                for s in new:
                    freq[s] = freq.get(s,0)+1
            states.append((pos+1,nxt,freq,mark))
    return tuple(best[8:])


def spectral_gap(u, x, y):
    # Rational certificate: radii x^2,y^2; geometric-mean test rate x*y.
    gamma = x*y
    a,b = x*x,y*y
    rho = max(Fraction(0),7-18*Fraction(1,u))
    left = Fraction(2*gamma,(a+gamma)*(b+gamma))*u*u
    right = Fraction(3,2*gamma)*(2-rho*rho)+Fraction(6,a+b)
    return left,right


def weighted_slices(pts, first, second):
    tab = Counter()
    sym = Counter()
    for i,x in enumerate(pts):
        for j,y in enumerate(pts):
            tab[x+y] += first[i]*second[j]
            sym[x+y] += (first[i]*second[j]+first[j]*second[i])**2
    energy = sum(v*v for v in tab.values())
    return energy,sum(sym.values()),tuple(sorted(tab.items()))


def gap_grid(p):
    r=2*p
    return tuple((r*r*i+i*i%p) + r*(r*r*j+j*j%p) for j in range(p) for i in range(p))


def lift_ruler(mod, residues):
    return tuple(sorted(x+side*mod for x in residues for side in (0,1)))

def joint_gap(u, radii, masses, rates):
    # a=9,b=49. Every rate lower-bounds 1/sqrt((a+g)(b+g)); masses nonnegative.
    gain = 2*sum(v*w for v,w in zip(masses,rates))
    cost = sum(v*w*Fraction(1,g+h) for g,v in zip(radii,masses) for h,w in zip(radii,masses))
    loss = 9*Fraction(1,u)-3
    rho = max(Fraction(0),1-Fraction(121,100)*loss)
    return gain-cost, u*u*(gain-cost)-Fraction(2-rho*rho,14)-Fraction(3,29)
# END MATHEMATICS


def need(ok, msg):
    if not ok:
        raise CheckError(msg)


def fixture(a, name):
    if name in ("hyperedges","overlap_cap"):
        for bb in ((0,1,2,5,6),(0,1,2),(1,2,4,7),(3,5,9,11),(0,1,4,5,9)):
            tab = Counter(x+y for x,y in combinations_with_replacement(bb,2))
            h = a["hyperedges"](bb)
            want = {s:frozenset(x for x in bb if s-x in bb) for s in tab if tab[s]==2}
            need(h==want,"real low sum endpoints")
            for mask in range(1<<len(bb)):
                e = {x for i,x in enumerate(bb) if (mask>>i)&1}
                cross = Counter(x+y for x,y in product(bb,e))
                need(a["overlap_cap"](bb,e)==(max(cross.values(),default=0)<=2),"physical shifted side")
    if name=="support_bill":
        for first,second in (((0,2,5),(29,31,34)),((1,3,5),(8,10,12)),((2,3,6,9),(22,23,24,29,30)),((4,),())):
            ans = a[name](first,second)
            aa,bb = [u+v for u,v in product(first,second)],[v-u for u,v in product(first,second)]
            want = tuple(len(set(z)) for z in (aa,bb)) + tuple(
                sum(len(tuple(combinations(range(1,z.count(t)),2))) for t in set(z)) for z in (aa,bb))
            need(ans==want,"support / excess independent histograms")
    if name=="diagonal_bands":
        for p,k,tag in ((5,1,(0,)),(11,3,(1,2,8))):
            result=a[name](p,k,tag)
            for j,band in enumerate(result):
                h=p//k
                xs=tuple(x for x in range(2*p*p) if (x%(2*p))==((x//(2*p))**2)%p)
                target=[20*tag[j]*p**4+(4*p*p+1)*xs[b]+xs[c] for b in range(h*j,h*(j+1)) for c in range(h*j,h*(j+1))]
                need(list(band)==target,"independent digit reconstruction")
    if name=="paired_labels":
        for axis in ((0,1,7,10,20,23,34,45,68),(3,12,22)):
            R,o=200,17
            actual=a[name](axis,R,o)
            truth=[]
            n=len(axis)
            for i,j in combinations(range(n),2):
                for u,v in combinations(range(n//4),2):
                    x,y=n-n//4+u,n-n//4+v
                    lo=(o+axis[i]+R*axis[u])+(o+axis[j]+R*axis[v])
                    hi=(o+axis[i]+R*axis[x])+(o+axis[j]+R*axis[y])
                    truth.append((axis[j]-axis[i],lo,hi))
            need(truth==actual,"direct endpoints, direction and displacement")
    if name=="dyadic_twins":
        lo,hi=a[name](3)
        # Direct check of e158dy first-layer bit spacing, not an arbitrary monotonic dyadic perturbation.
        for raw,scaled,m,prev in (([810+u+37*v for v in (0,7,13) for u in (0,7,13)],lo,1,0),
                                  ([2430+u+37*v for v in (0,7,13) for u in (0,7,13)],hi,2,15)):
            e=max(prev,m+2)+(2*max(raw)).bit_length()
            need(tuple(Fraction(z*((1<<e)+1),1<<e) for z in raw)==scaled,"dyadic source layer")
    if name=="score":
        for a0,L,expect in (((1,2,4,5,6),8,Fraction(25,8)),((1,2,3,4,5),8,None),((1,3,7,8,13),14,Fraction(4*4,12)),((1,1),8,None)):
            need(a[name](a0,L)==expect,"all nested prefixes and diagonal sums")
    if name=="frontier":
        for L,q in ((11,Fraction(3)),(13,Fraction(4)),(9,Fraction(1))):
            exact=[Fraction(0) for _ in range(L-7)]
            for mask in range(1<<L):
                pts=tuple(i+1 for i in range(L) if mask&(1<<i))
                if max(Counter(x+y for x,y in combinations_with_replacement(pts,2)).values(),default=0)>2:
                    continue
                for j in range(8,L+1):
                    ptsj=tuple(z for z in pts if z<=j)
                    v=score(ptsj,j)
                    if v>=q:
                        exact[j-8]=max(exact[j-8],v)
            need(a[name](L,q)==tuple(exact),"unfixed first point exhaustive oracle")

    if name=="spectral_gap":
        for u,x,y in ((Fraction(239,80),3,7),(Fraction(3),1,2),(Fraction(2),2,3)):
            l,r=a[name](u,x,y)
            eta=9*Fraction(u.denominator,u.numerator)-3
            root=max(0,1-2*eta)
            v,t=x*y,x*x+y*y
            need(l*(x*x+v)*(y*y+v)==2*v*u*u and (r*t-6)*2*v==3*t*(2-root*root),"mixed-radius inequality")
    if name=="weighted_slices":
        pts=(1,2,4,5); w=(1,4,3,2); v=(9,8,6,7)
        en,ub,rows=a[name](pts,w,v)
        lookup=dict(zip(pts,zip(w,v)))
        expected={}
        for h in range(2,11):
            subset=[(x,h-x) for x in pts if h-x in pts]
            if subset:
                expected[h]=sum(lookup[x][0]*lookup[y][1] for x,y in subset)
        need(dict(rows)==expected and en==sum(f*f for f in expected.values()),"true ordered weighted coefficients")
        dot=sum(b*c for b,c in zip(w,v))
        need(ub==2*sum(b*b for b in w)*sum(c*c for c in v)+2*dot*dot,"symmetrised energy")
    if name=="gap_grid":
        actual=a[name](5)
        ref=[]
        for j in range(5):
            for i in range(5):
                digits=(i*i%5,j*j%5,i,j)
                ref.append(sum(x*10**k for k,x in enumerate(digits)))
        need(list(actual)==ref,"digit permutation, each point")
    if name=="lift_ruler":
        for m,s in ((7,(0,1,3)),(13,(0,1,3,9)),(21,(0,1,4,14,16))):
            low=a[name](m,s)
            need(len(low)==2*len(s) and set(low)=={x for x in range(2*m) if x%m in s},"two physical lifts")
            need(set(range(1,m+1))<={y-x for x,y in combinations(low,2)},"true integer low differences")

    if name=="joint_gap":
        for u,gg,ww,rr in ((Fraction(140,47),(12,38),(Fraction(37,100),Fraction(63,100)),(Fraction(27939,10**6),Fraction(15638,10**6))),
                              (Fraction(299,100),(21,),(Fraction(1),),(Fraction(1,46),))):
            z,gap=a[name](u,gg,ww,rr)
            # Test complete Gram expansion, including its two distinct off-diagonal ordered entries.
            norms=sum(Fraction(v*v,2*g) for v,g in zip(ww,gg))
            cross=sum(Fraction(2*ww[i]*ww[j],gg[i]+gg[j]) for i,j in combinations(range(len(gg)),2))
            need(z+norms+cross==2*sum(ww[i]*rr[i] for i in range(len(ww))),"mixed projection Gram")
            loss=Fraction(9,u)-3
            r0=1-Fraction(121,100)*loss
            need(14*(u*u*z-gap-Fraction(3,29))==2-r0*r0,"quadratic joint stability")


MUTS = {
 "joint_gap": [("Fraction(1,g+h)","Fraction(1,2*g)"),("Fraction(121,100)*loss","loss")],
 "spectral_gap": [("Fraction(3,2*gamma)*(2-rho*rho)","Fraction(3,2*gamma)*(2-rho)"),("Fraction(6,a+b)","Fraction(6,a+gamma)")],
 "weighted_slices": [("tab[x+y] += first[i]*second[j]","tab[x+y] += first[j]*second[j]"),("+first[j]*second[i])**2","-first[j]*second[i])**2")],
 "gap_grid": [("r*r*i+i*i%p","r*r*i+i%p"),("r*(r*r*j+j*j%p)","r*(r*j+j*j%p)")],
 "lift_ruler": [("x+side*mod","x+side*(mod-1)"),("for side in (0,1)","for side in (0,2)")],
 "hyperedges": [("in low[i:]", "in low[i+1:]"),("if len(reps)==2","if len(reps)>=1")],
 "overlap_cap": [("picked.intersection(q)","picked.union(q)"),("))<=2 for q", "))<2 for q")],
 "support_bill": [("Counter(y-x for x in low", "Counter(y+x for x in low"),("(n-1)*(n-2)//2 for n in sums","(n-1)*n//2 for n in sums")],
 "diagonal_bands": [("(i*i)%p","(i+i)%p"),("axis[j*side:(j+1)*side]","axis[:(j+1)*side]")],
 "paired_labels": [("origin+radix*(a+b)","origin+radix*(a+c)"),("out.append((j-i,","out.append((i+j,")],
 "dyadic_twins": [("max(e1,4)+(2*max(high))","max(e1,4)+(2*max(low))"),("Fraction(x,1<<e1)","Fraction(x,1<<(e1+1))")],
 "score": [("combinations_with_replacement(points,2)","combinations(points,2)"),("sum(x<=j for x in points)","sum(x<j for x in points)")],
 "frontier": [("min(saved,now)","max(saved,now)"),("(pos+pos,) + tuple(pos+x","() + tuple(pos+x")]
}


def mutation_audit(src):
    math=src.split("# Every mathematical production function",1)[1].split("# END MATHEMATICS",1)[0].split("\n",1)[1]
    fn=[x for x in ast.parse(math).body if isinstance(x,ast.FunctionDef)]
    need({x.name for x in fn}==set(MUTS),"production inventory")
    killed=set()
    for f in fn:
        fixture(globals(),f.name)
        lines=math.splitlines(True)
        block="".join(lines[f.lineno-1:f.end_lineno])
        for old,new in MUTS[f.name]:
            need(block.count(old)==math.count(old)==1 and old not in killed,"unique source site")
            env=globals().copy()
            exec(compile(math.replace(old,new),"<semantic mutation>","exec"),env)
            try:
                fixture(env,f.name)
            except CheckError:
                killed.add(old)
                continue
            raise CheckError("escaped "+f.name+" "+old)
    return len(fn),len(killed)


def exhaustion():
    # Small arbitrary (not just Cartesian) integer sets and exact single-displacement converse.
    checked=0
    edge_types=Counter()
    for mask in range(1<<8):
        low=tuple(i for i in range(8) if (mask>>i)&1)
        base=Counter(x+y for x,y in combinations_with_replacement(low,2))
        if max(base.values(),default=0)>2:
            continue
        q=hyperedges(low)
        edge_types.update(map(len,q.values()))
        for em in range(1<<len(low)):
            e={x for i,x in enumerate(low) if (em>>i)&1}
            joined=low+tuple(41+x for x in sorted(e))
            allr=Counter(x+y for x,y in combinations_with_replacement(joined,2))
            need((max(allr.values(),default=0)<=2)==overlap_cap(low,e),"arbitrary base sharp converse")
            h=tuple(sorted(41+x for x in e))
            p,m,cp,cm=support_bill(low,h)
            need(m-p==cm-cp,"full support correction")
            if max(allr.values(),default=0)<=2:
                need(not cp and m>=p,"integral projection bound")
            checked+=1
    return checked,tuple(sorted(edge_types.items()))


def constructions():
    groups=diagonal_bands(29,3,(1,2,4))
    # A non-product high band obtained by an irregular deterministic erasure.
    groups=groups[:2]+(tuple(z for i,z in enumerate(groups[2]) if (i*i+3*i+1)%11>=3),)
    whole=tuple(sorted(z for g in groups for z in g))
    sums=Counter(x+y for x,y in combinations_with_replacement(whole,2))
    need(max(sums.values())==2,"all actual integer slots")
    need(all(sums[2*x]==1 for x in whole),"no nontrivial AP")
    counts=[]
    for j in range(1,len(groups)):
        old=tuple(z for low in groups[:j] for z in low)
        b=groups[j]
        p,m,cp,cm=support_bill(old,b)
        need(p==m==len(old)*len(b) and not (cp or cm),"all previous bands vs. this high band")
        need(all(sums[u+v]==1 for u,v in product(old,b)),"no other channel charges mixed slot")
        counts.append(p)
    p=29
    axis=tuple((z-20*p**4) for z in groups[0][:p//3])
    labs=paired_labels(axis,4*p*p+1,20*p**4)
    need(len(labs)>0 and all(sums[l]==sums[h]==2 and h>l for d,l,h in labs),"true separated row labels")
    need(len({s for d,l,h in labs for s in (l,h)})==2*len(labs),"no repeated labels")
    a,b=dyadic_twins(11)
    real={u+v for u,v in product(a,b)}
    bins=Counter(int(u+v) for u,v in product(a,b))
    p0,m0,cp,cm=support_bill(tuple(map(int,a)),tuple(map(int,b)))
    need(len(real)==len(a)*len(b) and len(bins)==p0,"true dyadic vs. projected slots")
    need(max(bins.values())==4 and sum(n==4 for n in bins.values())==3025,"real fourfold slots")
    need(cp==9075 and m0-p0==cm-cp,"nonzero projection correction")
    return tuple(map(len,groups)),tuple(counts),len(labs),min(h-l for d,l,h in labs),cp


def further_checks():
    l,r=spectral_gap(Fraction(239,80),3,7)
    need(l-r==Fraction(315114123,3710580160000) and l>r,"signed rational barrier")
    tries=0
    for mask in range(1,1<<8):
        pts=tuple(x for x in range(8) if mask&(1<<x))
        m=Counter(x+y for x in pts for y in pts)
        if max(m.values())>4 or max(Counter(x+y for x,y in combinations_with_replacement(pts,2)).values())>2:
            continue
        for u,v in ((tuple(2**x for x in pts),tuple(3**x for x in pts)),(tuple(1-x for x in pts),tuple(3+x for x in pts))):
            en,ub,table=weighted_slices(pts,u,v)
            need(en<=ub and en==sum(y*y for x,y in table),"weighted slot inequality")
            tries+=1
    for p in (3,5,11,29):
        g=gap_grid(p)
        need(max(g)<9*p**4 and min(b-a for a,b in zip(g,g[1:]))>2*p*p,"rich layer width and spacing")
        f=Counter(u+v for u,v in combinations_with_replacement(g,2))
        need(max(f.values())==2 and all(f[2*u]==1 for u in g),"rich non-AP B2[2]")
        need(sum(k==2 for k in f.values())==(p*(p-1)//2)**2,"all physical rectangles")
    for m,s in ((7,(0,1,3)),(13,(0,1,3,9)),(21,(0,1,4,14,16)),(31,(0,1,3,8,12,18))):
        low=lift_ruler(m,s)
        need(len({(u-v)%m for u,v in product(s,s) if u!=v})==m-1,"cyclic perfect difference set")
        need(max(Counter(u+v for u,v in combinations_with_replacement(low,2)).values())==2,"actual lifted low side")
        for high in ((8*m+1,8*m+2,8*m+5),(8*m+4,9*m+4)):
            n=len(high);J=1+(max(high)-min(high))//(m+1)
            c=Counter(u+v for u,v in product(low,high))
            charge=sum(k*(k-1)//2 for k in c.values())
            need(2*J*charge>=n*n-J*n,"forced mixed collision pairs")
    u=Fraction(140,47); radii=(12,38);mass=(Fraction(37,100),Fraction(63,100));rates=(Fraction(27939,10**6),Fraction(15638,10**6))
    for g,rate in zip(radii,rates):
        need(0<rate and rate*rate*(9+g)*(49+g)<1,"downward reciprocal root certificate")
    z,gap=joint_gap(u,radii,mass,rates)
    need(z==Fraction(7170673,356250000) and gap==Fraction(606087740941,10019652888000000) and gap>0,"two projections, strict sign")
    for j,k in product(range(26),repeat=2):
        x,y=Fraction(j,9),Fraction(k,9)
        need((x-y)**2<=Fraction(121,100)*((x*x-1)**2+(y*y-1)**2),"scalar stability finite controls")
    return str(l-r),str(gap),tries


WIT=[(813, (1,2,4,5,6,10,13,18,20,29,33,41,52,55,74,75,90,112,119,136,150,165,175,202,208,212,233,263,299,306,341,358,388,401,428,460,480,510,536,554,613,618,665,699,729,770),"2116/813")]
WIT.append((846,WIT[0][1],"1058/423"))


INBOX = {
    'accel_e158_l622_train.py':(9807,'08f488c261b9919045e32376ec76519d2b88bf8ae727907aa85bc8df791464cf'),
    'brief_e158_19475.md':(5284,'aa7f1c8e0477730198298c7c94c4254d30d17ee38882f70cc6361f9f707ea767'),
    'pack_e158_19475.md':(68823,'c14ffbf2b91fad1918d2ebe2df2b91d2dc0cd32beab48b02fca9e45cd17057a0'),
    'Python 3.9 cross-platform hygiene':(6313,'5a3ce4d6b8500245be19f5952bc9f18096cf4b565f3b1deeee11d51700801641'),
    'e158_dyadic-open_problems_track-erdos158-stage.md':(22295,'6e8e111178d22a92347e2e47bfc72d3c2776e2b47c1f154726053827f66bb4e6'),
    'e158_l622-open_problems_track-erdos158-stage.md':(21015,'5490c0196746f9a5005bb7eff2363791d69eb7525e54dc8296154709e9eb2f01'),
    'verify_erdos158_exact_L622_and_star_forest.py':(15290,'7c24d284f55c758a154d5156da89bcbbb00fff4d5a649e23c7df815c18d6741d'),
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    ap=argparse.ArgumentParser()
    ap.add_argument("--frontier",nargs=2,metavar=("LIMIT","THRESHOLD"))
    ap.add_argument("--inputs",metavar="INBOX")
    ap.add_argument("--pointset",nargs=2,metavar=("LIMIT","COMMA_SEPARATED_POINTS"))
    args=ap.parse_args()
    if args.inputs:
        for name,(size,h) in INBOX.items():
            data=Path(args.inputs).joinpath(name).read_bytes()
            need(len(data)==size and hashlib.sha256(data).hexdigest()==h,"input hash: "+name)
    if args.pointset:
        n=int(args.pointset[0]);pts=tuple(map(int,args.pointset[1].split(",")))
        need(n>=8,"pointset endpoint")
        val=score(pts,n)
        need(val is not None,"illegal pointset")
        print("prefix witness:",n,len(pts),val)
        return
    if args.frontier:
        length=int(args.frontier[0]); q=Fraction(args.frontier[1])
        need(8<=length<=6000 and q>0,"invalid finite search")
        print(" ".join(str(f) if f else "-" for f in frontier(length,q)))
        return
    src=Path(__file__).read_text(encoding="utf-8",errors="strict")
    raw=Path(__file__).read_bytes()
    need(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and max(map(len,raw.splitlines()))<=240,"source hygiene")
    for node in ast.walk(ast.parse(src,feature_version=(3,9))):
        need(type(node).__name__ not in ("Div","Match","Assert"),"syntax hygiene")
        need(not (isinstance(node,ast.Constant) and isinstance(node.value,float)),"float")
        need(not (isinstance(node,ast.Attribute) and node.attr=="bit_count"),"3.10")
        need(not (isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow) and isinstance(node.right,ast.UnaryOp)),"negative exponent")
    print("general integer bases / legal and illegal overlays / edge types:",exhaustion())
    print("finite coded bands (sizes, cross slots, labels, gap, fractional correction):",constructions())
    for l,a,w in WIT:
        need(score(a,l)==Fraction(w),"physical prefix witness")
        print("prefix witness:",l,len(a),w)
    print("rational mixed gap / weighted slice tests:",further_checks())
    print("production kernels / killed semantic mutants:",*mutation_audit(src))


if __name__=="__main__":
    main()
