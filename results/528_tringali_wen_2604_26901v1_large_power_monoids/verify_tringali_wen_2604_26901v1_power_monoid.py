"""Deterministic finite controls for power-monoid rigidity; run without arguments."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def ck(test, label):
    if not test:
        raise Rejected(label)


def cyc(i,j,n):
    return (i+j)%n  # M01


def vprod(i,j):
    return i^j  # M02


def permprod(a,b):
    return tuple(a[i] for i in b)  # M03


def indices(mask,n):
    return [i for i in range(n) if (mask>>i)&1]  # M04


def bits(s):
    return sum(1<<i for i in set(s))  # M05


def maskprod(a,b,g):
    return bits(g[i][j] for i in a for j in b)  # M06


def turn3(a):
    return ((a<<1)&7)|(a>>2)  # M07


def twist3(a):
    return turn3(a) if a in (3,5,6) else a  # M08


def groupmem(a,i):
    return bool((a>>i)&1)  # M09


def trans(x,t):
    return {i+t for i in x}  # M10


def sumz(x,y):
    return {a+b for a in x for b in y}  # M11


def reflect(x,k):
    return {k-i for i in x}  # M12


def defect(e,t):
    return trans(e,t)-e  # M13


def meet(a,b):
    return bool(a&b)  # M14


def raypart(a,j):
    return min(a)+j  # M15


def hwin(j,lo,hi):
    return {v for v in range(lo,hi+1) if v==0 or v>=j}  # M16


def interval(a,b):
    return set(range(a,b+1))  # M17


def rshift(mask,t,p):
    return {(r+t)%p for r in mask}  # M18


def joint(a,b,t,p):
    return rshift(a,t,p)==a and rshift(b,t,p)==b  # M19


def onleft(n,e):
    return n < -e  # M20


def onright(n,e):
    return n > e  # M21


def inside(x,l,r):
    return l<x<r  # M22


def cross(n,t,m):
    return inside(n,t+m,-m)  # M23


def eligible(n,r,p):
    return n%p==r  # M24


def witness(f,b,t):
    return not f(b) and f(b-t)  # M25


def raycap(a,p,lo,hi):
    return {n for n in range(lo,hi+1) if n>=a and (n-a)%p==0}  # M26


def sparse(r,p,j):
    return r-p*j*j  # M27


def maskclass(x,p):
    return {i%p for i in x}  # M28


def subgroup(z,g):
    return all(g[i][j] in z for i in z for j in z)  # M29


def powershift(t,a,p):
    return {(t+i)%p for i in a}  # M30


def holepre(x,y,k):
    return k not in sumz(x,y)  # M31


def seeded(ws,res):
    return all(bool(w&res) for w in ws)  # M32


def interior(x,p,r):
    return {k for k in x if k%p==r}  # M33


def anchor(a,k):
    return k not in a  # M34


CHANGES = (
    "return (i-j)%n",
    "return i|j",
    "return tuple(b[i] for i in a)",
    "return [i for i in range(n) if (mask>>i)&2]",
    "return sum(1<<i for i in s)",
    "return bits(g[i][j] for i in a for j in a)",
    "return ((a<<2)&7)|(a>>1)",
    "return turn3(a) if a in (1,2,4) else a",
    "return bool((a>>i)&2)",
    "return {i-t for i in x}",
    "return {a-b for a in x for b in y}",
    "return {k+i for i in x}",
    "return e-trans(e,t)",
    "return a<=b",
    "return max(a)+j",
    "return {v for v in range(lo,hi+1) if v==0 or v>j}",
    "return set(range(a,b))",
    "return {(r-t)%p for r in mask}",
    "return rshift(a,t,p)==a or rshift(b,t,p)==b",
    "return n <= -e",
    "return n >= e",
    "return l<=x<r",
    "return inside(n,t-m,-m)",
    "return n%p!=r",
    "return not f(b) and f(b+t)",
    "return {n for n in range(lo,hi+1) if n<=a and (n-a)%p==0}",
    "return r+p*j*j",
    "return {(-i)%p for i in x}",
    "return any(g[i][j] in z for i in z for j in z)",
    "return {(t-i)%p for i in a}",
    "return k in sumz(x,y)",
    "return any(bool(w&res) for w in ws)",
    "return {k for k in x if k%p!=r}",
    "return k in a",
)


def probes():
    ck(cyc(*(1,1,4))==2, "probe-01")
    ck(vprod(*(3,1))==2, "probe-02")
    ck(permprod(*((1,0,2),(0,2,1)))==(1,2,0), "probe-03")
    ck(indices(*(5,3))==[0,2], "probe-04")
    ck(bits(*([2,0,2],))==5, "probe-05")
    ck(maskprod(*([0],[1],[[0,1],[1,0]]))==2, "probe-06")
    ck(turn3(*(3,))==6, "probe-07")
    ck(twist3(*(3,))==6, "probe-08")
    ck(groupmem(*(2,1))==True, "probe-09")
    ck(trans(*({0,2},3))=={3,5}, "probe-10")
    ck(sumz(*({0,2},{1,3}))=={1,3,5}, "probe-11")
    ck(reflect(*({1,3},2))=={1,-1}, "probe-12")
    ck(defect(*({0,2},2))=={4}, "probe-13")
    ck(meet(*({2,3},{3,4}))==True, "probe-14")
    ck(raypart(*({-1,0,3},2))==1, "probe-15")
    ck(hwin(*(2,-1,3))=={0,2,3}, "probe-16")
    ck(interval(*(-1,1))=={-1,0,1}, "probe-17")
    ck(rshift(*({0,1},1,3))=={1,2}, "probe-18")
    ck(joint(*(set(),{1},1,3))==False, "probe-19")
    ck(onleft(*(-2,2))==False, "probe-20")
    ck(onright(*(2,2))==False, "probe-21")
    ck(inside(*(1,1,3))==False, "probe-22")
    ck(cross(*(-4,-6,2))==False, "probe-23")
    ck(eligible(*(-4,2,3))==True, "probe-24")
    ck(witness(*(lambda b:b==0,3,3))==True, "probe-25")
    ck(raycap(*(-2,3,-3,5))=={-2,1,4}, "probe-26")
    ck(sparse(*(1,2,3))==-17, "probe-27")
    ck(maskclass(*({1,4},3))=={1}, "probe-28")
    ck(subgroup(*({0,1},[[0,1,2],[1,2,0],[2,0,1]]))==False, "probe-29")
    ck(powershift(*(1,{0,1},4))=={1,2}, "probe-30")
    ck(holepre(*({0,2},{3},4))==True, "probe-31")
    ck(seeded(*([{0},{2}],{0,1}))==False, "probe-32")
    ck(interior(*({-1,0,2},3,2))=={-1,2}, "probe-33")
    ck(anchor(*({0,2},1))==True, "probe-34")


def cyclic(n):
    return [[cyc(i,j,n) for j in range(n)] for i in range(n)]
def klein():
    return [[vprod(i,j) for j in range(4)] for i in range(4)]
def sym():
    el=list(itertools.permutations(range(3)))
    return [[el.index(permprod(a,b)) for b in el] for a in el]
def power(g):
    n=len(g)
    elements=[indices(a,n) for a in range(1<<n)]
    return [[maskprod(a,b,g) for b in elements] for a in elements]
def aut(g):
    n=len(g);m=(1<<n)-1;tb=power(g);ids=range(1,m+1)
    us=[1<<i for i in range(n)]
    colors={x:(x in us,x==m,x==1) for x in ids}
    while True:
        k={};c={}
        for a in ids:
            sig=(colors[a],colors[tb[a][a]],tuple(sorted((colors[b],colors[tb[a][b]],colors[tb[b][a]])
                for b in ids)))
            c[a]=k.setdefault(sig,len(k))
        if len(set(c.values()))==len(set(colors.values())):colors=c;break
        colors=c
    def close(f,rev,pairs):
        pool=list(pairs)
        while pool:
            a,b=pool.pop()
            if a in f:
                if f[a]!=b:return False
                continue
            if b in rev or colors[a]!=colors[b]:return False
            f[a]=b;rev[b]=a
            for i,j in f.items():
                pool.append((tb[a][i],tb[b][j]));pool.append((tb[i][a],tb[j][b]))
        return True
    def rec(f,rev):
        if len(f)==m:
            ck(all(f[tb[a][b]]==tb[f[a]][f[b]] for a in ids for b in ids),"full-law")
            fixed=all(bool(a&1)==bool(f[a]&1) for a in ids)
            ck(fixed==all(f[a]==a for a in ids),"stabilizer")
            return 1
        best=None
        for a in ids:
            if a in f:continue
            opts=[b for b in ids if b not in rev and colors[b]==colors[a]
                and all(f[tb[a][u]]==tb[b][v] for u,v in f.items() if tb[a][u] in f)
                and all(f[tb[u][a]]==tb[v][b] for u,v in f.items() if tb[u][a] in f)]
            if best is None or len(opts)<len(best[1]):best=a,opts
            if not opts:break
        a,opts=best;count=0
        for b in opts:
            ff=f.copy();rr=rev.copy()
            if close(ff,rr,[(a,b)]):count+=rec(ff,rr)
        return count
    f={};rev={};close(f,rev,[(u,u) for u in us]+[(m,m)])
    return rec(f,rev),len(set(colors.values()))


def group_tests():
    rows=[]
    models=[("C"+str(i),cyclic(i)) for i in range(1,8)]+[("V4",klein()),("S3",sym())]
    expected=[(1,1),(1,1),(3,2),(4,2),(2,4),(1,2),(1,6),(4,6),(1,6)]
    for (name,g),(want,base) in zip(models,expected):
        n=len(g);full=(1<<n)-1;tb=power(g);ids=range(1,full+1)
        ck(all(tb[a][full]==tb[full][a]==full for a in ids),"zero")
        for a in ids:
            z=set(indices(a,n))
            ck((tb[a][a]==a)==(0 in z and subgroup(z,g)),"idempotents")
        ker,_=aut(g)
        gammas=sum(all(p[g[i][j]]==g[p[i]][p[j]] for i in range(n) for j in range(n))
                   for p in itertools.permutations(range(n)))
        ck((ker,gammas)==(want,base),"group-count")
        rows.append(name+":"+str(ker*gammas)+"/"+str(gammas))
    g=cyclic(3);tb=power(g)
    for a in range(1,8):
        ck(bits(powershift(1,set(indices(a,3)),3))==turn3(a),"doubleton-action")
    ck(sorted(twist3(a) for a in range(1,8))==list(range(1,8)),"bijective")
    ck(all(twist3(tb[a][b])==tb[twist3(a)][twist3(b)] for a in range(1,8) for b in range(1,8)),"law")
    ck(groupmem(3,0) and not groupmem(twist3(3),0),"counterexample")
    ck(all(twist3(1<<i)==1<<i for i in range(3)),"fixed-units")
    # Every potential homomorphism to C2 must already pass the absorbing-row equations.
    homs=0
    for weights in itertools.product(range(2),repeat=7):
        if all(weights[6]==(weights[a-1]+weights[6])%2 for a in range(1,8)):
            ck(not any(weights),"zero-character")
            homs+=1
    ck(homs==1,"character-count")
    return " ".join(rows)


def ray_tests():
    cnt=0
    for mask in range(1,1<<9):
        x={i-4 for i in indices(mask,9)}
        for j in range(1,10):
            a=min(x);hi=16
            h=hwin(j,0,hi-a+1);hh=hwin(j+1,0,hi-a+1)
            lo=a-1;win=interval(lo,hi)
            hx=sumz(h,x)&win;hy=sumz(hh,x)&win
            ck(hx==(x|interval(raypart(x,j),hi))&win,"truncated-ray")
            ck((hx==hy)==(a+j in x),"endpoint-equalizer")
            cnt+=1
        for k in (-3,0,3):
            e=reflect(x,k);c=interval(-8,8)-e
            ck((0 in c)==anchor(x,k),"anchor-coordinate")
            for b in [c,c&interval(0,8),c&interval(-8,0)]:
                ck(holepre(x,b,k),"missing-anchor")
                for t in range(-4,5):
                    ck(((k+t) in sumz(x,b))==meet(b,defect(e,t)),"missing-sum-test")
    # Closure of a quadratic transversal plus a positive ray, in a specified window.
    a={sparse(1,3,j) for j in range(1,13)}|{0}
    got=set().union(*(raycap(x,3,-100,100) for x in a))
    want={v for v in interval(-100,100) if v%3==1 or (v>=0 and v%3==0)}
    ck(got==want,"one-sided-saturation")
    # A finite prefix of the avoidance construction, cross terms checked after each extension.
    p=3;f={2,-3,8};mask={0,2};u={0};v={0}
    targets=[t for t in interval(-12,12) if t%p in mask and t not in f]
    for x in sorted(targets):
        a=p
        while x-a>0 or (trans(v,a)|trans(u,x-a))&f:a+=p
        u.add(a);v.add(x-a)
        sums=sumz(u,v)
        ck(maskclass(sums,p)<=mask and not(sums&f) and x in sums,"cross-avoidance")
    ck(set(targets)<=sumz(u,v),"factor-cover")
    return cnt


def periodic_tests():
    count=0
    for p in range(1,4):
        for pl in range(1<<p):
            left=set(indices(pl,p))
            for pr in range(1<<p):
                right=set(indices(pr,p))
                for core in (0,1,2,3,5,7):
                    def f(v):
                        if onleft(v,1):return v%p in left
                        if onright(v,1):return v%p in right
                        return bool((core>>(v+1))&1)
                    for t in list(range(-13,0))+list(range(1,14)):
                        bound=abs(t)+2+p
                        # Difference of two p-periodic tails: this window represents every far residue.
                        ws={b for b in interval(-bound,bound) if witness(f,b,t)}
                        wide={b for b in interval(-2*bound,2*bound) if witness(f,b,t)}
                        ck(bool(ws)==bool(wide),"witness-window")
                        if not joint(left,right,t,p):
                            ck(any(abs(b)>abs(t)+1 for b in wide),"irregular-shift")
                        else:
                            if t>0:ck(all(b>=-1 for b in wide),"left-safe")
                            if t<-(2+2*p) and right-left:
                                for r in right-left:
                                    mids={b for b in interior(wide,p,r) if cross(b,t,1) and eligible(b,r,p)}
                                    ck(any(b+p in mids for b in mids),"crossing-pair")
                            if left==right and abs(t)>2:
                                for h in (-1,0,1):
                                    if h%p in left and not f(h):ck(h in ws,"fixed-hole")
                        ck(seeded([ws],wide)==bool(ws),"witness-retention")
                        count+=1
    return count


def run_one():
    probes()
    a=group_tests();b=ray_tests();c=periodic_tests()
    return "full/stabilizer "+a+"\nray equations "+str(b)+"; tail shift cases "+str(c)+"\n"


def child(path, optimized):
    cmd=[sys.executable,"-B","-S"]+(["-O"] if optimized else [])+[str(path),"--core"]
    return subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)


def run():
    if sys.argv[1:]==["--core"]:
        sys.stdout.write(run_one())
        return
    ck(not sys.argv[1:],"arguments")
    path=pathlib.Path(__file__);raw=path.read_bytes();src=raw.decode("ascii")
    ck(b"\r" not in raw and max(map(len,raw.splitlines()))<=115,"format")
    tree=ast.parse(src)
    ck(not any(isinstance(x,(ast.Div,ast.Assert)) for x in ast.walk(tree)),"syntax")
    ck(not any(isinstance(x,ast.Constant) and isinstance(x.value,float) for x in ast.walk(tree)),"numbers")
    std=child(path,False);opt=child(path,True)
    ck(std.returncode==opt.returncode==0 and std.stderr==opt.stderr==b"" and std.stdout==opt.stdout,"baselines")
    lines=src.splitlines(True)
    with tempfile.TemporaryDirectory(prefix="power-monoid-") as td:
        for i,repl in enumerate(CHANGES,1):
            tag="  # M"+str(i).zfill(2)+"\n"
            ix=[j for j,line in enumerate(lines) if line.endswith(tag)]
            ck(len(ix)==1,"mutation-site")
            j=ix[0];fresh=list(lines);fresh[j]="    "+repl+tag
            ck(sum(a!=b for a,b in zip(fresh,lines))==1,"single-line")
            q=pathlib.Path(td).joinpath("case"+str(i)+".py")
            q.write_bytes("".join(fresh).encode("ascii"))
            for flag in (False,True):
                r=child(q,flag)
                msg=("REJECT probe-"+str(i).zfill(2)+"\n").encode("ascii")
                ck(r.returncode==23 and r.stderr==b"" and r.stdout==msg,"mutant-"+str(i))
    sys.stdout.buffer.write(std.stdout)
    print("physical mutants",len(CHANGES),"killed in each mode; fresh rejections",2*len(CHANGES))


if __name__=="__main__":
    try:
        run()
    except Rejected as err:
        print("REJECT",str(err))
        sys.exit(23)
