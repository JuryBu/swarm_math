import sys
from itertools import permutations
from math import factorial, comb
from collections import Counter
from fractions import Fraction as F

sys.stdout.reconfigure(encoding='utf-8', newline='\n')
sys.stderr.reconfigure(encoding='utf-8', newline='\n')
def prod(x,y):return tuple(x[j] for j in y)
def inv(x):return tuple(sorted(range(len(x)),key=x.__getitem__))
def con(x,h):return prod(prod(x,h),inv(x))
def cyc(x):
 a=set(range(len(x)));r=[]
 while a:
  i=next(iter(a));s=0
  while i in a:a.remove(i);s+=1;i=x[i]
  r.append(s)
 return tuple(sorted(r))
def cen(x):
 r=1
 for l,m in Counter(cyc(x)).items():r*=l**m*factorial(m)
 return r
def gs(n,p):
 t=tuple(range(n));gs=[]
 size=p
 while size<=n:
  for s in range(0,n-size+1,size):
   gs.append(tuple(s+(i-s+size//p)%size if s<=i<s+size else i for i in t))
  size*=p
 return gs
def gen(n,p):
 t=tuple(range(n));out={t};q=[t];gens=gs(n,p)
 for h in q:
  for x in gens:
   y=prod(x,h)
   if y not in out:out.add(y);q.append(y)
 return out
def cycles(x):
 q=set(range(len(x)));d=[]
 while q:
  i=min(q);a=[]
  while i in q:q.remove(i);a.append(i);i=x[i]
  d.append(a)
 return d
def trans(src,tgt):
 u=cycles(src);v=cycles(tgt);n=len(src)
 def gen(i,used,out):
  if i==len(u):yield tuple(out);return
  a=u[i]
  for j,b in enumerate(v):
   if j in used or len(b)!=len(a):continue
   for sh in range(len(b)):
    for k,z in enumerate(a):out[z]=b[(k+sh)%len(b)]
    yield from gen(i+1,used|{j},out)
 yield from gen(0,set(),list(range(n)))
def fused(U,V):
 if U==V:return True
 h=min(U,key=cen)
 for g in V:
  if cyc(h)!=cyc(g):continue
  for t in trans(h,g):
   if all(con(t,k) in V for k in U):return True
 return False
def census(n,p):
 H=gen(n,p);id=tuple(range(n));seen=set()
 hclass={h:min(con(t,h) for t in H) for h in H};lens=Counter(hclass.values())
 types=[];sigs=[];groups=[];cnt=[];digs=[];cls=[]
 for x in permutations(range(n)):
  if x in seen:continue
  r=inv(x);u={h:prod(x,prod(h,r)) for h in H};s={h:g for h,g in u.items() if g in H}
  for a in H:
   y=prod(a,x);seen.update(prod(y,b) for b in H)
  sig=tuple(sorted(cyc(h) for h in s))
  for j,k0 in enumerate(sigs):
   if sig==k0 and fused(set(s),types[j]):break
  else:
   j=len(types);sigs.append(sig);types.append(set(s))
  cls.append(j);cnt.append(len(H)**2//len(s));digs.append(Counter((hclass[g],hclass[h]) for h,g in s.items()))
 w={k:F(1,lens[k[0]]*lens[k[1]]*cen(k[0])) for a in digs for k in a}
 weighted=[Counter() for _ in types]
 for j,m,a in zip(cls,cnt,digs):
  for k,num in a.items():weighted[j][k]+=m*num
 rows=[]
 for a in digs:
  rows.append(tuple(sum((v*b[k]*w[k] for k,v in a.items()),F(0))*F(1,sum(a.values())) for b in weighted))
 check(all(sum(r)==1 for r in rows), 'kernel stochasticity')
 def blocks(i):return {r for j,r in zip(cls,rows) if i==j}
 split=sum(len(blocks(i))>1 for i in range(len(types)))
 total_b=sum(len(blocks(i)) for i in range(len(types)))
 return n,p,len(H),len(digs),len(types),split,total_b,sum(cnt)

def falling(n,s):
 return factorial(n)//factorial(n-s)
def join_types(a,b):
 return tuple(sorted(a+b))
def tensor(D,E):
 V=Counter()
 for a,x in D.items():
  for b,y in E.items():
   V[join_types(a,b)]+=x*y
 return V
def wreath(D,p):
 order=sum(D.values());Q=Counter({():1})
 for i in range(p):Q=tensor(Q,D)
 for a,x in D.items():
  Q[tuple(p*j for j in a)]+=(p-1)*order**(p-1)*x
 return Q
def index(n,p):
 D=Counter({(1,):1});out=Counter({():1})
 while n:
  for _ in range(n%p):out=tensor(out,D)
  n//=p
  if n:D=wreath(D,p)
 return out
def z_type(t):
 r=1
 for i,m in Counter(t).items():r*=i**m*factorial(m)
 return r
def mean_terms(n,p):
 R=Counter()
 for t,a in index(n,p).items():
  moved=n-t.count(1)
  R[moved]+=F(a*a*z_type(t),factorial(n))
 return R
def base_mean(n,p):
 return F((n//p)**2*(p-1)**2*p,falling(n,p))
def weights(n):
 m=n//2
 return [F(comb(m,k)**2*factorial(k)*2**k,falling(n,2*k)) for k in range(m+1)]
def recurrence(n):
 m=n//2;r=F(1);out=[r]
 for k in range(1,m+1):
  a=m-k+1
  r*=F(2*a*a,k*(n-2*k+2)*(n-2*k+1))
  out.append(r)
 return out
def binary_means(n):
 t=weights(n)
 return sum(t),sum((-1)**k*x for k,x in enumerate(t))
def double_ratio(n,p):
 H=gen(n,p); id=tuple(range(n));nz=0;total=0
 for x in permutations(range(n)):
  ix=inv(x);k=sum(prod(x,prod(h,ix)) in H for h in H)
  nz+=int(k==1);total+=k
 return F(nz,total),F(total,factorial(n))
def pair_witness(n,p,x,N):
 H=gen(n,p);K=[(h,con(x,h)) for h in H if con(x,h) in H]
 num=sum((F(sum(con(t,h)==g for t in N),cen(h)) for h,g in K),F(0))
 return len(K),num*F(1,len(K)),tuple(sorted(cyc(h) for h,g in K))
def norm9():
 n=9;p=3;id=tuple(range(n));H=gen(n,p)
 a=tuple(i//p*p+(-i)%p for i in id)
 b=tuple((-(i//p)%p)*p+i%p for i in id)
 return {prod(h,t) for h in H for t in (id,a,b,prod(a,b))}
def support_bound(n,p,s):
 k=s//p
 return comb(n//p,k)*p**(sum(s//(p**i) for i in range(1,s.bit_length()+1)))
def zbound(t,p):
 s=sum(i for i in t if i>1)
 return s**(s//p)
def check(b,label):
 if not b:
  print('REJECT '+label)
  raise SystemExit(7)
def smoke():
 q=(1,2,0,4,3);r=(4,3,0,1,2)
 check(prod(q,r)==(3,4,1,2,0),'permutation composition')
 check(inv(q)==(2,0,1,4,3),'inverse')
 check(cyc(q)==(2,3) and cen(q)==6 and cen((1,0,3,2))==8,'cycle centralizer')
 check(len(gen(8,2))==128 and len(gen(9,3))==81,'Sylow orders')
 check(len(list(trans(q,q)))==6 and all(con(u,q)==q for u in trans(q,q)),'transport enumeration')
 for n,p in ((6,2),(8,2),(7,3),(9,3),(5,5)):
  H=gen(n,p);direct=Counter(cyc(h) for h in H)
  check(index(n,p)==direct,'wreath coefficients')
  total=Counter()
  for t,v in direct.items():
   s=n-t.count(1);total[s]+=v
   if s:
    non=tuple(j for j in t if j>1)
    check(zbound(t,p)>=z_type(non),'centralizer support inequality')
    check(zbound(t,p)==s**len([0 for _ in range(s//p)]),'centralizer envelope')
  for s in total:
   check(total[s]<=support_bound(n,p,s),'support count inequality')
   check(support_bound(n,p,s)==comb(n//p,s//p)*sum(index(s,p).values()),'pointwise support Sylow order')
 check(falling(7,3)==210 and falling(9,0)==1,'falling factorial')
 check(z_type((1,1,2,2,2))==96,'partition centralizer')
 check(base_mean(9,3)==F(3,14),'single cycle contribution')
 for n,p in ((5,2),(6,2),(6,3)):
  rt,expect=double_ratio(n,p);R=mean_terms(n,p)
  check(sum(R.values())==expect and R[0]==1,'Burnside expectation')
  check(R[p]==base_mean(n,p),'single-cycle Burnside term')
  check(rt=={(5,2):F(1,4),(6,2):F(1,8),(6,3):F(1,2)}[n,p],'orbit versus point mass')
 for n in range(2,20):
  m=n//2;W=weights(n)
  check(W==recurrence(n) and len(W)==m+1,'factorial moment recurrence')
  check(all(v<=F(1,factorial(j)) for j,v in enumerate(W)),'factorial moment majorant')
 check(binary_means(6)==(F(28,15),F(8,15)),'matching tilt and avoidance')
 H=gen(7,2);x=(0,1,2,4,3,5,6);y=(0,2,1,6,4,5,3)
 a=pair_witness(7,2,x,H);b=pair_witness(7,2,y,H)
 check((a[0],b[0],a[1],b[1])==(2,2,F(23,1260),F(11,315)) and a[2]==b[2],'binary transporter gap')
 N=norm9();x=(0,1,8,2,4,5,6,7,3);y=(0,3,6,1,4,7,2,8,5)
 a=pair_witness(9,3,x,N);b=pair_witness(9,3,y,N)
 ok9=len(N)==324 and (a[0],b[0],a[1],b[1])==(3,3,F(2249,30240),F(1,3360))
 check(ok9 and a[2]==b[2],'ternary transporter gap')
 check(census(5,2)==(5,2,8,4,4,0,4,120),'finite Gram kernel')
def odd_grid(p):
 n=p*p;points=list(range(n))
 shear=tuple(((z//p+(z%p)**2)%p)*p+z%p for z in points)
 warp=tuple(((1 if z//p else 2)*(z%p)%p)*p+z//p for z in points)
 return shear,inv(warp)
def check_grid(p):
 H=gen(p*p,p);x,y=odd_grid(p)
 top={tuple(((i//p+k)%p)*p+i%p for i in range(p*p)) for k in range(p)}
 a={h:con(x,h) for h in H if con(x,h) in H}
 b={h:con(y,h) for h in H if con(y,h) in H}
 check(set(a)==top and set(b)==top and all(h==v for h,v in a.items()),'same actual right subgroup')
 check(all(all(i//p==v[i]//p for i in range(p*p)) for v in b.values()),'transport into bottom group')
def full():
 smoke()
 H=gen(16,2)
 u=(0,1,10,9,4,5,2,6,11,15,7,13,8,14,12,3);v=(0,1,15,4,8,9,12,2,5,14,6,13,3,10,11,7)
 A=pair_witness(16,2,u,H);B=pair_witness(16,2,v,H)
 check(A[0]==B[0]==4 and A[2]==B[2] and A[1]-B[1]==F(1,3742200),'binary exact height gap')
 print('S16 exact height gap',A[1]-B[1])
 for p in (3,5):check_grid(p)
 print('grid p=3,5 identical actual subgroup; distinct transporter')
 expected=[
  (4,2,8,2,2,0,2,24),(5,2,8,4,4,0,4,120),(6,2,16,8,7,0,7,720),
  (7,2,16,35,11,2,15,5040),(8,2,128,16,13,0,13,40320),(9,3,81,88,6,1,7,362880)]
 for z in expected:
  check(census(*z[:2])==z,'exact full lumpability census')
  print('census',*z)
 for p,n in ((2,24),(3,27),(3,40),(5,26),(7,31)):
  R=mean_terms(n,p)
  check(R[0]==1 and R[p]==base_mean(n,p),'cycle index moments')
  if p>2:
   for s,w in R.items():
    if s:
     exact=F(support_bound(n,p,s)**2*s**(s//p),falling(n,s))
     check(w<=exact and exact<=F(18**s,n**(s-2*(s//p))),'odd support majorants')
  print('mean',n,p,sum(R.values()))
 print('PASS exact support, stabilizer graphs, transporter rows and size-biased matching moments')

# MUTATION TABLE
MUTATIONS=[
 ('tuple(x[j] for j in y)','tuple(y[j] for j in x)'),
 ('key=x.__getitem__','key=lambda j:j'),
 ('r.append(s)','r.append(1)'),
 ('r*=l**m*factorial(m)','r*=l**m'),
 ('while size<=n:','while size<n:'),
 ('s+(i-s+size//p)%size','s+(i-s)%size'),
 ('for sh in range(len(b)):','for sh in range(1):'),
 ('cnt.append(len(H)**2//len(s))','cnt.append(len(H)//len(s))'),
 ('lens[k[0]]*lens[k[1]]*cen(k[0])','lens[k[0]]*cen(k[0])'),
 ('weighted[j][k]+=m*num','weighted[j][k]+=num'),
 ('F(1,sum(a.values()))','F(1,1+sum(a.values()))'),
 ('factorial(n)//factorial(n-s)','factorial(n)//factorial(n-s+1)'),
 ('return tuple(sorted(a+b))','return tuple(sorted(a+a))'),
 ('V[join_types(a,b)]+=x*y','V[join_types(a,b)]+=x+y'),
 ('range(p):Q=tensor(Q,D)','range(p-1):Q=tensor(Q,D)'),
 ('tuple(p*j for j in a)','tuple(j for j in a)'),
 ('(p-1)*order**(p-1)*x','p*order**(p-1)*x'),
 ('range(n%p):out=tensor(out,D)','range(n%p+1):out=tensor(out,D)'),
 ('r*=i**m*factorial(m)','r*=i**m'),
 ('R[moved]+=F(a*a*z_type(t),factorial(n))','R[moved]+=F(a*z_type(t),factorial(n))'),
 ('(n//p)**2*(p-1)**2*p','(n//p)**2*(p-1)*p'),
 ('comb(m,k)**2*factorial(k)*2**k','comb(m,k)*factorial(k)*2**k'),
 ('F(2*a*a,k*(n-2*k+2)*(n-2*k+1))','F(a*a,k*(n-2*k+2)*(n-2*k+1))'),
 ('return sum(t),sum((-1)**k*x','return sum(t),sum(x'),
 ('nz+=int(k==1)','nz+=int(k>1)'),
 ('return F(nz,total),','return F(nz,factorial(n)),'),
 ('num*F(1,len(K))','num*F(1,1)'),
 ('sum(con(t,h)==g for t in N)','sum(con(t,h)==h for t in N)'),
 ('(id,a,b,prod(a,b))','(id,a,b)'),
 ('return comb(n//p,k)*p**','return comb(n//p,k)*1**'),
 ('return s**(s//p)','return s**max(0,s//p-1)')]
def mutate():
 import sys,subprocess,tempfile
 from pathlib import Path
 source=Path(__file__).read_text(encoding='utf-8')
 target,tail=source.split('# MUTATION TABLE\n',1)
 flags=(sys.flags.dont_write_bytecode,sys.flags.no_site,sys.flags.optimize)
 args=[sys.executable]+(['-B'] if flags[0] else [])+(['-S'] if flags[1] else [])+['-O']*flags[2]
 mode=','.join(str(int(z)) for z in flags)
 with tempfile.TemporaryDirectory() as td:
  f=Path(td).joinpath('mutation.py')
  for i,(old,new) in enumerate(MUTATIONS):
   check(target.count(old)==1,'physical mutation locator '+str(i))
   with open(f,'w',encoding='utf-8',newline='\n') as fh:
    fh.write(target.replace(old,new)+'# MUTATION TABLE\n'+tail)
   r=subprocess.run(args+[str(f),'--child',mode],capture_output=True,timeout=90)
   okm=r.returncode==7 and r.stdout.startswith(b'REJECT ') and not r.stderr
   check(okm,'physical mutation survival '+str(i+1)+' '+str(r.stdout[:120])+str(r.stderr[:120]))
   print('KILL',i+1,r.stdout.decode('ascii').strip()[7:])
 print('PASS',len(MUTATIONS),'single-line mathematical mutants; every rejection is a failed mathematical check')
if __name__=='__main__':
 import sys
 if sys.argv[1:2]==['--mutate']:mutate()
 elif sys.argv[1:2]==['--child']:
  actual=','.join(str(int(z)) for z in (sys.flags.dont_write_bytecode,sys.flags.no_site,sys.flags.optimize))
  if sys.argv[2]!=actual:raise SystemExit(4)
  smoke()
 else:full()
