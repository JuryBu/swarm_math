"""Replay finite tests for the three-prime class-size problem; see accompanying report."""
import ast
import base64
import hashlib
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import zlib


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def prime(n):
    return n > 1 and all(n % d for d in range(2, math.isqrt(n) + 1))  # M01


def sig(s):
    s = set(s)  # M02
    return sum(prime(x) for x in s), sum(x > 1 and not prime(x) for x in s)  # M03


def prod(s, t):
    return {x * y for x in s for y in t}  # M04


def affine(x, y, n, m, k):
    a, b = x
    c, d = y
    u = (a + pow(k, b, n) * c) % n  # M05
    v = (b + d) % m  # M06
    return u, v


def heis(x, y, q, p, k):
    a, b, c, i = x
    d, e, f, j = y
    h = pow(k, i, q)  # M07
    x1 = (a + h * d) % q  # M08
    x2 = (b + e) % q  # M09
    x3 = (c + h * f + a * e) % q  # M10
    x4 = (i + j) % p  # M11
    return x1, x2, x3, x4


def mat(x, y, q):
    a, b, c, d = x
    e, f, g, h = y
    u = (a * e + b * g) % q  # M12
    v = (a * f + b * h) % q  # M13
    w = (c * e + d * g) % q  # M14
    z = (c * f + d * h) % q  # M15
    return u, v, w, z


def det(x, q):
    return (x[0] * x[3] - x[1] * x[2]) % q  # M16


def multiset_product(a):
    n = 1
    for j, k in enumerate(a):
        n *= (j + 1) ** k * math.factorial(k)  # M17
    return n


def class_parity(a):
    return sum(j * k for j, k in enumerate(a)) % 2  # M18


def split(a):
    return all((k <= 1 and (j % 2 == 0 or k == 0)) for j, k in enumerate(a))  # M19


def cycle_size(a, alt):
    n = sum((j + 1) * k for j, k in enumerate(a))  # M20
    if alt and class_parity(a):
        return 0  # M21
    v = math.factorial(n) // multiset_product(a)  # M22
    return v // (2 if alt and split(a) else 1)  # M23


def perms(x, y):
    return tuple(x[t] for t in y)  # M24


def pmatrix(x, q):
    return min(x, tuple(-i % q for i in x))  # M25


def spaces(q):
    return [x for x in itertools.product(range(q), repeat=4) if det(x, q) == 1]  # M26


def fullspec(elements, op):
    sizes = set()
    for x in elements:
        c = sum(op(x, y) == op(y, x) for y in elements)  # M27
        sizes.add(len(elements) // c)  # M28
    return sizes


def powers(g, op, one, n):
    a = one
    out = []
    for j in range(n):
        out.append(a)  # M29
        a = op(a, g)  # M30
    return out


def cycle_type(v):
    left = set(range(len(v)))
    out = [0] * len(v)
    while left:
        u = min(left)
        k = 0
        while u in left:
            left.remove(u)
            k += 1
            u = v[u]
        out[k - 1] += 1  # M31
    return tuple(out)


def index_set(t, p, q):
    return set(t) | {p * x for x in t} | {q * x for x in t}  # M32


def partitions(n, cap=None):
    if not n:
        yield ()
        return
    for k in range(1, min(n, cap or n) + 1):
        for tail in partitions(n - k, k):
            yield (k,) + tail


def orbit_spectrum(el, gens, op, inv, one):
    elements = set(el)
    group = {one}
    todo = [one]
    while todo:
        x = todo.pop()
        for g in gens:
            y = op(x, g)
            require(y in elements, "not closed")
            if y not in group:
                group.add(y)
                todo.append(y)
    require(group == elements, "incomplete generators")
    todo = set(group)
    sizes = set()
    while todo:
        x = min(todo)
        orb = {op(op(inv(g), x), g) for g in elements}
        require(x in orb and orb <= todo and len(elements) % len(orb) == 0, "orbit partition")
        todo -= orb
        sizes.add(len(orb))
    return sizes


def examples():
    require([i for i in range(40) if prime(i)] == [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37], "primes")
    require(sig([1, 2, 2, 3, 4, 4, 6]) == (2, 2), "counts of distinct sizes")
    require(prod([1, 2, 3], [1, 2, 5]) == {1, 2, 3, 4, 5, 6, 10, 15}, "overlap")
    require(affine((3, 2), (4, 2), 7, 3, 2) == (5, 1), "metacyclic law")
    require(heis((2, 1, 4, 2), (4, 3, 5, 2), 7, 3, 2) == (4, 4, 2, 1), "Heisenberg law")
    require(mat((2, 1, 3, 4), (3, 4, 2, 2), 7) == (1, 3, 3, 6), "matrix law")
    require(det((1, 1, 1, 2), 5) == 1, "determinant")
    require(multiset_product((2, 2, 1)) == 48, "symmetric centralizer")
    require(class_parity((2, 1, 3, 2)) == 1, "parity")
    require(split((1, 0, 1, 0, 1)) and not split((1, 1)) and not split((2, 0, 0)), "splitting")
    require(cycle_size((2, 1, 0, 0), False) == 6, "ordinary class")
    require(cycle_size((0, 0, 0, 0, 1), True) == 12 and cycle_size((0, 1), True) == 0, "split class")
    require(perms((1, 0, 2), (0, 2, 1)) == (1, 2, 0), "permutation law")
    require(pmatrix((4, 3, 2, 1), 5) == (1, 2, 3, 4), "projective signs")
    require(len(spaces(3)) == 24 and (1, 0, 0, 1) in spaces(3), "special linear enumeration")
    s3 = list(itertools.permutations(range(3)))
    require(fullspec(s3, perms) == {1, 2, 3}, "centralizer enumeration")
    require(powers((1, 2, 0), perms, (0, 1, 2), 3) == [(0, 1, 2), (1, 2, 0), (2, 0, 1)], "powers")
    require(cycle_type((1, 2, 0, 3, 5, 4)) == (1, 1, 1, 0, 0, 0), "cycle walk")
    require(index_set([1, 5], 2, 3) == {1, 2, 3, 5, 10, 15}, "exterior product")
    # A transposition does not commute with any 3-cycle in S3.
    x, y = (1, 0, 2), (1, 2, 0)
    require(all(perms(x, z) != perms(z, x) for z in (y, perms(y, y))), "noncommuting prime pair")


def branch_checks():
    # The Heisenberg semidirect product realizes the second branch without outer uniformity.
    q, p = 3, 2
    e = list(itertools.product(range(q), range(q), range(q), range(p)))
    def op(x, y):
        return heis(x, y, 3, 2, 2)
    def inv(x):
        a, b, c, i = x
        k = pow(2, i, 3)
        return -a * k % 3, -b % 3, (a * b - c) * k % 3, i
    def orb(x):
        return {op(op(inv(y), x), y) for y in e}
    a = orb((0, 0, 1, 0))
    b = orb((0, 1, 0, 0))
    n = {op(inv(x), y) for x in b for y in b}
    k = {x for x in e if all(op(x, y) == op(y, x) for y in b)}
    h = {x for x in e if all(op(x, y) == op(y, x) for y in n)}
    require((len(a), len(b), len(n), len(k), len(h)) == (2, 3, 3, 9, 27), "affine coset sizes")
    require({op(x, y) for x in a for y in b} == b, "left absorption")
    require({len(orb(x)) for x in h - k} == {6}, "translation lift")
    require({len(orb(x)) for x in set(e) - h} == {9}, "multiplier lift")
    # A nonabelian quotient, rather than a merely nontrivial quotient, is used in the proof.
    # In extraspecial Heis(3), any proper subgroup of index 3 containing the center
    # has all exterior classes of size 3. Direct tests below exhibit the fixed-lift
    # contradiction in S3 x Heis(5), where the quotient S3 excludes an exterior uniform size.
    hper = (1, 2, 0)
    x = (0, 1, 0, 0)
    u = (1, 0, 0, 0)
    def h5(s, t):
        return heis(s, t, 5, 1, 1)
    ee = list(itertools.product(range(5), range(5), range(5), range(1)))
    r = list(itertools.product(itertools.permutations(range(3)), ee))
    def dop(s, t):
        return perms(s[0], t[0]), h5(s[1], t[1])
    oh = (hper, (0, 0, 0, 0))
    hu = (hper, u)
    xx = ((0, 1, 2), x)
    def cls(s):
        return len(r) // sum(dop(s, t) == dop(t, s) for t in r)
    require((cls(xx), cls(oh), cls(hu)) == (5, 2, 10), "equal-exterior countercontrol")
    require(dop(xx, oh) == dop(oh, xx) and dop(xx, hu) != dop(hu, xx), "centralizer loss")
    print("structural checks: affine q-kernel [9,27,54]; exterior lifts 6,9; fixed-cycle lift 2->10")


def fam():
    meta = 0
    for n in range(2, 31):
        for m in range(2, 9):
            for k in range(1, n):
                if pow(k, m, n) != 1:
                    continue
                def op(x, y):
                    return affine(x, y, n, m, k)
                def inv(x):
                    return -x[0] * pow(k, (-x[1]) % m, n) % n, -x[1] % m
                e = itertools.product(range(n), range(m))
                s = orbit_spectrum(e, [(1, 0), (0, 1)], op, inv, (0, 0))
                require(sig(s) != (3, 3), "metacyclic hit")
                meta += 1
    he = []
    for q, p, k in [(2, 1, 1), (3, 1, 1), (3, 2, 2), (5, 2, 4), (7, 3, 2)]:
        e = list(itertools.product(range(q), range(q), range(q), range(p)))
        def op(x, y):
            return heis(x, y, q, p, k)
        def inv(x):
            a, b, c, i = x
            h = pow(k, -i % p, q)
            return -h * a % q, -b % q, h * (a * b - c) % q, -i % p
        gens = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 1 % p)]
        s = orbit_spectrum(e, gens, op, inv, (0, 0, 0, 0))
        expected = {1, q} if p == 1 else {1, p, q, p * q, q * q}
        require(s == expected, "affine branch inside the kernel " + str((q, p, s)))
        he.append(tuple(sorted(s)))
    for n in range(3, 19):
        for alt in [True, False]:
            s = set()
            for v in partitions(n):
                t = tuple(v.count(i + 1) for i in range(n))
                if cycle_size(t, alt):
                    s.add(cycle_size(t, alt))
            require(sig(s) != (3, 3), "symmetric/alternating hit")
            if n <= 5:
                e = [v for v in itertools.permutations(range(n)) if not alt or not class_parity(cycle_type(v))]
                require(fullspec(e, perms) == s, "partition formula")
    lin = []
    for q in [2, 3, 5, 7]:
        for projective in [False, True]:
            def canon(x):
                return pmatrix(x, q) if projective else x
            def op(x, y):
                return canon(mat(x, y, q))
            def inv(x):
                a, b, c, d = x
                return canon((d, -b % q, -c % q, a))
            e = set(map(canon, spaces(q)))
            gens = list(map(canon, [(1, 1, 0, 1), (1, 0, 1, 1)]))
            s = orbit_spectrum(e, gens, op, inv, canon((1, 0, 0, 1)))
            require(sig(s) != (3, 3), "linear hit")
            if q == 5:
                check = {1, 12, 15, 20} if projective else {1, 12, 20, 30}
                require(s == check, "central extension")
            lin.append(tuple(sorted(s)))
    print("metacyclic parameter sets", meta, "Heisenberg spectra", he)
    print("S_n,A_n: n=3..18; SL,PSL (q=2,3,5,7)", lin)


# GAP 4.14.0, SmallGrp 1.5.4: transcript of all relevant SmallGroup(n,i), n<=600.
# Format: order, SmallGrp index, sorted comma-separated size set.
ROWS = (
    b"c-oa+O9JJps_oxVoB>oLAS%v(Vs9&;kdRcpR%BuD|3lPr{RjWSAN*7PSFZnXIqP(m<%H#?|KNXw%VYb~r*nEN;w<|6&q"
    b">R<(7K$s{%gPA+X<(gaGDFJNjSgH{1+zn2d_#0{{KVbyD#5A;tyQ<6N}gdwgZn9Ls|h}Cpd7i0CZtPnSr+x%cik}1#2o"
    b"7KBL(!J#{)!6W%R7Wx>lMYra95Zpk=tTh9HQl5+w})|D~cGwYak&i|a2^FOEk|8rW-|C~GLe{TJ~pWjbz{eV9}>Tw*YE"
    b"4OCOO*bqz@*?mA0xoPI7b5(E|KG688PjQnJuGu*xk)_M!)+>aSUJOj`G^|s{~6E!!G*iTrdx}wFG51A;)|B=`X6XYryC"
    b"~*64_aCgqkv{5h`Q3$?C%-G~U8#OOTZlj74Zs3t{;+-6}^IDyJ`E$-&c9rrWY_x_4ul1gU3jE_nSZ*8;4)O!vLPOe||L"
    b"6CW?Qwx5InDt&<(x>l1LSTc|@u&&rQA*4!xvbxI(;J_M=g_mccL{bDI`kXDEL!MJTN9(1E>%I(-18;a<xje6c7FStO5N"
    b"A0~(mFUhy+26%x6m0bq`A`I_0I{iuR7QMu#i^LKVS=trOZw;U9RE~BsGWdr6y3(PGb?|3WKW4S8AaG_mw4WcW={e{o8a"
    b"GZTZt}J=}C_>6Aq@71EuMlkWa!XfHQ$N&D&fR^XQlQERjkr?NDw!S)lms6mJitO%7eKENJWfBie`p|uHTwc_G>v4Usdn"
    b"ZzD>CSks->&D^d+#Z^h!_VEl7<Tf97b*Q{VHX3|7@!au-?4}l19GXOGyF~W9{(m`o~u<XvR+>6mHIoqR9}^fjKNOwa3N"
    b"Zkq||C#)%BazB87Dk600r*sqd<d<<|o0wUD;zkp3fWNeQ;Vt3^Z^784<0*YCP}LJf6IFrd<ZyNXqEC0%Wd=)#dmwljH{"
    b"#GXA&Vh<^`o%zEg_5@-QP33g$N5l(zsbiIn5}KY#|G{QbY}zChE^tDeVD|%68%g<7QK;(U2+hS_J9d-EGs;bdY8i-|j@"
    b"6A%U(xvV741x>rhE4ljn8yw5>174*AFa!oz!t>t}HRG=7eWsGN)RM^2VSyMm-}U{UH>vWnj-h&cNYv2`|?(YWxur3~dy"
    b"iMA3%wn+GmhYnytlF1K~8G*<U44y<7#>@2&>6<z_)LC-0kqmu_oWC_KrL!|L~;Bnv$tr2VN6HG=vajxKDj>q(C{SxvT>"
    b"-xkrKh}8H|0q$<5Io7|hF}epx~oqVXXLzs(|?DG>JF^eOWmp9%DJMo!$}mI#V;zfj_UHaHlI;-jm~bJ1ACz}=hu6w!@^"
    b"npRj1PhckA77EJA(vMJ(TZmI>3nC%Wtw3X?F;dlcc@D5Cz(C^FV4!p30B40fXk@4j1tx5=!s&|+Bp4||fx*Y41i)x4}8"
    b"WU<K_VKT=$RkbwXW6H&Q#u`()S|nM%*))2%B%@@OQ7xOd@t(~ld4|4TYCyve0`)heG|%NaQK(Z$k>nL{IbT8n7nhUTmN"
    b"ib=mL*JU%F0@GlJSh8jBaklHd`9vODc|yp+yL38A_a3*chq|je~I3urXXq*sI#Ph}-MhA)FQJu$AVF*U;f>@Tu^F-QYi"
    b"L{2Ia`^<BM>Jz@?Uz={y;WDYN8P3`bHjdHqo6Q0CgB2R+Uw^SYVVGRxXpF-xd`-<Qh*3zbX_<;5_X%XOqT}=&j89uv31"
    b"k2vCs_W|IW__!RRs1AgG19&d_sU${O-pRLyG<D<VbkI19@g!xNL*GI7o`)rOUV^g^cn+1r!hc08UsY9F+g-01C%xT`t~"
    b"4*y`Z681D++g_5vycVt=ug0mecfGWa-YA7&owiij!qN?(Mw5h1LNOt-cXVOZ@H0g@s<I*>_h9mph(AU-;fNo*a+Buq~C"
    b"a(rh5<4<ApJ$wLLb+rf`51UZv0|Xxx%McML8RC|2xR-Cg<q#gtC<tpcn%U1;4g9%REh%*7?vvQ_<Vo1dcDnc6eG-<ZeN"
    b"jyXbuZ{FZpWF5Pliog1E_hT|5|-k%4S!KC^iXS6uB5ej1@?<c=y7%SBxNpWzksF$|5?eGo&-vBRQ=W>XH%Nk`eDqM)lW"
    b"|5e+F<ZXxB$EhN{nObLaQD7F@e8EA^Ft$|zU(QN&|rl3vkMP*}XO9k{4<xK2IK)kZB_5>rMn1zKU6HBRp`jWTUk{rXHf"
    b"t-OO0ZUe1B`dF@Ev^Ywe2pX15H3m=4@$K_^+2%~GQ1GF9E%{ZFi<5>E=M&Gs!ymrq5gz8NFJ`a>8e4pqH63=C=65y6nP"
    b"od%V?g{J%>Fp9MN3SiTnl+1RqFwAmoKs-+Q#Jt6h}FODPW2@KnFNln!1>$G|IrM}ew=vO+7n{q+8X_z8^%#Fv-Mpq(U("
    b"E_pf2aateB^<WwqA-X5n6Dw#_K(BuDdLZyrRWBU<>SiIuZ%r(O9!SmA*^75N{<eAcU;p6ohs^QLgX?-13Kx7aaShRIbr"
    b"i002WTq>gx2P?yttx<tGzLLRObuGF;-!`xW)(bwyndi;9w1aHv9tkHK;-*c%Y|;8a%Y8hyH{(8R!8<&=}ibd}V&)5_<c"
    b"^)Ne`sQi@iWk+J06+PX<+d{|+qv!-#_{Ql?o{IguIf5xHk`DZ?fDX+;Z^v-%4_o1}+pZa^$`8(>bQ#g9h4*JfHbVExx?"
    b"^#0h`cutvms*PU6y+2huaT+mX|LaD-#S8}ifVj?qCizYv4Gm#R0nkM-%O6=c(n3%Jt25P&pxO5DIByghlA#4C(!)#1X>"
    b"R~4wO@B>D2prAn-u&ffOHN_fr&z^8)D2Pbfeq1)Ix}v<zGdH(dr?2?hy<2^Lmcz+nOdTy3o;69#p6=Vs>~`AlHx%HmW2"
    b"WY$n^Iu1i?pNzsNtff-4AIkQy*;^Pn_0Y@jAM*+rEsn(_8(9axkB@5>u@i&W<pw*vAQ^7(dh2TNDy|`-&J(ui>MA{6zF"
    b"y<ieOcn13jAEnEws&uiG*R3dtt3<Vm)?U(`{R7)4i1x^_X@|_ulTFL{lN%39&v*H{XHH^KjCSvSt$7&}dQULIWQSooJ{"
    b"y(bY^xbD={|cK;WHZ`=P1^l{Qjg%Ud(CxKf@I4K_|3~@q>6E?rChMEy3pljt`F+|<pSseDIF<z3Q6M&eM0=g@(2=u!G8"
    b"o83~NG=Aw6<MiaA7DX##`B9g?ZlVv16?e^*;lLK3Z5=s@B}XZ30?kE@%c~Wt7fQ=Bo%V0-+y1zM^agYb~-}r9=n=8QW-"
    b"kj;aJoX*qlPJIeQLl&YlC+h7p_Tuhd5id+O@5Tc5Fw7`4YxzUY6IfGbe3hw)M&MD1vP+tx~%$5m0A+Z<@l9$^yO@?;XE"
    b"zEjJS$!Kqk{>E_HtY56!!bXBQ6`cbi18v)S5n5$XDDp{DU7Yb+;Pt@UvxP|vpI4XTV8})E9IYNok<V1KGgDp*ydHS0`7"
    b"d39l+SgXa0awVq8ratLTLLuOQQVTBs_X6qf)K0P9o%!&E$n(ANRGbj@z2HFZa>FZ+lu;{&ghUTg})Pu~o!-s~L(==Dj)"
    b"}&CLivp#Fqxt8BV=S$1dQ*pvxy2hcVm7j<S){cH=*enye{K$=e*$Z)BmIiwCukFS5?rO91&Oyaw0m^zEgg>A*Si0UJW&"
    b"7~c?PmL}_E#F6oPLbft+2Q!P&t}Gtkm<`1U*w6^#dJ3z>CNq>^ma_kCPC`kcQN?;H1lA_ZPVSo7<Tf97b!cS>^g5g=4!"
    b"~!Tn*LG0G*)$^3z-m`Ndof*>~eN#&~0ZSJeN8-%C(PQB2X2qT5CXkEwzr8Cqa<&*H#33U1z83YvuwSm;?Luyo?6RQ1`d"
    b"HPU!J@Hp^>mW*|IW?P_6blJP+`p71z6gAF4Gc>T0Ej1}xr@6S5RPh;gHUjvV)M_P?Dt9b8aoZ?RUxa25i8rZq+gxBQV("
    b"lQZH5?G)jO^QT0Z6DN#91idwosUpm~Ei|BrNf68<aE_p>rc4_S|UL2Bk8zPnk&>x<NVUKeIdjP5A~dWKUxU{WpSv*_s!"
    b"MFbLCF1Hqd;8HgEJeEe6HKUB5uYUlvJ(*`|IW@EaD;nRwj%LT3SC<)doZ}~7Q{r}4457Rgc)Jbd$)Jc%~mX1b!Sk1#}j"
    b"%q&r<S8)B(qg)Y4`^FjECPJ6%Y0!uN-%w05Si`kqN*9cE~@QwLA%2+7W>e~IW)983=Ml`pE$xc!9r}Cz^4ywr$EUnTi|"
    b"v2`YrP{*4Q2i!R`~X`VrEoW6&g9!Cbx&bPZ+HU2(j?pf}d&?gdmx#O`7u+OlY58`_J(Z&jd-7`vG-R>7QxC}bFcFIYlX"
    b"i`0f6F7-*S&~=Svzcp9r)P13={?ei`R-w0T_B7qwQeYA`k1C5I^<KS~6PS(qReZ4%I)a=v?3e3UC`|WW+e~8HT2F%1ci"
    b"oHN-yC>$RNF`M|8^&oy_}WWbDpROCDuVo*krBj^F+$9xtg%rl7z>CWD<MQH3{pWr+ZtFOk!JqPr~FJ>+eaiHxyaO@Zs!"
    b"U`S2k`L?<G_L$USlqUdf!zR;Q(kuOer<@8sMTR#4V1r~55AYK^=85pt{%O1B*LXk4i4lOOh`lO0NYlo>^_JyTAlJZomV"
    b"<ilMXKTtu_|h-rIn{HT=V-N+lv=MMd8s{#@@zXrc&3w49%_veg^W1qIBTeAbjnq<w7vl899CMSKdfY-g?bsbI(P~z!!o"
    b"(rq#>f{Yh^82t*rD`!)o=lq1x(W5#5e9EGm>~9j*vk$ji0{K{%%nryCV34qH7EoHIGot&?matlu1qTHf)P#TLY~&MMo6"
    b"51M#e-ix<lEXA8#iZ$UJI@XH59HY1EXa|ZIzlpu#B(|~YB=(G<*c_$`vF8irI_Hp9WVQ*$qIBlllw6rq&QY=HHeK~}?*"
    b">uMQL*XX=K?0tR7iJ1yiRxl@r)Qts8<F;2BMP<<t|)jS<0>tc6%WGft-HN^vV|Yc;mPp@Xmo(4&Fn?OnbZ-^v0-fjQg3"
    b"E1@;W&3>?m6jSY3CVLy;1(tAH#5@#r;0!oTfCbni^OT+3Z%4t|55ql<cUI4*M-V!D`MkNC&18W9m<waR}5xZ7Napfm1@"
    b"=7ppKUGXT+^U|hsFgl=^@G=Jqis>rqXS4XD*H}km|A4@B9Z`=qFdKSVW5f=(kKY2p49@Y2Z{r=EB;PKzn&00A$&r`OEy"
    b"b3A#5{!5zR~j7u5sBff`N*Urq*t=b+~lPmm|7H~d>jdm#OR@B<l6=(zlVFu)FjElT30?Q4`kQJ})GGFp(*1CIl5cxs!Q"
    b"8EM5vJ0Q3)!AgQrg4HPAhCekVQ#U*JFds7DsavC^6b7mUYDL1%$_Z4D8Jqy^4!CLHqS>3jx#VoU_?_VnHSUhoEW!N1iD"
    b"7KU=iqERxgK(3G#<32Xirg2(Glhe*CXKK2WF0=gty{Km?b??C_J5i+<&P#+-?UD1?`V1!~P*yv{8`dEZR`DfQ}taxWb>"
    b"_ge&_K-~TM%e`dp<x8b@c&y9i)R(~0dy+zmKr|}x~dVNN{z776R-?O8BXGf)1neSOr+v`u+?7+;!?&!!+Z!hjpc#TYZP"
    b"kZ}Ldm}diF<Y_{r{*mKdj@XZ?4pM02G(@`3e+}x5faZqYXQm~2$KjiEYoQB7MVSg$0}z-;{k2cG6%sELLV-Ni3Ef}9Js"
    b"oXU#-eEuLsI?9*T@RGOh;#4+MRP!_P0waLkH5j^hvqa<dBCq-CJkwFovI7;YnSk3oW=4;*b&H!l5WjJn5Swf|CgcW%~$"
    b">a$A!A-3@s#RB{`DzBrA`v|)rmW^vXp=E40|5C1>l8YwCEPu90+h-Gs!k~_BKYTYj+*Vsc_19qwfs=s<VZ5y_@p8=>5n"
    b"Ovj)$#3BZt<%CL<-9QMBl;?o2y!gVWzhZ5B{&Xt5FKM1M`L4f%&2b-O4`brat0nTlHy%LWORILdus8MhP_(GAbGhd8rV"
    b"hwhe{KIlg8d>xwC!lbvPX0H=hR!<BsroH9(2F9MnhTH0tfKQl?gh~dNVRvG8m=i=DxE}|h)W}~6hUf<BxMB8u8MPI9-M"
    b"H!?}#hk2=)5sB@9o9+g`wb>R>RUJX#K+#?8-FUB&#=Mg8G8^RJJqdX&ITXt>qzt;QIqY9aOQSRJ@yV|UxWi)IHcaI^RY"
    b"E|)g75G`wASDIf5M7Z>h(Ytn9mOriOCgZ3A<oL@&1~bAn*a^ygktZ|6#g;_eA7&0Psm)XJ{3W2sTv^Gb-~?hBNw4aT)V"
    b"&h9)Y&0A^Q7{N+o%W;kC?jKYCB}L8DzO-|vgtD4TKlH$2&l;X(*PpRaAwMy&if2(^>HP;PvH85$ZqIlec*FCS>CkeBt;"
    b"TZVaTZ^^yM4C3Zwkt4E}o_P@CsW9r|eitqqJRF{Q6K6NZ>Gy?(Hy$8GJ8RaTSdyscBT-Dg*6}gSK}|mBTJ!G<?FUW!;+"
    b"T?}J+lK^K==?mN_NAKQ!(tW~Xp7twBahAgn#ogs_LPEs$%cww~bjd4GoyFkpql7W<gule2DE2qD5IBS|m+vd@pb_N|%6"
    b"od8jg31$e36$#D>jP;Iq-WQ$EDpbN#v6yvV(SN5PYD@_8CWuqp4Y-GyuRRj`g5TEg!l;!*N2YF_l5&pgBuuFzW*5%SX%"
    b"+w_AylHnnw2=_MG83rrXm9nr;tlJi*8<kxP+Veb;Q~Lx)m5GC43uVA_30Hhh8aaZIzfxg~Nba;pv3&~}HeXFAorEN^E0"
    b"`qSNi$&n!$F>U*A<MZdX>k{m1${_lh{rn20na5~g)a<AyTdwF($D#8B-NT>g89D%8Zrc=Qe;;)G=}v!O*v{Y`e~*!Cdv"
    b"Vgr6@BsavYC2Xcd;=3rxx*Y%)}}}IjxnABPWf|T*cb11}Eo`g;gatkGSSDbW7;B3>YU1B>pZJ3ZDgI^M^h4M3&5yl7Sq"
    b"uksLmTa?=VHmwaVVv@fW>R*|1-9!;PhcF&PcKkkYG&<5UflrvPmdikN(tM}qaYU;gg&RL%WOVsIw{{ATSZk;exKVLC5p"
    b"8e!IJX70Q+}h>)o)&wTCiDAq{bf1FP0Awn)m=r8o0LZ97)@z(J4T~E`_WF7r32U;_R@z7*7`w>&|2Cxvn^;ss47l~ZC%"
    b"jJx<DD$GYf02Z{3Y~WuIaweG%Htv#?egJD%&wCb6$4o5T*cqq7$4c&;a#L{mB4%kfiy^24|9;RD!*@D`ya$fzXx5W&aA"
    b"1_PzmSg`N@10jxjVPF0SER-bt+~ryNxy!Tci_uYtZOyT-Mh6~?YAU8XF<w!$fN=-*ZJvvO2OA$qaaxF}e(HMSZ87PKSs"
    b"%yu`sTIdXy0P=FNwC9w2$2_bYv(7qZI?;c5rZknEqc}k*HqGeyD+J-eV6e4%BdES-c&9dMJ=!XuV2jXZY6noLXwet#_c"
    b"=(ZEF=eO+gNIkxe~9nk^DY9i>Nokd`%i)6cr_NUcxxervF?Kpj%C4Q+2G?Ky!_7k^CRUs+z>YG+AzB!T0&02l#)aG*C?"
    b")OoT>@&s20Be(L-Rch96n1wd7It?f7CmuO+=-iVKXIe};x+b5=cgR@vWE-QI(em5C(rIu;iAVZ%D9}F?TA+o&LO4h>B="
    b"(B-GlqcWf^w)p#HsYIWEKL()N=E`pX_h_oD{WLU05txN)rDhLRFrXHGrbD;1O2w@6Nc)VCYxm);e(k3G_lc5Vxw1iJu+"
    b"mnoXQv8~_K|Gr6X5&PiiqR7e89?^s~6V`2tG@OB(%qA5a*$Ks!{_8b)2ysR<wpE*si@!$Hw&&u5T`a-LWfE4O>a!g%w)"
    b"L9D%I6@4EEKKSTrFC={JD?j`bX%N#1b`j^%821wRG8}q4h=Rm?gx1kma&TgEH)zGZE01AgN2RbkwBA`P~TXE9kOmk1|Y"
    b"BS(HdRs&Ts9b%3;u?W_1A^}Y8!=;G%sqjYh8%P3v9+aNt-yfNGn;xbh<C@7>Trf5k~Q{FB@haVEE`7E$eU3naM!}IpB;"
    b"zfi!Mb9aoL!M(gWQn3yQq2f^zQULsm?JP(MO_Y2-!3N}r!1<ijBQaJ^4;AYAlrt4d2ZoYq`!n?$AROTtp9%g)AWbotI)"
    b"BM^kD=m$;h#@FN-L?Kx`o>L=ClfRrYhngM^YZ9!i*6iS`)}WmvNjmPn%AnG?`4+NS+x3|@Uvq~5FdVja+QcRTnx33ft9"
    b"kh6Ml+P38&#2%t)8<*oHl)V0Qx#yo=ujeIvUe8N-uID8@drgFAd?a*xO>~~9S?+P3lJestVYr@`^wwK(6t4mzyY;r%xl"
    b"ZA*g=Tk^ITNUIZKg)j*_$|KcbQ^m;j&zTkz~uh{hRQ9`?vYHA3!5?S91!eiFX&5xs$7eS8jz(=<es-k#*v-^Js+bs!ln"
    b"*wpI-LC*J{=Uqp_);!mW3Wa0d^OZgOVRix~uX^-Tr{d&T^O{D&+t3P%tiBjFwAnimn)n)i9L|3Rnv%mN`&XILOn__ig*"
    b"hM75lEyL4W#5xn)zDobO#5^Nl|`5gVJ#WuXhx`5M^J=e-i0OJWk;IIUPYHh=v-fjJw%kfj26PC`eRY6BO-qsgvecLP2{"
    b">Xa+g{Yxl65yt}UpC!y*gfAbUJLtcHDj?3V4lgeaNC!p#q*sI4!^-?(dcX_LQjH{PX9{?^@uHC|c%240-mbqNePj5%C#"
    b"nCylUI@j-7v9-YKfyaTjca7=Xt1FQ&5LoD0C9teAC>g55zAi+WJuo>kht?f^h=cYmy5hu8JKW`btT|6)l8JmZAz$>A6+"
    b"OKdz1^s*qK3-{U52a2x*8+d39Q)<kb8}ewv7y;_*;#b=v=!#iGA(*BzEH^I@hjG;#|8vsiuPTgs1vpFIJ{WO6-|%>3=$"
    b"HG2wxq8!JR>zwomNU7HXKS$#bB6F-aSA=b;RhU&5QApc?$Z9^4Qiqw1cUbg&gsnUhPPUr}7Wb#wP{VueQj*~su)J(jl)"
    b"F?X+y@(KxZ9lY#ZJ)3xj=>KNUJcaj-1>sD7-5JJ22G?L1z#MqT#sn=DZu7ZfZeA6*=6N<#cq|u<#V?9@+#<)T4IS6DKZ"
    b"_V&O=sX5qr5y?jb8W4_OIgTWOI#WJR^@x0{w0Xd&z+j|W>7zRHi5V*+9Jx&YM{UvP>XdgYw0`!cUtB0*b<_7vq59X`+8"
    b"nTL}QSA`sCcVaEV42rwbnhf<?eeRofLwP;$IPh%edzI$pigQ2av<UQ^;yE^qNK#8E_&tm$vj-+e=FnPV!$@s=7^%(Hd~"
    b"3y7_n|mlajFO+UtOri_2>8nY?(*<@`-@<x0<0x<4m$$gSTq>Wsg-X3PLOJ*{1qil~`9Jb9d8GbB|R}^N&@Kn$3|jo1?q"
    b"goOujGqTIn`EcW7u3)hxr>ThXWsqK4kWbLtZO{L5m6DH42<V<&1I4XZH9NT$rWD(8g%FW(6)IWAl*4#UXD;oRc*P_%yv"
    b"M9Nx?E2;$tlJt$9-aHMiDDaPlaQQrZ~IbnkNeVokZvsZzMz2`yC*(KpQIywk`A^X_G0(@eAM{<KA(x%s;u=U$kc*5UWn"
    b"Hj!0jcvb&j3R^K<60xfJa2TSc;^e}oLUvbRa7xqYXIhM3vSQA%wk%z0$ae)BQI7&Ek(;RrcucPn6wf!lEsmSmlA?ULG|"
    b"T)A3+>@m8XaK9CG3!r8RFU^<fIUyYUa9Yx;_0o!Ud8M^^A+ZP9BxW}pP~$U?PHIiChEVUmGyG*mcR>b&!o?H3`w}L0bx"
    b"%7$&Chy;HUh5jtpk)uRNt^Fg~G2(JMMPiY45;OUxZFlim+BI?)!c1u?Ss43$f=WeLu1-3{%7PMXgrc&wYo~-90z7FS?s"
    b"A;*j2SM|#s8nU|;oH?KXYXab9U0K<j6dt&h?Ju#olsmQ&yN9-QpA>EQAw<SmXe1L~Ie}IQLe}IQLe}IQLd4PvFd4PvFd"
    b"4Pxf^>=17Cg`!Kq-k@csDD|74%|`^Jw-VcJTf$>08Vg01>j)J!gJ5?c*&HDs4sb(zW+!3rsd=0K_24dK_24dK_24dK_2"
    b"qg^aZeFAcZH1nxZvDTZ;A+<rEzm>Tg}Z9W!?r)p^C#Yq>v`v{1?f)YNNB#r8}9r(Q=U)*UT90xG0l(}dNM382(#ny}h3"
    b"0X_Aa)x(<A!<N;<mL{vE$!b}$8l?hiDj-W%OOw^o@@gXy(6e-P$f|6|6fG%gC-k5RUEP3SCrQ<-CP66<)bJEvP6&e+!W"
    b"byqViIa!o~Lwt0c%0+3H2w$PiVL(9n<hdfoFyIjS?vGu^lx~El@pB9Hb1-J8uo0xSkszHh_1aB!3-KT{r`k-TrVxTZ;A"
    b"+4bk7m<TgSl@rQf-;U0fT;tzE9R1;6lO<wHrpr(|rNlD2ONF9bZ>1RQ3_SE@231k%6<t9R&Mz27)jzpmTg!l=K2XwS1d"
    b">--9cpSY6AKPu?QJ`vwacPn4k>p4YFUhvWlo{?|PzZ0?amG6X==oE1hUZoy?pg&0_6+0<3=!Wi-3j%KcfH5E-s4@L@vi"
    b"r>ug|it-A|*pskBW!we{>d=XImuMq`lHN|4qllGPrw6LLq+fcWm5V4Ps%iS6;nV-O<OF~p{q$c=G5kKqW}LezVYBu8=t"
    b"^1O;CBt$MgBYuu489;ZSCV!nyv$#n=_Z;RN9w|Ix8U{o%NyE6OVcgR&k~EBaoft`-kO52GLl=U2p@F)=x$P<-p-P}AP&"
    b"H63P(4uW<PXoW@kS{K6k1$md{MWWBq>z`)dJO@r;>!h{`EtF#sk9e+>t=x*rq`Egi3z8NSO4+todVv!fap6e%m|6bC#-"
    b"^AAb6w!ySK@5Y8(-Boz1u3HT|Y{DTDgl#u1197@_=+TXqOzkA`odl?@^P1hF_K8l*~i&?&yUv-bZ>K=X7J?dXf_LI=CS"
    b"V0=^yuF^yc<{md%ANX^J9V#}ewcPPdRc6<E~UDA&IIUp;F$dvJh8eRd=vG}^?VXk81Tk8H@2*I(<F#LZ0z#QrtoyidRh"
    b"$+x2A{dgxB&HM}^tHnEV~3;q;N%!yAGELGXZ255a8CBHSrOYl^lM?IB=(20R|inf1KJ`HA826F(Ec<q6Rfs!3?=>FqWQ"
    b"Y_I%+j~pM@3l7g{jAxogNxV^_ZpKk>53>r|QolX*8(-NnbR=lGt`vn7#Uu{pDoGs572f+kB5Eq4r6PKYa*B=&jZ60(34"
    b"qiy-V50EGX=^gmp-}mliTu0rl|+cJ-=-_6uhz*RfPrFi>kuHw-;4~9Sw8+bfd&~g>Ss5C6$THX0|V8xIRda%qxrES>Z0"
    b"m$Sc<e&)=mS4(cl(|H6-&NO#I#`Scfleb2-4l})98G2b()d}LI(l{rZ)rCT6jN*3!~IF}yl9nojKqmO*Kom7v!{=s|Cm"
    b"2hokWYv$_6Yi|MvHntVoQfvr|E1zM^-cbN`^*1t+hnEkYkAi3TAp#Q;!&Or-hylI)u+8zpY~mST73<!y$9FdgX8bu(p|"
    b")Ko1^r!5%qNcrrb6<Hk@xJ_Ix+7XPY>s=i7;$v(25-(|xzXSH33+Ih-ewOYWO;-+3ZAO(gde&G$@s<XfrP=3*In5(lRF"
    b"G)fNVNgOo|vE?%IavU%F!sD&_({;U7f4bnS`qOovLxgD$UFDli-|YI$Ztt<~-?8TRta#5QxIUu;@Xh|tDfrH*XrUX@3g"
    b"5W|@3{p1`%nI6k54v!jtYd|xrN`kh2>j#y3b9R8zx}O;nXz2ZGd?++v}#18(kF0;qN4;rX}RGg7@lL^3;|*wdK1ml<&G"
    b"w()81nqN&lzi`5C09Htzusp#DDgnE{t#JQbIItWr~eL}hU302JDJc%{0!!=D}YJ);Gt-&?7uBju1TV97-UWZ#|6h$q!9"
    b"m=gysHG`vc_Fs9xh%E!KEA!qWvPGnS{>g1#P2`LTSWVN6Yljrxb_{~YrgdNeChA`!r%GA@G6wQ^M$|1J^r2{@b}oq?VJ"
    b"7G=ka?^@%Pv_zGn*KJ-5d9ATYjjYrI#b@tsrSJEz8XPL1!;VSMIRy{>QeYn!VVzO%}=P<sEfe*f9N+5MZ%-|X+4g3nf1"
    b"0lwMzExdgHP2Ydl%(M|+m)sRzm)sTjJ0{tZyT0o{D?<9id*#8B+mBKX=Vqb#w6bDu8Jf;3D}L99k{Z7j`2GpgpT65mq4"
    b"cNkrczSN*qbr)HpBgH86};b)ZDJQ66A1h0ZiG{x>8=+=^V4>bIcmHh-0M;D#=*=XnfZH`rTjF@8YlDy+FEEd^bj@m7Y7"
    b"%N8MWM?VO<thnx^^DR)<}*6K~>d^X(mnYFsDcFcW@e@RrkJ`>g8UlQeJz)7N7`PW1>`dgw}{f=(?r!@C(A^cB5#=qo@n"
    b"_4G1)Bh=V`)BU<f6m?h*WB&(pJlbb%Ig1;i=97<qW@DS^JgZz8_@rfs6A_cO%(rAN5S761^-h=!Ji!k|8qydf9)uEd`5"
    b"R%|B~hb-$L-8gp_~DnPV)O<;?h}+#R2}JN`L$$6s^TtpmPgwd?wetag2la_w6$-LALQc)MPgQ0;nMjkoVbLHk}5wCi)e"
    b"+rAeC?OQF~(!+-hvPocrR29{LQW5F2w?Rui_Y~zc7U@*4VR|Ggo!d9W{G?QQEnNIu-ZZS=?C<i&{vIyBvtHFPtz7S{?}"
    b"kzE{m=6K=XVZ0)&j8-m-fx>-)#O4JJrrMx^nnChbXT*^qo8DNywHi78<2T>nL3pwfrz-qr8#SJjpfFxwrg4WUJpPReMo"
    b"AY1i~69;5UUUcG_9(4L~4qWdP1bqMkD(pxx$*X(_2BTFR79f)hK#$Q_`d;FCn8P2-3r@3b9Py4{uF~Q37S9(G<`LiWhP"
    b"cTlfr^#mHXCgRB1Sg5$l3>qNaD77U2_<Pr4n8(c(lD+BOA;~s^#CoNhHU4l93jJb$QBPows<14jaW~D@uePjy`IqRSYf"
    b"{(i|kiPtx$VB8oAN>;=8@zJ(a>Kn%l{CxL$C`q&$r-6)*mjE`);U5RULdJi`m296E61hO?a=uSh~9LnqR)M3NrWsqeYK"
    b"23q2&KMEc>@%F6Ny<7<f35E$)5-dqWxu>BdX(&Cx9v0!fBx#@|4fL=J?{u&Fl*FIt?kV);okAP!<WJLf3g<#QjX+j^P_"
    b"<WoP_<VKREa-QBx@v{&4nV5qqM#96B_sb+Vwylhd{gEbv39wA$mgf2|c3To>6blsJF){;NBl`_evf`@PRyI-k&k=&zSf"
    b"2gq~6F>`T1+)3%+jKtU)|JMwR2tPdRPgV$>)^2paS^4U*(2W~1Kg-6u!C<wV<%;A!WpbV_JfR@8O6T!LP;YxxppZ9!0;"
    b"9=l}oac)Ivj(aKst1arn9wn>UsM|ev3MBp>8IREnSq|3>Jw^Ds6QcoLXT$0_>4N<qmIw0V|hY!PYph!{=7GUy&b<Ie2>"
    b"60-p*P|0pA^S3GI(dI6}^LbAXXGlFgstX1h+?xE#rFESq&C+ayF1&qd%SV2@#E(ZqWU^H@#(Z3)(se>uUP=iRwp2?hz4"
    b"q@yP3s7X3%O|T>#=T01lae^i3Xh}L+l8%N6mZU=mL#q)j9OGvj1dR;G__=W;V}0qdzMPfeNnlShyWh^ibEiAt_Is*NOA"
    b"iP7H`?F4^BZGia`;M7coE_^4kDwZa_G%_4F$xpM7T$8Y{48$Bwk9u@lpaF7|GbLjM%S?*spBWxr_K20u4x->Ru_H8ZfS"
    b"B6(1KQ7$#UrFiNnRU@gIJi5M3ro}TS=!1YWRB#D3|5l8#%{=Kz=0Z9s=-93d4en4oj1MDt{f#)uWf#BTe+{L-cx&18=1"
    b"6!bapg2(e9*9w{KtZ4|P$f`yvEh)RPTkG9LmWzoLkV%95C;lzpb&>OvL!c545IwKTjkbIZo6MWG02wpiEn;qJ?^p?GW<"
    b"mdz9LicC55%ThP%eZaAC$+Lt@aXj@tH>t<N)C!>-%GgvFmfj@KXC^@v1+{Wc7*gX#CQH2j-~vY(z|d;YeCP-#n$lkYAQ"
    b"Tm9g*EqIIFx03a9F@Wq2WHICYv<<)d8GrZFuYU+khxKnk_%DLWzj&g52(5+(r_|fcPjfdR<i)oQhd;dVKZG>?Du%DWi("
    b"&W&Kac%%SF5;uzFV!H=&>VzZ~pvoOUU5%e!s}z{uMp`m*|bZM(=5u;F<6bfh1N5k3c?d5gFs-j+HU$SM=JyM6drndi)i"
    b"G@%KRBx~}&W{<!eT#rNQU-143SKQ8@K?CRh0;OD1(#-jgIIQ*H;@x_JfE1dxU5<cMH(+T0R12mMvwKYGWrrvJ1+5C|HK"
    b"-k?yW7v3Nc-{X*NPOWfVwlDs$)RoEnpvNh=={)@`tA7@IzJA-a(uE5T&^63H#r6KA4(Sek|wo0ESB75)mLe+SM~gu{qt"
    b"9TzpUrS9ba6!9%f5kG{H9;KV_HipXnpT^qE;}T0JE;1N_ZCKk~7W^TWmyt5^7~LgEDzEbd_%N-0`Xw54cFMNLvslT@@T"
    b"xsv7wXP3nMV9eo?3!&V1&Eea&?5*=_{hQ6-?D5I&c`o!k7kZux{nd!-$9p|i^W%LQ2>tk}4V5wb7n46i9p9ny^&yzyUG"
    b"Vq0wjVz`RPcl8J@>*S^UiCpFAi}3`0XQW_%B&Au6McPBWK26awb2-W=#5G)-Pszbftm)PjjEa|K#gmW|MGT|Ktn4q74^"
    b"*v&%P|zS;Gg-M-oVpVG(w<m;bu6#gkk;X6kG-&zvD>#Z{Y@OkYF0MvJ}uczPupuhjd>02V{@izd>Umi*AV*wD~ql6#1f"
    b"Pcva{Ai(a#kiUF0fg(m*g$p$e*nP-*8G$!_;D7m+Xp_O5}ybFxozCjHC_o{nzKNHec||K^NoH^JAkePJElB_VB)JJ7(M"
    b">1iLdtX)gK6lq|xm%{CMp+)Nsi>1j87x8^<?!-!ulO^$G2+#en|w!%t}3etX!*02~7u1Mm)%ke(K9orky=2zLMYZkDaz"
    b"_<W<EdpmIM9S`8y7%>DhZzTii@o&w%wTHL<KsYAQba%$*%U)d4OUaEuPZUp(C#ok}u3rbae>`Z>K`tLRRdBpQ732!?;u"
    b"lu)S9#BTzu^ILCHazJ0DNn(LGCHfRnY+ZV9u*%6XXta=@>2HI(3n$^jRIlI4W7m7P+04tlJ9Hmb*ent~hsk1sKVNyC8R"
    b"-$18pTFGz0e1-$Tm$%$9_xJnn~p7fK|a#Q+Vtl^biZwh$54uNuk`W`Xl4)t>6gMXm~>>71@3<Kh$1M4>R|E&ur>>b9Rd"
    b")>7@+#73Szp*wJq5D20EK={)9w;08Ju&g#ogCh8xR3pGuga09dk3CZ%!a+NOu{fLCt;C#mkd=emYoED_;~fBYUJ$99QK"
    b"-|3WCeU!X7KvpX4_BLGCf=VK2JRC)vh+(S1HjH}pmKA&*bW!_}i|Hp{b<8x)`H@_<z^3t@uCqNewCaf3dyIo<la-E!Mg"
    b"deg11+by^5*_TB$71G`NoC{zlb=;Zy>aKA2qq~Q_yKP!87h)5*?C0)=vNRTZGWq1xTvU7gq31tv4iA@M?t#ml6odq`M|"
    b"T%t^C)DYb?aBXR+sUrqBK_bEDkK4e~3g?JW4^@<L$~q&nkgs7MK#v5=wo)9iz-1m>iiytBAh3yPR;G=&FKyb5{!n^<VP"
    b"uzZzIw=2LUoVbAOe!S=T6qJ~SdP0YmOdZ&FkW}NyQ{IpQkoUH#*!mC;}w`x?3OUm_@cWpJkAL;Xj8rafp)af1^Z#A@CF"
    b"4;{-Um>LVssx>usXubbZm|hl8{U^ct!zdORrAf=z@9M22Xk)#I~GadcX(&vJFC32XrF-+<}Vh9S??W9_a)RHeOULMSby"
    b"|l9NW8#2E$7|W_<nSt?Dzq{^HZK!IrcX?wL={e2&EDxb#)oMSy?IRqIf&i}v!ux$D57H-=mCo*1+Y>>0=z_}ZAxOKS-W"
    b"-dQgr)OmsJhSLlFGCYO5IEP|A!CY!tq49vc^|e9azU5!(?(P7>i}yEHd1tvtRZr&+&Nw^3Er)v!v#)Y1TxE<G#(7<p4+"
    b"aT_307SH3P{fZ9NZS71DhMxMH}PBb%;Z>X<{@Kdw^P*1p*Tz(-Z_kksInv=VH7Tcs=kmPc_l1ZP7Nk6)nnD9n0oo<c5i"
    b"Zsa3Rwnz5QOTVVFcj5CM*c$-b-uE@6YMaIS(yVwL*Mr?Ig=bn+N?I+<+H)zEO=GgzMfz?FuZ9)KgtX76{t9|jOb~!Jp2"
    b"k?WHd9V-~evGNG?Z&!1KYk_-qJLq_Vjb%_bl2w*xD$QHls&<w51X4<|Gb`ZW@?z+tooQdkImL;^(C>|@^tK1pIb!7+dO"
    b"Ib#LH-Y=IVZ42K|^T2<<0jR#|&{&fcK+WcmhS_}^-r#{g|F&Bb91!e&>T@QJGDKH~$9ca+S8D}w^#_sg%wTE=p9ugm|k"
    b"=U1OM>!ek(PU`w*cQ>q`m+3-931_B4`o{af8FsT&{CFQ#MtSMQ2l<|OR5#TXMbDn=nqJ4evhVmt=-c$gI*pg9Z8R=RUG"
    b"u+nDdB|Y8}5r*W~^Y8z1O}7eg0KAdfK@PwI<eJ$`I&_u*1{SErM8x-I0UoL#q6~6{eF=Q{E~RuMnE9;i)V_)ontQE!Co"
    b"`3_D^u7S&Wx_k#RpC;jS8+unx{0xl~UkoV-LPHA?ilSCgT_}JJ1WfeJR3jbSo6<SGxsV|BUs=laWQA>S+N7FRjXgZZi="
    b"rAc9^DPP=^|3Ykzk1Znrx`>{cYG5_FnMZ93Ah3kHvWTDz;{-8XZfSXzuYgEz%_?k4)+|^WpNW~_^h*6afOEvco=y5^#7"
    b"vB7e)=N=2<<kblBI3nf;V_wV9DJ&0I>E7@0*&x#)n8_Ab0Qo0?1W%H``%J%a9LBE>U<k;wY<6j2$zM$zSJ4}q^7gn=qa"
    b")jAtez7pIXa0#sDONP43Vx3Ew$EAcp(~pkj)`Ap58&?x=q~5FdvS*WMT2bzcU?+40IZH3QZuGRC97TCKzr|tF(_>vk)h"
    b"<M+)ivQ!Yfd-r9vH1(D8eE29WIwzUAcN_Z;bxNaJMS`GPEshB$!)fInZ65Nwm?kp-Qv3QBZ$h6dssT5j90yD!8X8=fRB"
    b">#w!cY?T0(bh`EUJmc?!#{A8Wm{B~f=z@C9wxnWjt<+6Q{MM0=s+Daq^c4~-(qCnL^wIHPjDI9pi^K|896a;Et@34c}{"
    b"fL9;3Dqamg5>TRmvtRN?1S8^Rb7FCK%tYdcd-{io>M)id7^tF9L`?IxFhX)An-uY32mXPu#IZv>2RfW)wZdP?2+UkXm~"
    b"+(PlNU<5O^4<5~$q<+79O!`8lj5SWhqx(ua18tZMk_gyTeGmxI|e&5Nj>Xr6G!-iziNJ<hUh_MFiU`owp@8w0&<v-ZEi"
    b"Pzz$G6mMR*GjC?Tzql1^6kg2;+IiV;;W51+ki)ZPDDpOUy!{8)_4Ol!i`s90;`g5=9i8Ykao%$6$$K3!!C%Dq_>JGAKR"
    b"%-m*K2_Ao+t2~Cs5vneq;>P_upDN-1ija6isIl-tz1o9ehteey3lxnxqt&u5wW|P+?>+voam5OpUp@Veo=;=>!}M5)2c"
    b"pBp8Ljb%@<uKYEycQ%k3C;0;faw{j8$9tb{=@<9B!W|~gpHQ)Q1rqk*UapZ;p1kNoJ<zSFtm|!KrC<JaJuyOYUTLxftv"
    b"vZH*ZsC|A*b%}R*dJ!~1EI(Fs!To;)$-mCL!;Mb*Q&3`ddw9}XsoP_eF51nrILNEO^VYXl&zg9i?B73u-3|=;L%SMJa!"
    b"wC(53K{UvPV`TTM2VWaCfa?WOs@yA#Vn(i*u7odr-agApE!uz2=Gt$@jrg?$lQ>qOU%r%>kIY>TEl8WyR?@E$1kKb1Di"
    b"EMca5xRA6b*EpCZjQ+GNVV0x#U*hZHg4G1u8ws>k97Tw;Q?1-_1FVM?Nv7UV>eN-^mj^;2YwMctsOT2bxX+K-pR8$K{i"
    b"eiMRv+R7Z?v}%bj4CiG^7)dGBD^2H1Kk_7hB-dS`78>5c`e)>SJW}#dINRC%1jCzE+gmblI9_Zz!mrB3hMQNOaD5j1|c"
    b"7ni+~OMm*v%PRxOQbo#$}<M--M=NP=D<NR3tY(_NPQg3Yg>TI)2(5uPmm)Mh^)v3uXa+`OiFefK}KMT`Yvi>5zqBf&%>"
    b"=xtU|Lm?|tC@<H+rC$J^%s|CY4>lG?|NE!w&a$ycwLN1n`+IqZfB&T+<SAkO(^ZPF5kL4+}m=0w0B*VX(@Gbt-IIIx_g"
    b"VQd#=L7!MjQK)6n^HIl<r(#pol+#U<VrValpLZX7!sw&2Ci*LNd4TsJbVq#qcN^cVxPhCPby8%;uHlJ-OOTR8@{u)ia5"
    b"-^LrUl8>+pwbAj?#=#vizx4}o{iGv7eBsLXVQ0~FnwK)@z2!r=#NMaxoc2kYYqaHvIdE(`^5%M0Ps2KmW8g7j`vm~kN^"
    b"Oax;hfEwMUk(9w(ikvv!#wPdmPp|j_d0}p!I~090)0k2;13ZZAkudOgx%FmngRtr1-;c_Ed)Psu^Gx2eu6Cwuei$pQZb"
    b"l${&6wRx!9TP*P(Q21*8IO)2bcOOkD^A7LI_p!!zdPl{~@I0-dV6pv<EDumYSAr$V-%}H6`rC!(MuF70+whp1ttcE9Hy"
    b"K0L#%dKjgkl2OQR8$Y5_?Y3#G#!6+RerETFv?JL<?Rj}zz2BhXFan*rN~DUV$?w5cC5dr8~46!wW)a<iy-ywn=bx7%{;"
    b"U>Mt@_R<vq>%#|s=8=r##F3Msk`g(so?lTzf9XL|w4Yk}7TZ!e1{F?@bqj)Ng5(Q|C|AW_t*ux5j8`5ChXW{*tPVnAJ8"
    b"&SJWb)2$&V>6efuqQoWSuSD9f-RuAKR#s&%ASV&>>ZlMV!9Mn4#$0VDYi>zb-O8%0JzWt(_TQD*V|iuk(S%`DSXfO3bu"
    b"Y-xY<|$6_LEZ<!;CZosJ)i{Ynn2pwr;-eZ6^DTTnr(`N*Y#kOXOxt$-dmhj$}-N)bn0Rw%bZl{hftmU)=*4gWnkAjRF3"
    b"BhTj_d5)@JtQ*>{jT+>3vP`~m1t8k>SGuOoHz%7;0Q<QVbBZbeVTL|!&GDaA)5dG_mUNq%0>RVoi2N-w$h4&W^$|*WBw"
    b"4`NN(lRWe@|A5D*=)~$83eVx05+-xs(T?Egbc@`%d=EPXcPv@nf+=YL{F$bq4tD&kj$>-opYtDnO$~I`=TIF7^vceR0="
    b"|>XSKlUf#N{LJL*?Uzn&00A$&r`OSaXZb{~5FMR|4rM#&yYj^yxybQ!3EY#FFL47?I33e;BSod&bF<2=?Aj1z2l>FZ$V"
    b"a_GKXvz4JZi?QiodsnVqZda~dX7aCu?^#(p0_$||cbt&xJI3|Jgm<ZK<@n^4FQN3s^h3)Cub(WWdp1AV!?7VgB_a?!Ax"
    b"s7^xPtYL_3Uw>xc%1DZ%h65)Gw##In$uoba)U~_&y8aHaMb|%;Dq5zvVCg(#OB`FaNfDDDNN1<PYBaoB^-*-w@tYfcTv"
    b"P_Z-?I$d8P{zhn%ycd;LtgZ%#6$Y(<NWGWwtp}b6|%6pW`M=q4V<U(nFScEW!Lmb3yx6ep&<!ul=A$&sR36T%i4mTJxj"
    b"Gu7q@fO9A8OHLn<#)QC`s|J3&0qqRCqzEnT4O-X4>|ju2=mO58^$L%x5l4xIk(0;3=^y*SQzUe4))OY;-mFF;OUm0y2o"
    b"+r0I$Ohtxd`L$7a|4W2llN2kR8UqKX~57n1y-(QDRi_xBdsLp|+&Hn&d{D5=9g{I`ywHn-o`Y`>5CB5d9(-blTBbq4i6"
    b"gSHR5CuX|47sM`v5rm52X1`2_Hx_}n>k8Ix=BSIeb$A}sx9#Nby0<&KEeyq%#7TeIaq4?7u}e&jCcp1B9<q{aCEiU11V"
    b"S8p@V>WaNhnhP#~{4p%^=*o_G6bY8R&WJLl{16i>`WvRjQrN_Hn0kL%}3e5y!$>@ng60=F1uE^4`TIVVQSHj(TZUb=l0"
    b"?%{vDwZr>@m=MXslR6cMRAaA@7!LzN)dqKT@E@OX2tzM%qLKG)TZ0$6oDo&JPHpwDjbrNi9nOP95Y8f^QV+AFPOjko=5"
    b"qefah!dpgYLsE!d|y;kLEQ@qXC=m;!Q1=rL7cM^%=@gwXhNb76MSrT_K8T%J~n;wI#DxNpsn#{_Iu%acxQ``2Yod+g5u"
    b"ji$UqFaSOT^6->gQwJNb5Hl~TKN<YTU@tl?6x6BCp)n|-e4MM2GrHS?G|#v%6$87ib~*2{@GQqRI^w^QYGe$p&mat_KV"
    b"IvyoLmn#v1w-O;tN`y+1`9v95eHl;-l(c@MY-Sj9iiWpTv6_En=f8N{{$>@v`k9pG^X6@J+b#R6uQWAOni?w2*^_3rJ!"
    b"w=KBeW;ml{OMwZEK;eHQ&~BR-)-_x3<3;zq{b3?h9__xukQ!%@Ee=boOm8bI0u5_97hfFD&z4y_a*0Z&^t#tS8t$hcRq"
    b"87aT6XMLzbGD-KXA45f~l^q^yr(>A|8kml2;U68UkByjgT`X^qRV(DhYiN{%dMj*LV*&%GDnoGQPEEWWZ%pV~>MZ&K#>"
    b")N;H%rRqMpMyeJNsUF#l3EX|Ym}xNZIfyesz(ySeCzlu;8q*gKlL)7$9}ZVZSHG<!Iswh9&Ze{&*bDp``O?hQ~xDJ&3b"
    b"eZszFp%^I4#acjIy34bR)VPm2h7ik?$Ehdjp~MNxUp=e}({8IuEZ1m>y`%OP60<;3GWdroruw9mwHP9QHb+zMmz<5PdX"
    b"|NERuDYN_fu@9cbKwit7Y;v&(@VRZ~tU|=9X?2tKu6ng%(P6}dbUUTBC|k@dV))SZJD`i$_H~OwAND$<zZ~QrS6PU?`Q"
    b"lT!h5|U@=yus<@vSl@Ps@qw;c@fVuGC+HyT7yT=)m&Gr$(8-XMVPp`7<LyJpS0{yPYp_9{S}y?0a;a2QwU8M9^2-Pvq-"
    b"b4?R=An+h&4Y9|#;>*&5FI-uc^YzvAZ1D$foy1?>;=m}-kfQ!-I82ycLzb|%yBLT;ifsldt+L4!64!v?});qgHEFMkA6"
    b"?b;Uqj5pFTF4$&t`8o3@LY)&H<VoE1*aFhzTobK#L%XXQvJzsudr=wJTbTu418aBF3s_65ZtpG9u31M>|WwB{#GLj*<C"
    b"*i=WT8whi9IrxrKx<{9>4%n7Vp%DRSemZl)Ycb=SX}rrCJI^NJtWO_f}1a)Ewifb#~akQBK!a$6X+w?f!_^Nl?M+qQQ1"
    b"ga&LjM`x&4{ja*|dDE&e(%0B#Yr6c5shOcv@>ZIk0f^Rk8*d7<5_9WJRfD{{Y*isIUm@t~jLMgQc4Wx=Y_~yHbjoLx6@"
    b"~J1v=r4cA8$=>bh%0E``A5R$1~p_u|KSl-_a`b%j;wQW!mUBE+%0H55+&9`N*wC-|YH$Ey8othbk;XkGKBm%?tdx3H~W"
    b"pHa|nUb&h^sBz3_k&%H}}-6OJV*qUo_kXb@iI6mqB6X*V%K#8vXOtItDJ=P}UlWO}{Q_Yl_6kC&oiIl&!$6wbgJp7os%"
    b"k4ed(+8Z~L`-h$Ic=6(BzrO!0_J2g2Aoc@&b2%@7?QagMEmZ&Fe@)JB6y#Qz^LzI|9BmnM_5tV{mZ13s&g(|B3^E+vx|"
    b"GsNWZ|bi<QBc6c&7Q4)MSL1C^#V<N"
)


def replay():
    raw = zlib.decompress(base64.b85decode(ROWS))
    digest = "76ed403da4b10d0e8aee787adbfd12b79f22d52d2c940b8d99fa79164a481416"
    require(hashlib.sha256(raw).hexdigest() == digest, "GAP archive")
    last = {}
    hist = {}
    specs = set()
    exemplar = {}
    for line in raw.decode("ascii").splitlines():
        a, b, c = line.split()
        n, i = int(a), int(b)
        s = tuple(map(int, c.split(",")))
        require(s[0] == 1 and sorted(set(s)) == list(s) and all(n % x == 0 for x in s), "class indices")
        require(i == last.get(n, 0) + 1, "group order sequence")
        last[n] = i
        h = sig(s)
        hist[h] = 1 + hist.get(h, 0)
        exemplar.setdefault(h, (n, i, s))
        specs.add(s)
    relevant = [n for n in range(1, 601) if sum(n % p == 0 for p in range(2, n + 1) if prime(p)) >= 3]
    require(sorted(last) == relevant and sum(last.values()) == 4549, "order coverage")
    require(hist.get((3, 3), 0) == 0, "SmallGrp hit")
    products = {tuple(sorted(prod(a, b))) for a in specs for b in specs}
    require(not any(sig(s) == (3, 3) for s in products), "direct product hit")
    print("GAP rows", sum(last.values()), "orders", len(last), "distinct spectra", len(specs))
    print("SmallGrp three-prime histogram", sorted((c, v) for (p, c), v in hist.items() if p == 3))
    print("distinct pair-product spectra", len(products), "target hits 0")


# Physical one-line replacements in the computational mathematics, not mutated expected answers.
ALTER = {
    1: ("n > 1", "n > 2"),
    2: ("set(s)", "list(s)"),
    3: ("x > 1", "x >= 1"),
    4: ("x * y", "x + y"),
    5: ("pow(k, b,", "pow(k, d + 1,"),
    6: ("(b + d)", "(b - d)"),
    7: ("pow(k, i,", "pow(k, i + 1,"),
    8: ("h * d", "h + d"),
    9: ("b + e", "b - e"),
    10: ("a * e", "a + e"),
    11: ("i + j", "i - j"),
    12: ("a * e", "a + e"),
    13: ("a * f", "a + f"),
    14: ("c * e", "c + e"),
    15: ("c * f", "c + f"),
    16: (" - ", " + "),
    17: ("(j + 1)", "(j + 2)"),
    18: ("j * k", "j * k + (j == 0)"),
    19: ("k <= 1", "k <= 2"),
    20: ("(j + 1)", "(j + 2)"),
    21: ("return 0", "return 1"),
    22: ("math.factorial(n)", "math.factorial(n + 1)"),
    23: ("2 if alt", "1 if alt"),
    24: ("x[t] for t in y", "y[t] for t in x"),
    25: ("min(x", "max(x"),
    26: ("== 1", "== 0"),
    27: ("== op(y, x)", "== op(x, y)"),
    28: ("// c", "// len(elements)"),
    29: ("append(a)", "append(one)"),
    30: ("op(a, g)", "op(a, one)"),
    31: ("k - 1", "k - 2"),
    32: ("p * x", "p + x"),
}


def mutation():
    src = Path(__file__).read_bytes().decode("ascii")
    ls = src.splitlines(True)
    require("\r" not in src and max(map(len, src.splitlines())) <= 115, "source hygiene")
    require(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(ast.parse(src))), "source AST")
    with tempfile.TemporaryDirectory() as td:
        for i, (a, b) in ALTER.items():
            tag = "# M%02d\n" % i
            found = [j for j, line in enumerate(ls) if line.endswith(tag)]
            require(len(found) == 1, "mutation location")
            j = found[0]
            require(ls[j].count(a) == 1, "mutation source")
            path = Path(td).joinpath("subject%02d.py" % i)
            mutant = ls[j].replace(a, b)
            path.write_bytes(("".join(ls[:j]) + mutant + "".join(ls[j + 1:])).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            r = subprocess.run([sys.executable] + flags + [str(path), "--probe"], capture_output=True, timeout=20)
            require(r.returncode == 53 and r.stdout.startswith(b"REJECT ") and not r.stderr, "mutant " + str(i))
    print("physical single-line mutants rejected", len(ALTER))


def main():
    for f in (sys.stdout, sys.stderr):
        f.reconfigure(encoding="utf-8", errors="strict", newline="\n")
    if sys.argv[1:] == ["--probe"]:
        try:
            examples()
        except ArithmeticError as e:
            print("REJECT", str(e))
            return 53
        return 0
    examples()
    replay()
    branch_checks()
    fam()
    mutation()
    print("PASS; finite tests are not the proof")
    return 0


if __name__ == "__main__":
    sys.exit(main())
