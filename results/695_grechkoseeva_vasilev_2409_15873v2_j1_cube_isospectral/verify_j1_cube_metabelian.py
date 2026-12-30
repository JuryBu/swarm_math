"""Spectrum certificate for the direct cube of the first Janko group."""
import ast
import base64
import hashlib
import itertools
import functools
import json
import math
import pathlib
import subprocess
import sys
import tempfile
import zlib

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

SMALL = (2, 3, 5)
LARGE = (7, 11, 19)
EDGES = ((0, 1), (0, 2), (1, 2))
SINGLE = (1, 2, 3, 5, 6, 7, 10, 11, 15, 19)
MAXIMAL = (210, 330, 462, 570, 770, 798, 1155, 1254, 1330, 1463, 1995, 2090, 3135)
PHI = (1, 1, 0, -1, -1, -1, 0, 1, 1)
TABLE_HASH = "f20c6a84b9129ddb85381927bc55522bf1325a3a1d0d448ae84b650bfa817deb"

PACKED = (
    'c-rk<%dX=n5dD{|eI*LN;{KJZyPICjsz*JGmZsJJKIUO4il=Q7Cr*^aiA}kHg9FqHeqY$-+waSdpMQP-dHMDU4R6|}'
    'pI<{WHo)W?8tCPFQtz+k^6%gOeV63W4Kw|<=jgyEKCp)O>^k2(_WiIN`)LsDM%L-$#5-mWGv9xH{1WB(eF0OLP8a6d'
    'OiO8a1MQsi%y7Pit8&O<ck^+S--41$;!YO5ohe(*6C?$nDW{q1Oet@$be-WS@)jJ$x6Qj(+0T@{DW#wnrR0J?n=iDO'
    '<DfZ$;$%6>FUxO4P0-E!U@4)li>>uFQ)^2(nOcj?xJ8oW4a~4q$5DPSl|h7&w(*+=xT&`+oh_yOLWC`;_(&>_a;L2W'
    'q;)Ln(3`4@7q`tLFCd;nro|D@F;h}RdM&N}lzG_2>+4T*`T675O!@f<U(HNE|6e{?^8xeQ{z{z7E9yYg!&HPmp5k%x'
    'xQZ$;`B{E5eWfftnL{$?d*3<V`q>W(FvW(?@8y?7kuPv^c}bt?mwV=)XRqcfrkhW_R0=vXTnHgLMU9$yRi{h9>jFx_'
    'z8}0L(3Ld7QSgoe-fnmILbGS)FRnj{tEnpN=|&1()#(hRA6qbupt8BEJ{_{-eC%!IY@gtEyv{j&1h@AF>0Sc&1-MtB'
    '4PHw3EaRVSl#kZyq4i^9+5id%KireL_t=Lr-5#}uymPbz#@=m{{3z)o9&erC|Dwv+_+0G(oS_*D!8i6hGfOY;qhekD'
    'jxHEIIgAVm&Q<)hHQ@1qKrav*W^9*#PBcquUmNu^qgn5nD@9$R*|umtVlm<B<^8TV6S=(%e$*6CVQPl41-ihX@lk(5'
    'Q6f!)_h>L@*3P^KF*xWx2COcS6y#d-gOaB;2U{BUqhRH1LfSbZdwak0Li2hN?_M&=AqWdKD0eLu%3d+1?G)5Rp^OuC'
    '3=+l&!KEr*q+Yf41e(bh9>AoEZ=2c$IE$p21eq9=8hJ1pY;~`zxE|!Uy>~>V0$nOw=4+tLHg!sJ*2V%-ESv121q3Z)'
    '7r=m^<Tiw+WsU)Z1uz4N*7}1f8Yt7ma`zB|+ul7UThi$CBP9=M@`LL8HCmtz;>Zgs-MKI2hUc)fkLCVLacaezse?Ub'
    '=ITegj_w(47#1XHLetmezdbk!$QOyrXN)^f9hbi?cV@10^HlQYA*>GeHVXm<XUn`iUEw@nhXS(FzV&KWs+IPs*RnD>'
    '(p+*3EXW3_`VqY77xPR4dAdU_Mr$Ssr2svx7J!#&sNz$hQ|dq;3XQ{cm=A`=0Xj$_XSCF#Ps_)~n=kLj7jxd*Cm%0j'
    'lQ>>I`FN4JMk#es`Pe#VbqV=c%%84N`Iz48%Eu~SDj&OLrt)!2YB$bws#xN9jmyW<*D@|2)2tzg7nP4e%g4IXR6Zt%'
    'QTdoa7L$)@TR|GMa``x*C|n^M-^PjUxt-98r{?vo4u?C5t(khCqx!xR*NVAg4OguPa<y7j^Lj2-hq^==yH3{UrlOb4'
    'GkeEmePZf*!926~%8I#l4PStV@iVz|y&uLS<nHx;1mBIg$Hr}4^AEDA_I?!Dplzy2Y0-)G+9D!45nPMOZE8j*UW+@|'
    'J3>DRPEIsd=g<$tAh^(v0XyR4#8$OVIVVz{g%66HatjnTgSvrH;ADXUp*oipt~8*^A#skBYKXuJV+1D@utZ8l#kRtT'
    'q_T*kvkP8DAt=uzNfddmJb_$L5MuF=b9)-@u+oX}d@j_R)VmMqzPv+G{a~)c8*6gp)Gy!*xv$GUY&JK>V)}PQ^xra;'
    'KM=?-j+3NeOSCi(MDZ)PH55|KgEoWSX4$D+1M&M}nm?&2mgPl*_Z2Vs+j62|;o6xFmdJ2j$7`yNmMk2zPqOp^_CXpE'
    'mZb+4DhR9GDf(WlzABphji}mGJyEX72C&$AA^NHX<Qd{N6mm<p0;0PX)ioKGf18;6cl7=KsX{9le8A3N+ci4ym<Qp0'
    'Ukf`x(jg3deP!bhtgbE-UvqhydnJNh?`lTZ!~`+qS7Q#DlwBifVLIXKdA2)=o`+Sec+vP!=RTa7!>;;j5%1L@s;&<4'
    'UJc@N6n(+gu7JCr#MM|Ay5B+TAlRy|OYmNY;E;6)-s=t=x9-4uoq_eZU-yI_-qL5PX3!y_^xD^t15Pvc9vT*$9O9JS'
    'f%ESW`3fQO?~wRCA@T1J_-Y~WFCFqObYMcqm{~)%&H}QxR5$C@Idke}wcck&-R!I%8do=~^++@7X2mO`Zq^IM=G4tj'
    '9rvo6$Hw?0WYo=5fx3Crl}xLfM_kW@y4hJ2Hlc3TE5c^f&0~bym?~XD-5jp#0qW*@-t(`eVjja9=D1v$Hqa|5tzHy}'
    '#uP9OQlc;?W|%qZ6qm-H@lATld+AW+sN4y3c|dof?yxmbx|5hV6B^9?NxwhsXH}xIZF$X`<4ObxXw5=Im>t0&kQU6@'
    ';j0!;7=v2A5^+5&my`o7I=ltQwrLHJtp>8yXSgBM9W7C!QA|QeI_fvT8n`%I4gq}_Lqt5(fLxhYrfA0<$)ND*2BcI4'
    'r<VYmit@7mIve_|yBMbo45ivT7%CgrV<=zNL@?jW6})T&Cp6AgyqbcOg7Xmnu)|l`es(L#&>`@w*lkA${b#$$s(*Xs'
    '#YY~!hACt_&5vIBF11X|)P<t;(*-s7p@Kt$s!3e5(zfE-HtGjh(D`jJIcnkNx1r>o3pBszLd;Ce8F)bV99!KAQX0HX'
    'I>0kby#OXG0q0Fk>F&AQ)2ep&%+WYR!2$oFa8kel3)dRK<v?nuU&pT!dYaWhh2E@e1G8%TmX&Lpv-^`}wk6B%MwZ!x'
    'EVK7mcFVEsPGgx3#&Y|LWw#T{?IM=nJS@LwSZ=GZ{0?FHjlpvJf#tUWd)*DdWQWPIQm{njx}vV$tR}9*igi}o)v?lL'
    'xeHE9@>-$v_CPglyfvpTQW4f7jpKR)cAfT2#UX7~P)OBOA9X<oEMlv|Lvdr4O_EZwZOtY;=|*Aa->~bvdo-PS4~~=X'
    'g>mvdDPCu9h*>K8^FJIAFn0'
)


def check(x, message):
    if not x:
        raise ValueError(message)


def subsets(s):
    return itertools.chain.from_iterable(itertools.combinations(s, j) for j in range(len(s) + 1))


def products(s):
    return {math.prod(t) for t in subsets(s)}


def maximum(s):
    return tuple(sorted(x for x in s if all(y == x or y % x for y in s)))


def mulx(v, p):
    return tuple(((v[i - 1] if i else 0) - v[-1] * PHI[i]) % p for i in range(8))


def modrank(cols, p):
    rows = [list(row) for row in zip(*cols)]
    k = 0
    for j in range(len(cols)):
        t = next((i for i in range(k, len(rows)) if rows[i][j] % p), None)
        if t is None:
            continue
        rows[t], rows[k] = rows[k], rows[t]
        pivot = pow(rows[k][j], -1, p)
        rows[k] = [x * pivot % p for x in rows[k]]
        for i in range(len(rows)):
            if i != k:
                a = rows[i][j]
                rows[i] = [(x - a * y) % p for x, y in zip(rows[i], rows[k])]
        k += 1
    return k


def scalar_audit():
    norms = {}
    for r in LARGE:
        unit = tuple(int(i == 0) for i in range(8))
        powers = [unit]
        for j in range(1, 39):
            powers.append(mulx(powers[-1], r))
        check(powers[30] == unit, "period")
        ranks = []
        for k in range(30):
            cols = [tuple(a - b for a, b in zip(powers[i + k], powers[i])) for i in range(8)]
            ranks.append(modrank(cols, r))
            order = 30 // math.gcd(k, 30)
            norm = tuple(sum(powers[(k * i) % 30][j] for i in range(order)) % r for j in range(8))
            expected = unit if k == 0 else (0,) * 8
            check(norm == expected, "norm of scalar")
        check(ranks == [0] + [8] * 29, "nontrivial scalars have no fixed point")
        norms[r] = ranks
    return norms


def small_coordinates():
    return [list(itertools.product(range(p), repeat=2)) for p in SMALL]


def masks():
    cubes = {}
    for i, r in enumerate(LARGE):
        incident = [e for e, pair in enumerate(EDGES) if i in pair]
        words = [w for w in itertools.product(incident, repeat=3) if len(set(w)) == 2]
        check(len(words) == 6, "mixed words")
        cubes[r] = words
    return cubes


def exponent(v, w):
    return sum((30 // p) * (x, y, x - y)[e] for p, (x, y), e in zip(SMALL, v, w)) % 30


def cube_audit():
    norms, words = scalar_audit(), masks()
    actual, total = set(), 0
    for v in itertools.product(*small_coordinates()):
        total += 1
        m = math.prod(p for p, z in zip(SMALL, v) if any(z))
        free = [r for r in LARGE if any(norms[r][exponent(v, w)] < 8 for w in words[r])]
        actual.update(m * k for k in products(free))
    check(total == 900, "complement order")
    target = {math.lcm(*x) for x in itertools.product(SINGLE, repeat=3)}
    support = set()
    for large in subsets(LARGE):
        for small in subsets(SMALL):
            slots = len(large) + (len(small) + 1) // 2
            if slots <= 3:
                support.add(math.prod(large + small))
    check(actual == target == support, "triple spectrum")
    check(len(actual) == 54 and maximum(actual) == MAXIMAL, "maximal orders")
    h = {1, 2, 3, 5, 6, 10, 15}
    two = {math.lcm(*x) for x in itertools.product(SINGLE, repeat=2)}
    four = {math.lcm(m, n) for m in target for n in SINGLE}
    check(target - {math.lcm(m, n) for m in two for n in h} == {1463}, "failed cubic replacement")
    check(four == {math.lcm(m, n) for m in target for n in h}, "fourth-power replacement")
    return actual


@functools.lru_cache(maxsize=None)
def mobius(n):
    if n == 1:
        return 1
    return -sum(mobius(d) for d in range(1, n) if n % d == 0)


@functools.lru_cache(maxsize=None)
def ram(n, k):
    d = math.gcd(n, k)
    return sum(a * mobius(n // a) for a in range(1, d + 1) if d % a == 0)


def spectral_data():
    data = zlib.decompress(base64.b85decode(PACKED))
    check(hashlib.sha256(data).hexdigest() == TABLE_HASH, "table digest")
    tabs = {int(k): v for k, v in json.loads(data).items()}
    spectra = {}
    for p, t in tabs.items():
        c, size, rows, pm = t["order"], t["size"], t["row"], t["power"]
        check(len(c) == len(rows) == len(size), "table count")
        reg = [i for i, n in enumerate(tabs[0]["order"]) if not p or n % p]
        check([tabs[0]["order"][i] for i in reg] == c, "regular classes")
        check([tabs[0]["size"][i] for i in reg] == size, "regular class sizes")
        if not p:
            check(sum(size) == 175560 and sum(row[0][0] ** 2 for row in rows) == 175560, "degrees")
            check(tuple(sorted(set(c))) == SINGLE, "class orders")
        bank = []
        for row in rows:
            eig = []
            for i, n in enumerate(c):
                phi = ram(n, 0)
                mat = [0] * n
                for a in range(n):
                    pos = pm[str(a)][i] - 1 if a else 0
                    d = c[pos]
                    check(d == n // math.gcd(a, n), "class power order")
                    for j in range(n):
                        mat[j] += sum(x * ram(n, b * (n // d) - j * a) for b, x in enumerate(row[pos]) if x)
                check(all(s % (n * phi) == 0 and s >= 0 for s in mat), "integral multiplicities")
                mult = [s // (n * phi) for s in mat]
                check(sum(mult) == row[0][0], "eigenvalue count")
                diff = [x - y for x, y in zip(row[i], mult)]
                check(sum(x * y * ram(n, a - b) for a, x in enumerate(diff)
                          for b, y in enumerate(diff)) == 0, "character reconstruction")
                eig.append(mult)
            bank.append(eig)
        spectra[p] = bank
        if p == 0:
            common = math.lcm(*(ram(n, 0) for n in c))
            for i, x in enumerate(rows):
                for j, y in enumerate(rows[:i + 1]):
                    value = 0
                    for n, sz, v, w in zip(c, size, x, y):
                        trace = sum(a * b * ram(n, k - l) for k, a in enumerate(v) for l, b in enumerate(w))
                        value += sz * (common // ram(n, 0)) * trace
                    check(value == int(i == j) * common * 175560, "ordinary orthogonality")
    return tabs, spectra


def fixed(tabs, spec, p, args):
    c = tabs[p]["order"]
    vecs = [spec[p][a - 1][b - 1] for a, b in zip(args[::2], args[1::2])]
    orders = [c[b - 1] for b in args[1::2]]
    n = math.lcm(*orders)
    return sum(math.prod(vals) for idx in itertools.product(*(range(d) for d in orders))
               if sum(j * (n // d) for j, d in zip(idx, orders)) % n == 0
               for vals in [tuple(w[j] for w, j in zip(vecs, idx))])


def module_audit(tabs, spec):
    counts = []
    for p in (2, 3, 5, 7, 11, 19):
        c = tabs[p]["order"]
        # For small p the single Frobenius subgroup obstruction is enough.
        # All nonsingular eigenvalues of the cyclic regular classes were computed above.
        if p in LARGE:
            a, b = [r for r in LARGE if r != p]
            good = [min(v[c.index(k)][0] for v in spec[p]) for k in (a, b, 2)]
            counts.append((p, tuple(good)))
    return counts


def run():
    actual = cube_audit()
    tabs, spec = spectral_data()
    check(sum(len(a) for a in spec.values()) == 86, "total rows")
    counts = module_audit(tabs, spec)
    all_primary(tabs, spec)
    extras(tabs, spec)
    print("complement=900 orders=" + str(len(actual)) + " maxima=" + ",".join(map(str, maximum(actual))))
    print("ordinary_and_modular_rows=86 regular_class_eigenspectra=exact")
    print("minimum_fixed_dimensions=" + str(counts))
    if "--fixed" in sys.argv:
        k = sys.argv.index("--fixed")
        p, *args = map(int, sys.argv[k + 1:])
        check(len(args) in (2, 4, 6), "supply one, two, or three row/class pairs")
        check(p in tabs and all(1 <= j <= len(tabs[p]["row"]) for j in args), "range")
        print("tensor_fixed=" + str(fixed(tabs, spec, p, args)))


def orbit_audit(omega):
    types = (SINGLE, (1, 2, 3, 5, 6, 11), (1, 2, 3, 5))
    survivors = set()
    for used in subsets(LARGE):
        m = math.prod(used)
        divs = [d for d in range(1, m + 1) if m % d == 0]
        options = [(i, d) for i, ls in enumerate(types) for d in divs
                   if all(math.gcd(d, a) == 1 for a in ls)]
        for k in range(1, 4 - len(used)):
            for part in itertools.combinations_with_replacement(options, k):
                if math.lcm(*(d for i, d in part)) != m:
                    continue
                valid, witness = True, False
                for e in divs:
                    s = {1}
                    for i, d in part:
                        g = math.gcd(e, d)
                        cycle = [a * (d // g) for a in types[i]]
                        for _ in range(g):
                            v = {math.lcm(x, y) for x in s for y in cycle}
                            if v == s:
                                break
                            s = v
                    valid = valid and s <= omega
                    if e == 1:
                        witness = 1463 in s
                if valid and witness:
                    survivors.add((m, tuple(i for i, d in part)))
    check(survivors == {(1, (0, 0, 0)), (1, (0, 0, 1))}, "socle orbit reductions")
    trial = {math.lcm(a, b, c) for a in SINGLE for b in SINGLE for c in types[1]}
    check(1330 in omega - trial, "two Janko factors insufficient")


MOD_TWO = (
    'c-lpqTaqL>js!2{AK;rjOG(}T8l!5_-LtZ?+m#vNPU2xO7?6Md{OMo&<~P^Z_WQ>AX507c{O=y$IA_jp^*#B`J%eA4'
    '@wGlreSP%yijP#?Z|v7w=R<G5_VxGXUf;QEwDb4-)9Tw_|9X9g-|@QP_vY8v;wxv(uN4pD-J{R;oz9u+t-ij^s~c||'
    't@)w78oyrsE<Q2t9^K=%z5nu-KYQ%%iT8c;oV{D;SarTtt9q@u_U*5D@#v>`(0qN~SF`UmZ#%a}uXes&{oTIKxNVQx'
    '#mz^p_r2Qf9KPG;;_GYOx%>G}yKSuY?p&|G#W&tueSGV#b>`vxZ}ZtT`k4Iq*4~FtaJ<H~Zd?1z`?Y%;=JY3h@!zl3'
    'Sekvzs)r?8tFvp5xel-SX7QU*uMKWEcmsDh*c|_y_0BjCOSIP4m~Z1yZ1MK#n;UZ2yKd78TUT+>(`Vf|-m1sv?|q*('
    'Y4c+LQ`&4{2=2?RHZS7@XLIs#FwtFG*Bs1++iTsz1hx1)ae+n7J#TTb#|LoWF}B8d<6(xk=F}hUJYvS67`P8d4V>Hy'
    'b02KZ&)47qZ}<NE4UXKmjFiUnT6qQ>fX!-h;O||ISO<IZ&)2YUuNoijAV6_rX)xS@O&>ATFE$#ToAD#w!<$Y`f|lc8'
    'Z7#(#h?U;EPtvuI7Z79|tMGg6&Luyb;4fOco0}f;gcqFl5#lD&X?UZiVW(Az-Mw`qF|vw?<RiSuG}?n0+ja0AQ832n'
    'oSTHot$FXngXOJ@e~=}_JzuZK19%JB$pLW|DMA=D!k?%0`QF&X8~IFfa1~6)(>ICTFb}Wo<O27*e2t{)hd{yP#0Xd9'
    'S#uK7kHc`8wJ>MfIIz53tyW%*>+}ySxO*DrV94ECa}qD#@Q56xxZl7+BpfCu8c22Wu-|K55dnnz!#rfjB;vg=wiyfO'
    '00#XdI7m@!yNPLzL^xb9XfKj{gD<Zh0l?X{*9O`!44L5P<^+;3C1*`EOnf^UmL9^x;<|z!vBblP(0H8WnBb3Q<Mbp8'
    'SH*DT<q16QRfOXMmR>u)VuCgVCx<<20fbjn!?34>pAV!n2Enj%dHN|5`FQ?ED)WU?gyHBUEWcevZmnjT?4Tf_izj+B'
    ')r-U}vnqb$aKMT8CB8^B0&s53DHZ@^L|dYSXFtqJfbolSg@!wcI&zk5;5}v{)(69`fY*g8o-L%_PXpqwO}uRI#<1lg'
    '9C9rD%8>?#;izOEIc|s-c|$gdH$V!P#=g0eD1om5TY!>>VHIB5h^i$Tlj!9cc-i$%WX9Y$f->|T*hBbJn(zak0J6-H'
    'PD~L(c|IxN!3%?8OF#e+BE;t<rwCY1Lb38&1S=mGr9ma`+e`pJs`+yw;sNl$BIgyg>R=fltvbQT?Rhp3JSjaMQt(*Z'
    'NVf_SR12{kn{Z&9(L@Zx{Rx`H-|;Y<4Qw^{7mzDDg3?4Uo}Q$|6T*nsA+!>LVCEVez#4M2L0zy`xSqW8ShFxeS$9bQ'
    '-q$OIkw=om#19cZKo7#E5lJ1ZjaHP=&%oenkHT6+FyO`iC4-2tOQaiwRwXd0>uD|kU=vmoYn5m2pawWa+7nSc#HxW|'
    'tt7u-pgyK9`W@^?HUXZ(IQHZaRC|)zvb}f(_)B(BjjkmHNa2#)6~kHX2o#Dc8Do0k1uO*0a?TPS02;!-dw+^0A;29^'
    'Q0<DroQ@&~SmWD<0UHRxRj$w~j+=wWQ~(aO|0L^WKQMu32odZ=JQ)Mi00;4!$i%~V9bm@;#f2w;lpn%zbq(ht4=GFJ'
    '82@Qp5q@}55Wm*_(s>jzoSbN}#!-=L0FS%}&`D|u3#1dVk=o2>8&OM2^}q;@v9jPLLTTp%T-I|4dBdWP>A8!Qo&?dj'
    'Gw6jEsdl{h1Jhw(Tmc(!J6wS=57EpSp$eS+S!ov7M@Am0+U3fp63}9@sS4rq=}odBH`*3;sKWUk6zf?ziCv;jW=V{G'
    'hBC%4OVk<!IGpY1L%(NY-7EDVH$XKqnxMG+j9>;bJTpflDY*9os-*zHy#*DR8t|QK@y9*{2k{_)@*JrsM3f`}k$@jw'
    'OSC~PKY|!~2WIjFTt-~LtHe88X&&Rbt5pdWjMWSg;EqRu&_FQ08x}l^2bEq%h4Hw{viyM!;z4)_Fl)7a5?+`vPI)3B'
    'm_o$jd3Xv?4mD_2i!C7m8z3A6GJFt@WA1|h#05`*)KRr5D%8D~It8Y4UrXJSe#@Fb18$3jB#n3*uFS_tLCwaExj+c&'
    '1CuBa6bUIcJT~CN3nA>p47{cZK*w;W5|Ke19(2WzKnF)A7<oB-Ud#fzNdZo!D+vE*7r@;B94aKY;N3@df?Kc&Ecf^e'
    '975JkP@d0QKnYpO9oZ!S;LA<)kZns-;sSon#Yk+*h>VKBhd5aIi7bAMtq7hQPzA<-F00_RvT9a7eMzEjC{th{PgExi'
    '?<YB*^#k`v;2;v(oV>y?1RpfU|KN}S-I%l&8WBIirU_OEz|=S75exyQ#D__yPbLj>)QwXHT1^a+)=c4=Fn(e!NyN9G'
    'U6>5~$S|$M{8GO1$xF8Efn=Kx;}K0DEhNh>Xz-P78-bB{4tL@<7>i?p3>cDIQ55aS_;#~$9n0}c)(%+&&nH?rB?wF*'
    ';nZX>i8bXX5*e$A?L#tvpG&7?@v?vL99Bzg;z3Ff#{r{{?jwkPTpXM8BhX6ryR9O)2pAmKv}_52BTQ|(8#y<SBSaH<'
    'R|@cMJ`ZOFp!_#CK5-;BPNRs24?Qn6%nA>p?E_l_WLn^m=%pNdO*Fbd%E#GhjE|(TX*f#dlfUy=zC==7*$UtGE|*7>'
    '14Ow^9fxf9dxFq~t#pwXuSizxq2&}-BBM!?*mRWC;d<Xs?`<m$fIxq<t?vD^qY*ARJ~un|Yu%=Sa)2oaCGZ-ME15rj'
    'EIU&<KKaCTse_oBEb`7;ZWwpcH0vY|dG^^rjUfT1;YMyK;x%~`F9WkR7Kvu^fOLT0@e-CBNkHj0n|?APG~E|9B2Zq&'
    'IYMaVImDhc!)$INKf7JdJ#Cf+Sdp2B16-7K(w&ImxA`V8MLwry9a&S#?P;Nx-A^|S2dVN>6bk7u-jt)5NVFVy_ep@L'
    '2hdc217-vum<{{`%(t=5Iq~1|c7&`RpokxZj#31OYye7Ip?H4TDpAn$9;gb}<&d0}Iz!b>Un$P;I1=-DG$4KY!C(D('
    '>MF1j+h;os8yV{!C~nSx+}(_%Ts1of?o85*AH4urZD3&!S7u0-@_hLBu)u6<i7`p3qiW+dD5)Jj)|Qn}C7}xT0XwxG'
    '+NjFHd9KX}{*WJqS8J1Fr!LlVMw|k8+qs%!>ItOpGiyLYd3x|UZM~2Oux>9!{Np)l-1`9lywV)lSQqfJtYe=mx5F+J'
    '?_ri)JG><-oAEy)Z5gH?pq5<QV%4aNrMUR9V&FS5aA{b~Z<8az1ur05HjuLZFP+0yB^ek`l55eHGQbdcrRsnU3n`%&'
    '0g^6YzzfyHHW|u457}40Uh(5;Rvyb0{bF$~OrSh=<j>zR1_mHPmXmGUnyC;bBl#3Eq;_WElr(BK5**7P3&phGpy9Ho'
    '`Ye_&;imFHbaj;%n2_qo*HYfRC#W~<)$yB}4gQgHk~ANz0n8%}EG%$m9J6FKfE$#7Uur-gK$Qz`HL1?8tszp*u`c)q'
    'wG4a)1X%|RH7YT_(=d3QKAunUHX9$x0tLF;!1xY*O}=AnU`Pm*iYroVxt99UForGxr+h@Mh-FsNB_TsxQc20j>6iG-'
    'RWvvrivLHWp=Wrs9SofSAe9G&@OUAJf_ff>pJe55(r4eUAO|P5xeI!N(BeGac@heq6-|^dl3{~*DyTs9`<}`vbQMH^'
    'FlkwE;Q2x2qam?U4z=B}t(SC6_0AL;JLH^*P=*dj(}xwrlD?!tBrt^;hK;3sg_;np8-@jzLq$i62(>kp1kP@Mnp2im'
    '>j9u)88#C^8R{#p7-2_U1fyb6Wv<kf<82d&H;^h|Z~zQgcvdstu6dWd)?8PMR4XOC%XS_3ryl?b2!tiBbXmOu4{zv_'
    'Q}sn6Sy?X5plWf_d!py6pq042>>!{O!aId_h$^-zpb<E1j6DhyJo?IRC0sbi!ay-1vn_=3Rsgw0nxbw3VPg8PwyAhF'
    '1;9w!z_#5ykfiz%2}EK+$D<wxrL{0o4d`J2p<#J1l}sA~x;kY646YD)EsINY9eY!mImnFz%C?_eC1SX$@dn&ovl)~6'
    '9(o?DcZIlc?;gw^7PvX08qlsal|MP$5nL!WmQW80TjZFW<EY+YP2Nf}s)oRrAf`lmS2?D%Oj`w>gJnL0^GF3bxSiIs'
    'sLA`~8(6djjLAWg8W6#TBT@|(jsQl`ms12jy=(;nCf2|suBwofEFTZrU*JqA?X{?5PMliOml?I=ipw`$9>rA(&+imA'
    'N>NTNRdQ6afi7#nv$W-EvVHu-AX%!ao)FyiS~M4G6vakuk`y%y!n83LCbIS5v)xJqeK1U@(L$b_x+Mu;$UT0#Gt&-8'
    'F9xPzw9vxSTX1k#V+ETfO}}bQRwCskl0@4n0@`1LxE18uCelfFq1Xe%$4y<v&VMSI$d1YR_Df-v()7a3WAh~W_EN&9'
    ')~0AtbnwDeZ&3Uyt1sDclt!<*n~#LDs7@2XfCjZk<<>i@{U|LBeF1|mH3{_u><+yk<3-FR2L}=`(~w<uac{R@qewh_'
    'vAy!=5<9O&0`g3HX=KfGQ}OJ2rm1XW9R^0ME2L>TFHQY9CWR^hlwLYXfMQ743#Wl-K*UK{Tb3q%H?c=Goql~Pk|+UM'
    'LQ6s*kZiLI8}rZff-?W;ZZHmV*=A^@35hN{1yO1ButAc7-f#=vm<U#U;j7pgFH#V$LXYh`(aVj<Y*PaZNj*4AS0teD'
    'l{Hyjul*E`pTg7QBQ2e)nv=qf&@lYkQ4E)1l`|qi@MQQUp_Fq^b%>K}288U)R1BV@E$_-Xg*sI(vBrs#iSeX&WV<y%'
    'ZUyucl-$k1o2=AyfE-0ZezNg$W~4m@d!@wbJdR&*5I_cC<8#g}C@7<a*mMiQR`V-mjZF1=M7i@j$yOhfwD~>m=HzaL'
    '{`APr=X1tlMIh{9rauk`x3CX(79{`qjjy<`9FN$RV=B_!Uz>O+vG(SE?HvPk^mt&U@IPtuvuoxl^q8E)_uF-FIZB63'
    'FTI1r2h1A|0k#lj3h3-O33T)<%FHJ=DJOzJy6nT;-fCe$@-cTx)y}WjTsq_eO_et&JZhd!0!d0oU>J*2kAk{@b~iq='
    'cB)-V|D={0zWvHzSEf5Dug*68l2U!0@I1nERDwd{`SU6O8)YB3Q7n7!7g~1kOTI=r@C(HmhgSN|p(|%prSFP|-i<J7'
    'A~5D!CVLXD!Uet*gR{fHFfLzmMzEYiEGL53QRB29y8>zncHNF20Fq%ue@->pGWHUnmIxvvc0lq}(CnraJce>!w|&{k'
    '<FcYt#`u<ipyUd1iB4|5;LPQmSGDw*gyL$cF+)>qj&QCc0YGdCz|W~p|CI!y;yTt;@dwv!XhG<RQ^uYG(UwARdGc3u'
    'r(48_cDq(@s69?}RKoKJIC^nX0RR`}q5u}fnKvui5;2rFPA1uRZYLf2tYF<(Y9Z)TZ4%F8JRfyK17Z3-nhlSY9vV>h'
    'r=4{@1w{jPj<v!<4}?-Wm-8%DtnlOc|Fd`vJ7n0Hv`DgHf{TLxUYhu`VY4m(!zx??AGqhhjX1(BCCK$_S2FDdSI=OZ'
    '8~t~dYtKW~8;0&sWsvZY75_fP{uMyzk*1snI$*X{c>jH*)JrT`7XLJwOVJ6UqI{OIQ6%+k*UtkZ)HzcEk*3`cp9g2a'
    'ePWfAd$!e%DxU2N#HxiH@+IfD8WPsWt4L=%M^^$UrA~}^Bvo08egwrqu~AM_LgkT;iC$Q<gh=_)D%ZkS;8xB)WI_)1'
    'vt~dJ$p;;<OK@F}_^}MBg-LF+?PyjGqUvZZbyh%3bo&E?_od&$2zJkY+yK(2(*doGDD0VP>c+!yPBxtS+l<S+R%8(8'
    '^y3G1z{|DlHQAfPQ2S2lgR{qHyXq^ZWX$pC*?u1@Y=?czHswXta+ZU~QdhSv^JzcH$kM8MBt^6UI;#9MGd*7{;&>8l'
    'm0*IH&J=LrKTqjOnac@@bDCjX96KCI6c7c3I(Y%Wd^2rE#!o!R>7+6f*J~MEzNjjy=4Gd1{FOZ-<<9Bdi{57OF}{w1'
    'FmJGbHY&@W|Jn(Vpg@qy1VMTNEWDrl*hXhZ=7nQHfYg*Fd`^MXMgTE;0_Tpx--$`4g~~zJ5*B#MPCqB@b%rHv!uOec'
    '>4#F!7fkFQO1u+qr$+-WnuQRYvnHM7-4VltYxgXA80=PGv3>48j5AoCAD-_wDa>_1eh=_7u9F=vtNIXSTG&w3SGE`q'
    '1|7q#NNqMLbQKCvP*UUNI3Q36+GaU6wzL9+^Czyt>MRc-)7KxgM5%MVYs2bMl07Mk_n8rS3>>_N#3^CAV-$ED;Y!V!'
    'b_^utbnZh)9Oa}VpLJd%pIP4DP^3Rm1gD^r6>gJIm6u`XIL4`(<MvW^xh}cf?0pbW)*>|w;)leh3c0MIGH#~^^;DWu'
    'Ulf1KXiJfEcIpzv%oc&DxmB&)&k>AV*;(%DxE@rQLN40}3U_lHNt^%%0$j<Day(c-WN#HCB|cfgQR7h8@t*DjlwBx4'
    'J?>Xn8&Y?jtAnntJ*ir`<l%x3NkB_(x^ax{Dnz9o@ju;glzH^bu*;1nXA;g0Xrvq?c8iDE@7TzBit~a5CShY=y*-({'
    'u8W(r1x_TcG}RrLmmL6VI4sAG&=&l&Pw0*Xox<6fV>-GzC<|~jExxX|9f`h6A>zjRNyUC#stNWhF}aqZf0Sbtm7@<Y'
    'XTpOh4;Q~;Vu+@yx&;bE(;C~6Eyoq<q3bu(V5inRX{xPGCmb%<aZr0DlGkkwhzF^*vz=iB;Q;${gUUIzl7=h-q?Xys'
    '32k#r!agG8sJ5?E$>kaphJ^Da$dq)0L(T0DC%JBkP_>)uX-?s=u1W$nGSwxQbt5KocbA(uC>@Hgblf*Gq2PBek4c3D'
    'GH&WeT;)qctds3F-7g`99EIRYN4@I%&wBoAUZ7>J(6x0F3v_N7PSB^=VELKnaAWN-OWU;LlxBD*PM*293m()OIlxwU'
    'Z1kBu&9rseX~2lIP%f%D+&0J@6FJV;?h?&%0=zOfakuQ<sJ!^bK2If&&V)+nk^zx--RfHK*GynN{Bee{4LsA##R)5}'
    '%63K_)-FRDN*K>MF^OuaTIzBYIX%<Lt$_QpGu|gd`e!)ZtZY03Rl(;-!mi}r@x^(WG*FFKB=T(8VKKbpo<qwnkxb6g'
    'rG7SC?l7eKZ)WN=k>F?_1=P(#yd^9>$K@3mmT4Y$J6(}*x04g9o^k*Jwks)b;kP>-S=siI%TAZJ9A2nY+3%=jtu#aS'
    'HVbn7YwZoJ=LEzpHz!5*@a}DOg+f8!(&L7g_19iw+Z&Xip#D2v=BO?yzHFlytldr4O43`Ow!1IxAPf=LaYkf6F5@1a'
    '8&oZAkK+)o+hZ$G&b@`3F7X;K<c{Lh$|%HvK>w~JuA2-?EvfZTdpl9NrtabN0nu`=&B)FCB|R$4g2Yq6b&E>)wQsb8'
    '5{HTIU;ClX>|)JyE~`xbf_*NcRrWq{q7lhSO3Gi^%^GSNR@n7hK^YOT-48V2@zzu8AV-(eB=XkD%I8w8&9Tdz?lErn'
    'RH6=w=F@OHJF9eR8*WlgRW`?j3WIiQrm{;6%fYea0-PbCoKd(xNHd?#O>XG>L4x`<_8QF9hHUoO<GU$%?NFEW&bzG?'
    'qN#P9AbUvAYD<~AtG8Q{m*rU-kzeN~F}Nxf4n!4yUK;je%jn?xi@N1#p%m(uTtMYZY=^qwM@2A4JBjwv5E2J+y=B3)'
    'EBSqZ6_x7g_Oc<fpB3Wm$_>Kqocd(Zm_si;yEE^at~F)Z!5Tzbt1CtCa0}BVUqRzJc-Zbk@Nvpf5X1wzb>nu6TT_?x'
    'aJ;LcBWv#p`PmnCVNBeH%SpkU!7gQ`>AY8J!nM`Q-I<Zb3zKdQyzGTJ$cRd4?IproE-ROBrJh%n`?`4}Ap$gRmU7)Z'
    'Tkec6m-U=)7%EPlq-9eXDF<{eZ+GmT?@#KJ`ZeWA>4rIgSv<#d;p$~cT0Z8jWS*+;JzF#iz^=65Gq<PR=!3hx#D}!T'
    'sEn?y6reyuYtd~b2tG{h@=L}8Cvn`fnWk*R??^k}22BvyT>Kfzpeo=_NM<1QN#C`uJ;a>R)Cp$bL$~g*95<nX9&X#k'
    '(j#msc*$)}`U#gMUFPRCCSzp{#_ko8?NmVI8P>p0iEw8@Xl0bn=M88+mB~?eWA&*j@!RWe)HvD9%8Ikvp{&c1c2n7J'
    '8Nk{5!s!+1BMZ0%VACnTbDPKMZ_2J6tj+i)eO-`%CAzL8?N|1>>iaTNRjTXqa0b$45M&wVxSS6ck$N~sF{ho2mf|B}'
    'v~8}lMbYK-E1Q}_#^Ug5WiV$2uwtnYilvmfA+`_-qRS5vTLvmmAu;=uVoR4oU*(hOWcIiZs@kh6XU{H?lZ#jfT1v=p'
    '!7CbKlP`9sW-jU|5Idgf{xO9u)sUmT67nVFF4eeI<1(Mi9Z_*t20XUx$GYk!PIDvLZImn_T6#_0o=I*xc6Z(?OSE!-'
    'Kxam{FL$Zjey}T}_#H!jxHavJU(w5zP@)*}>dZn7V>)B2pryR(+T>pU1Yu=yup5n9!q(GGDf4-xpMEaR^la?A3S|dq'
    '+A73nJyF1w2~>uzXC{7*E5X^j?tZr=;^aFHNC|l-r`Xo+dpI35K`g`1Kb|0lY?<|o<K9y)e%nQ>WuD)bv5_n5Uk*bQ'
    'OiFbJ^vULyV^05M!9`1ZK-)Q)0EfH&4NAh(6%(nkjh90z+j)cCR`a>=s$6;8;QS$v``w(ROC+s{&xKNTD`oMku3PSu'
    '+9JuPyRZ>hl*S0cX0t}^Zf4|EpOXA_scgD;;$E`7XNDWnPypS6XV;^o0G%HBBL{j-i;Sbi^^@Q=bGDtR3`f4~ILK&l'
    'Lfl;tGvCQkM<mM?eR=qAc~Vm;ih1e`5ZoUA>0^#oO5}0l5D&S><w%(Su#_l;<u7!&kU{DimK<T&OJDUHS6=;d9#YI*'
    '=;u~pSdIHa?Pm8Dh+Tr*)qY2cB?rAqAIEJLSxWjdxw7}?N)8bP0aZx+x!s4nV%tBePS&TW95=A-j8{cAe>LFWQ_SqY'
    'xyGloW&yYEE1Eeiw9Ko5`L`9KoV;dQ%*?UoI;*YD%C^sP4Kv?Y``b>2i1BpF$Gud)<UW(MAnOa+g!8Y4cE&&1%<(vX'
    '|Ni|Su2T96'
)


def bx(x, mat):
    y = 0
    while x:
        bit = x & -x
        y ^= mat[bit.bit_length() - 1]
        x -= bit
    return y


def bm(a, b):
    return [bx(x, b) for x in a]


def eye(n):
    return [1 << j for j in range(n)]


def bp(a, n):
    m = eye(len(a))
    while n:
        if n % 2:
            m = bm(m, a)
        a = bm(a, a)
        n //= 2
    return m


def brank(a):
    piv = {}
    for x in a:
        while x:
            k = x.bit_length()
            if k not in piv:
                piv[k] = x
                break
            x ^= piv[k]
    return len(piv)


def sub(a, b):
    return [x ^ y for x, y in zip(a, b)]


def binary_audit():
    out = {}
    for a, b in json.loads(zlib.decompress(base64.b85decode(MOD_TWO))):
        n = len(a)
        one = eye(n)
        g = bm(a, b)
        j = bm(a, bp(b, 2))
        u = bp(bm(g, j), 3)
        v = bm(bm(bm(bp(bm(g, bp(u, 2)), 1), bp(g, 2)), j), j)
        for mat, m in [(a, 2), (b, 3), (g, 7), (bm(g, u), 5), (v, 2)]:
            check(bp(mat, m) == one, "binary presentation")
        tmp = bm(g, b)
        h = bm(g, tmp)
        y = bm(bm(g, h), tmp)
        w = bm(h, y)
        six = bm(h, w)
        c, t = bp(six, 2), bp(six, 3)
        check(bp(six, 6) == one and c != one and t != one, "mixed representative")
        projector = sub(sub(one, c), bp(c, 2))
        r, dim = brank(bm(sub(t, one), projector)), brank(projector)
        out[n, dim] = (brank(sub(a, one)), dim - 2 * r)
    check(sorted(out) == [(20, 8), (76, 24), (76, 26), (112, 36)], "module matching")
    return out


def short_info(tabs, spec, p, i):
    t, ev = tabs[p], spec[p][i]
    d = ev[0][0]
    if p == 2:
        if d == 1:
            return 1, 1
        if d == 20 or d == 76:
            f = ev[t["order"].index(3)][0]
            return d - 2 * BINARY[d, f][0], BINARY[d, f][1]
        if d == 56:
            ix = [k for k, x in enumerate(tabs[0]["order"]) if x % 2]
            pr = any([row[k] for k in ix] == t["row"][i] for row in tabs[0]["row"] if row[0][0] == 56)
            return (0, 0) if pr else (56 - BINARY[112, 36][0], BINARY[112, 36][1] // 2)
        check(d == 120, "binary defect zero")
        return 0, 0
    if p in LARGE:
        return (d % p, 0)
    q = 5 if p == 3 else 3
    u = ev[t["order"].index(q)]
    f = ev[t["order"].index(2)]
    trace = f[0] - f[1]
    mus = [(u[0] + trace) // 2, (u[0] - trace) // 2] + u[1:(q + 1) // 2]
    nonzero = [(x % p, j) for j, x in enumerate(mus) if x % p]
    check(len(nonzero) <= 1, "Green correspondent")
    return nonzero[0] if nonzero else (0, 0)


def primary(tabs, spec, p, i, k):
    # Returns semisimple root order and {root exponent: {Jordan length: multiplicity}}.
    tab = tabs[0]
    n = tab["order"][k]
    reg = [j for j, t in enumerate(tab["order"]) if t % p]
    if n % p:
        return n, [{1: v} if v else {} for v in spec[p][i][reg.index(k)]]
    q = n // p
    power = p * pow(p, -1, q) if q > 1 else 0
    pos = tab["power"][str(power)][k] - 1 if power else 0
    vals = spec[p][i][reg.index(pos)]
    a, tag = short_info(tabs, spec, p, i)
    if p == 2:
        if q == 1:
            singles = [a]
        elif q == 3:
            singles = [tag, (a - tag) // 2, (a - tag) // 2]
        else:
            check(q == 5, "mixed binary order")
            singles = [v % 2 for v in vals]
            check(sum(singles) == a, "binary weight parity")
        ab = 1
    else:
        ab = a
        d = 1 if tag < 2 else 2
        singles = [0] * q
        if a and q == 1:
            singles[0] = d
        elif a and q == 2:
            singles = [1, 1] if d == 2 else [int(tag == 0), int(tag == 1)]
        elif a:
            if tag < 2:
                singles[0] = 1
            else:
                ref = tab["order"].index(q)
                mul = next(u for u in range(1, q) if tab["power"][str(u)][ref] - 1 == pos)
                j = (tag - 1) * mul % q
                singles[j] = singles[-j] = 1
    result = []
    for v, s in zip(vals, singles):
        left = v - ab * s
        check(left >= 0 and left % p == 0, "mixed Jordan assembly")
        blocks = {ab: s} if s else {}
        if left:
            blocks[p] = left // p
        result.append(blocks)
    return q, result


@functools.lru_cache(maxsize=None)
def tensor_pair(p, a, b):
    ranks = []
    for k in range(p + 1):
        r = 0
        for deg in range(a + b - 1):
            src = [i for i in range(a) if 0 <= deg - i < b]
            dst = [i for i in range(a) if 0 <= deg + k - i < b]
            if src and dst:
                cols = [[math.comb(k, j - i) % p if 0 <= j - i <= k else 0 for j in dst] for i in src]
                r += modrank(cols, p)
        ranks.append(r)
    ranks.append(0)
    out = {k: ranks[k - 1] - 2 * ranks[k] + ranks[k + 1] for k in range(1, p + 1)}
    check(all(v >= 0 for v in out.values()) and sum(k * v for k, v in out.items()) == a * b, "tensor sizes")
    return {k: v for k, v in out.items() if v}


def arbitrary(tabs, spec, p, pairs):
    data = [primary(tabs, spec, p, i - 1, k - 1) for i, k in pairs]
    n = math.lcm(*(m for m, z in data))
    state = {(0, 1): 1}
    for m, z in data:
        new = {}
        for (j, a), v in state.items():
            for t, zz in enumerate(z):
                e = (j + t * (n // m)) % n
                for b, c in zz.items():
                    for k, rate in tensor_pair(p, a, b).items():
                        new[e, k] = new.get((e, k), 0) + v * c * rate
        state = new
    return n, state


def all_primary(tabs, spec):
    for p in SMALL + LARGE:
        for i, row in enumerate(tabs[p]["row"]):
            for k in range(len(tabs[0]["order"])):
                _, z = primary(tabs, spec, p, i, k)
                check(sum(d * v for zz in z for d, v in zz.items()) == row[0][0], "primary dimension")
    if "--element" in sys.argv:
        seq = list(map(int, sys.argv[sys.argv.index("--element") + 1:]))
        p = seq[0]
        pairs = list(zip(seq[1::2], seq[2::2]))
        check(len(seq) in (3, 5, 7) and p in SMALL + LARGE, "prime and row/class pairs")
        check(all(1 <= i <= len(spec[p]) and 1 <= k <= 15 for i, k in pairs), "element range")
        n, out = arbitrary(tabs, spec, p, pairs)
        print("root_order=" + str(n) + " jordan=" + str(sorted(out.items())))
        print("fixed=" + str(sum(v for (e, j), v in out.items() if e == 0)))


BINARY = binary_audit()


def extras(t, s):
    allowed = []
    for p in SMALL + LARGE:
        q = p
        while q <= 87781:
            d = math.gcd(2, q - 1)
            if q > 3 and (p == 2 or q % 8 in (3, 5)):
                if all(43890 % ((q + sign) // d) == 0 for sign in (-1, 1)):
                    allowed.append(q)
            q *= p
    check(sorted(allowed) == [4, 5, 11], "linear candidates")
    n, two = arbitrary(t, s, 11, [(2, 10)] * 2)
    check(n == 1 and two == {(0, 1): 1, (0, 3): 1, (0, 5): 1, (0, 7): 1, (0, 11): 3}, "square blocks")
    n, three = arbitrary(t, s, 11, [(2, 10)] * 3)
    check(n == 1 and three == {(0, k): v for k, v in zip((1, 3, 5, 7, 9, 11), (1, 2, 3, 4, 2, 25))},
          "cube blocks")
    n, regular = arbitrary(t, s, 11, [(2, 7), (2, 13), (2, 2)])
    check(n == 266 and regular.get((0, 1)) == 3, "forbidden order for natural tensor")
    # Exterior square of the seven-dimensional unipotent block, from its 2 by 2 minors.
    a = [[int(i == j or j == i + 1) for j in range(7)] for i in range(7)]
    pairs = list(itertools.combinations(range(7), 2))
    w = [[(a[i][b] * a[j][c] - a[i][c] * a[j][b] - int((i, j) == (b, c))) % 11
          for b, c in pairs] for i, j in pairs]
    u = [[int(i == j) for j in range(21)] for i in range(21)]
    ranks = [21]
    for _ in range(11):
        u = [[sum(a * b for a, b in zip(row, col)) % 11 for col in zip(*w)] for row in u]
        ranks.append(modrank(u, 11))
    ranks.append(0)
    partition = {k: ranks[k - 1] - 2 * ranks[k] + ranks[k + 1] for k in range(1, 12)}
    check([k for k, v in partition.items() for _ in range(v)] == [3, 7, 11], "exterior-square blocks")


def mutations():
    return [
        ("SMALL = (2, 3, 5)", "SMALL = (2, 3, 7)"),
        ("LARGE = (7, 11, 19)", "LARGE = (7, 11, 17)"),
        ("(0, 2), (1, 2)", "(0, 1), (1, 2)"),
        ("6, 7, 10, 11, 15, 19)", "6, 7, 10, 11, 13, 19)"),
        ("1995, 2090, 3135)", "1995, 2090, 3134)"),
        ("-1, -1, -1, 0, 1, 1)", "-1, 0, -1, 0, 1, 1)"),
        (" - v[-1] * PHI[i]", " + v[-1] * PHI[i]"),
        ("(k * i) % 30", "(k + i) % 30"),
        ("[0] + [8] * 29", "[0] + [7] * 29"),
        ("if len(set(w)) == 2", "if len(set(w)) == 1"),
        ("if i in pair]", "if i not in pair]"),
        ("(x, y, x - y)[e]", "(x, y, x)[e]"),
        ("(30 // p) * (x, y", "(15 // p) * (x, y"),
        ("if any(z))", "if all(z))"),
        ("if any(norms[r]", "if all(norms[r]"),
        ("< 8 for w in words[r]", "< 9 for w in words[r]"),
        ("(len(small) + 1) // 2", "len(small) // 2"),
        ("if slots <= 3:", "if slots <= 2:"),
        ("== {1463},", "== {1461},"),
        ("pm[str(a)][i] - 1", "pm[str(a)][i] - 2"),
        ("b * (n // d) - j * a", "b * (n // d) - j"),
        ("s // (n * phi) for s in mat", "s // n for s in mat"),
        ("== 175560 and sum", "== 175561 and sum"),
        ("range(1, 4 - len(used))", "range(1, 3 - len(used))"),
        ("1, (0, 0, 1)", "1, (0, 1, 1)"),
        ("1330 in omega - trial", "1463 in omega - trial"),
        ("if q == 3:", "if q == 7:"),
        ("return (d % p, 0)", "return (d % (p - 1), 0)"),
        ("bit.bit_length() - 1]", "bit.bit_length() - 2]"),
        ("math.comb(k, j - i) % p", "math.comb(k, j - i) % 2"),
        ("[3, 7, 11],", "[1, 9, 11],"),
        ("sorted(allowed) == [4, 5, 11]", "sorted(allowed) == [4, 5, 19]"),
    ]


def process(path, opt, extra=()):
    flags = ["-B", "-S"] + (["-O"] if opt else [])
    return subprocess.run([sys.executable, *flags, str(path), *extra], capture_output=True, timeout=120)


def mutate():
    path = pathlib.Path(__file__).resolve()
    data = path.read_bytes()
    text = data.decode("ascii")
    check(b"\r" not in data and data.endswith(b"\n"), "source newlines")
    check(max(map(len, data.splitlines())) <= 115, "source width")
    nodes = list(ast.walk(ast.parse(text)))
    check(not any(isinstance(n, (ast.Assert, ast.Div)) for n in nodes), "source arithmetic")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in nodes), "source floats")
    baseline = [process(path, opt) for opt in (False, True)]
    check(all(x.returncode == 0 and not x.stderr for x in baseline), "baseline execution")
    check(baseline[0].stdout == baseline[1].stdout, "baseline equivalence")
    before, rest = text.split("def mutations():", 1)
    with tempfile.TemporaryDirectory() as root:
        for i, (old, new) in enumerate(mutations()):
            check(before.count(old) == 1, "mutation anchor " + str(i))
            mutated = before.replace(old, new) + "def mutations():" + rest
            artifact = pathlib.Path(root, "variant_" + str(i) + ".py")
            artifact.write_bytes(mutated.encode("ascii"))
            for opt in (False, True):
                result = process(artifact, opt)
                check(result.returncode != 0, "surviving mutation " + str(i))
    print("physical_mutations=" + str(len(mutations())) + " rejected_in_both_modes=yes")


if __name__ == "__main__":
    if "--mutate" in sys.argv:
        mutate()
    else:
        run()
        orbit_audit(cube_audit())
