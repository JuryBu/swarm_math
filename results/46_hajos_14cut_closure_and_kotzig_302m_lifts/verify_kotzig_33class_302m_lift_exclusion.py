"""Standalone verification of ordinary factors, path families and cyclic reflection trades."""
import argparse
import ast
import base64
from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys
import zlib


class CheckError(Exception):
    pass


# PRODUCTION BEGIN
def matrix(data, n):
    if len(data) != n*(n-1):
        raise CheckError("matrix byte length")
    rows = tuple(data[a:a+n] for a in range(0, len(data), n))
    for ix in range(n):
        if sorted(r[ix] for r in rows) != [v for v in range(n) if v != ix]:
            raise CheckError("column: each other vertex required once")
    if any(row[row[v]] != v for row in rows for v in range(n)):
        raise CheckError("row is not an involution")
    return rows


def components(row, other):
    unseen = set(range(len(row)))
    count = 0
    while unseen:
        todo = [unseen.pop()]
        count += 1
        while todo:
            vertex = todo.pop()
            for nxt in (row[vertex], other[vertex]):
                if nxt in unseen:
                    unseen.remove(nxt)
                    todo.append(nxt)
    return count


def census(rows):
    bins = Counter()
    for idx, row in enumerate(rows):
        for other in rows[:idx]:
            bins[components(row, other)] += 1
    return tuple(sorted(bins.items()))


def lifted(path, mask):
    p = len(path)
    counts = Counter(min((a-b) % p, (b-a) % p) for a, b in zip(path, path[1:]))
    if sorted(path) != list(range(p)) or counts != {i: 2 for i in range(1, p//2+1)}:
        raise CheckError("quotient path")
    if not 0 <= mask < (1 << (p//2)):
        raise CheckError("flag out of range")
    factors = [bytes(v ^ 1 for v in range(2*p+2))]
    edges, seen = [(2*p, 2*path[0])], set()
    b = 0
    for x, y in zip(path, path[1:]):
        d = min((x-y) % p, (y-x) % p)
        c = b ^ ((mask >> (d-1)) & 1) ^ int(d in seen)
        edges.append((2*x+1-b, 2*y+c))
        seen.add(d)
        b = c
    edges.append((2*path[-1]+1-b, 2*p+1))
    for z, h in itertools.product(range(2), range(p)):
        tr = [2*((v//2+h) % p)+((v%2)^z) for v in range(2*p)] + [2*p, 2*p+1]
        row = bytearray(2*p+2)
        for i, j in edges:
            row[tr[i]], row[tr[j]] = tr[j], tr[i]
        factors.append(bytes(row))
    return b"".join(factors)


def cyclic(seed):
    q = len(seed)-1
    buf = bytearray()
    for h in range(q):
        tr = [(i+h) % q for i in range(q)]+[q]
        row = bytearray(q+1)
        for i, v in enumerate(seed):
            row[tr[i]] = tr[v]
        buf.extend(row)
    return bytes(buf)


def path_key(p, word):
    orbit = []
    for w in (word, word[::-1]):
        for a in range(1, p):
            if math.gcd(a, p) == 1:
                orbit.append(tuple((x-w[0])*a % p for x in w))
    return min(orbit)


def paths(p):
    w = tuple([0]+[x % p for k in range(1, (p+1)//2) for x in (k, -k)])
    old = path_key(p, w)
    dist = [[min((a-b) % p, (b-a) % p) for b in range(p)] for a in range(p)]
    found = set()
    size = 0
    for i, j, k in itertools.combinations(range(1, p), 3):
        blocks = ((0,i), (i,j), (j,k), (k,p))
        want = sorted(dist[w[u-1]][w[u]] for u in (i,j,k))
        for u, v in ((1,2),(2,1)):
            for d, e in itertools.product((1,-1), repeat=2):
                rec = ((0, 1), (u, d), (v, e), (3, 1))
                ends = [(blocks[t][0],blocks[t][1]-1)[::s] for t,s in rec]
                lines = [(a[1],b[0]) for a,b in zip(ends, ends[1:])]
                if any(abs(b-a) == 1 for a,b in lines) or sorted(dist[w[a]][w[b]] for a,b in lines) != want:
                    continue
                y = tuple(z for t,s in rec for z in w[blocks[t][0]:blocks[t][1]][::s])
                representative = path_key(p, y)
                if representative != old:
                    size += 1
                    found.add(representative)
    return size, found


def profile(seed):
    q = len(seed)-1
    hist = Counter()
    for c in range(q):
        refl = [(2*c-i) % q for i in range(q)] + [q]
        flip = [refl[seed[refl[i]]] for i in range(q+1)]
        todo, comps = set(range(q+1)), []
        while todo:
            part = {todo.pop()}
            active = list(part)
            while active:
                x = active.pop()
                for y in (seed[x],refl[x]):
                    if y in todo:
                        todo.remove(y)
                        active.append(y)
                        part.add(y)
            if any(seed[x] != flip[x] for x in part):
                comps.append(part)
        for mask in range(1,1 << max(0,len(comps)-1)):
            m = list(seed)
            for i, part in enumerate(comps):
                if mask & (1 << i):
                    for x in part:
                        m[x] = flip[x]
            tests = 0
            for d in range(1,q//2+1):
                x = q
                for j in range((q+1)//2):
                    y = m[x]
                    z = m[q if y == q else (y-d) % q]
                    x = q if z == q else (z+d) % q
                    if x == q:
                        tests += int(j == q//2)
                        break
            hist[tests] += 1
    return tuple(sorted(hist.items()))


def c3_cases(n):
    arr = []
    for v in range(3):
        if (n-v) % 3:
            continue
        if v:
            arr.append((v, (v-1,)))
        else:
            arr.append((0, tuple(k for k in range(n//3) if (n-1-k) % 3 == 0)))
    return tuple(arr)


def check_payload(obj, data, n, expected):
    if obj.get("order") != n or obj.get("score") != expected:
        raise CheckError("JSON metadata")
    if obj.get("sha256_u8_rows") != hashlib.sha256(data).hexdigest():
        raise CheckError("JSON hash")
    if obj.get("mates") != [list(data[i:i+n]) for i in range(0,len(data),n)]:
        raise CheckError("JSON row bytes")
    return expected


def compare(old, new, cut):
    changed = tuple(i for i,(a,b) in enumerate(zip(old,new)) if a != b)
    totals = []
    for matrix_rows in (old,new):
        cells = [0,0,0]
        for i, row in enumerate(matrix_rows):
            for j in range(i):
                zone = int(i >= cut)+int(j >= cut)
                cells[zone] += int(components(row, matrix_rows[j]) == 1)
        totals.append(tuple(cells))
    return changed, tuple(totals)


def swaps(rows, a, b, s):
    n = len(rows)+1
    tags = {}
    s = (16807*s) % 2147483647
    x = s % n
    while x not in tags:
        tags[x] = tags[rows[a][x]] = 1
        x = rows[b][rows[a][x]]
    if len(tags) == n:
        return s,False
    s = (16807*s) % 2147483647
    if s % 4 == 0:
        for v in range(n):
            if v in tags:
                continue
            s = (16807*s) % 2147483647
            mark = 2+s%2
            x = v
            while x not in tags:
                tags[x] = tags[rows[a][x]] = mark
                x = rows[b][rows[a][x]]
    moved = [v for v,z in tags.items() if z != 2]
    if len(moved) == n:
        return s,False
    for v in moved:
        rows[a][v], rows[b][v] = rows[b][v], rows[a][v]
    return s,True


def trace(origin, entries):
    n = len(origin)+1
    active = [bytearray(row) for row in origin]
    histogram = Counter()
    worst, last = n*n, -1
    for t,seed,expected,width,*palette in entries:
        pal = palette[:width]
        if not (t > last and 2 <= width <= 4 and len(pal) == len(set(pal)) == width and all(0 <= i < n-1 for i in pal)):
            raise CheckError("trace palette/index")
        old = [bytes(active[i]) for i in pal]
        for b in pal[1:]:
            seed,_ = swaps(active,pal[0],b,seed)
        histogram[sum(before != active[i] for before,i in zip(old,pal))] += 1
        raw = b"".join(active)
        d = dict(census(matrix(raw,n))).get(1,0)
        if d != expected:
            raise CheckError("false intermediate score")
        worst = min(worst,d)
        last = t
    return b"".join(active), tuple(sorted(histogram.items())), worst


# PRODUCTION END
TARGET = ('bc6adca2b6c366c02b50626eba54d51d4eafdbdcb04ca1c23ee01f74168a39d8', 3993)
PACKED = (
    'c-pPng+gn&0!HDwySp28FNIPU>MlU!{omsLXJ+oq5u`1Bf{(qkc9JH%oQ{V**|PO&xtPzUlkxLtIOzAfop!7F)OdWT-`A>@a;aFz=dzh}DtVWP$D)yNC>Zej',
    'ydJm9>9E_Z7PHA{(Cf4swMwbrGAa>^go3wM=}x|RdwGRGc5HJqfy=2>A{L4Svb|y}0U$UX$)0U*CU6CnNkw9z{Gi;)qyU716FIQm%>=Hba<N3DII8vvxeNea',
    '*XhXiHxsx@DUpgPQ6H#MAqRi~At!dYnZVUjnM5Vf95oa}4gf<=1V383l^~N#)k4m=mSV^OV91G(-A<4zWEzo9VBk86AqOCnN{EQv>=_hFxmK(fnv7geG2{T`',
    'GAR)=;f(~PN}-b&M4-5VV#ooYB_d&>+XyPPQZF@%e^A^=F(3fY5|J|TO$4<@WssR9e?1I0Q4Bc%v_xb~atlGDRU74I>E92-%@jip04)(Ylionk>NF;WMfT6@',
    ';ueai0H7tJV6yKEI=$Acw95bgy111hDgbDSD4G1*g5IFBsBDUV2ZY-wS^|KUh>9t`D;SJ=tJ<#oZ$P-6q9p)miKv<Kn}X3~uxT8spN5<}C|Ux5mWYO_z9*Q>',
    'M!VLj{&~o`lcFU6Xo+Z<`dfn8VshwQnqQ*gE{c`_pe3SXn(qh}tJ$e{Yk!T3yD3@%fR>1!X}=*@Z5Efoqx&se?xAQ209qmjrn_FS*{yD)SO0sq+)L3C0JKDm',
    'On<dtci228pW%-WgZn620)Uo?i5adH98SB}>^J`TVQ@c1O90RkF*D<pg45;jSpueaK0O|wXbAvXA{J)4PH?%MerwSD-lxZd6fFTjOT@~|R|#&9D_{#*-u<|F',
    'h@vF`Xo=XE<r=}`bqDQX>-!%!4^y-R04)(avtA*1eV&jbV*6nF;1P<J0H7t}V7AKzpWhpHM(rO>A3RFY5&*PBoXmc);1BpBu9)M)35v%kS^|KUh>JNc6#_wj',
    ')E#$zJVEg|MN0tC5^*!<g+eeCh<OsOPo_YgplAsIS|T3ix=aX#gK_Vj`?D#K-%+##04)(Ob6+HcBcX&Z>G^b$<w=T`0H7t}W1dTdNHl!sPkBF|WO<6BB>-rN',
    '_?h<tAsUM$18LtE(>PC4v;+VxkpT0ZFT~=}R50WJY8vMmik1MNB@$%*vxRsfmJVeDUoI3pOVJVlv_wKIaITQJi)X^Q;MWTU&r!4l04<R)3!W+5B@@|5K6J)X',
    '#Pbv_0YFP6!b0Z>$<$pgS_q%B6!8K@O90RkiL&rnLMoli$BL1&7CT;~XbAvXA~6;@M@VN<g?K4?-eSi~6fFTjOC-*sX9$^Wx|k@(&RkA;nW7~CXo)0P>}w&L',
    '%araa@pG3`UZH3S09qn<EdHgC%V*2UYU1n#n^!4X0)UoCl6`p$lrQ8esoLH73pTG&v;+Vxkreytkfu<~SJU^&3$_IOo}wiHXo;lR7e^??QlXZqr!LtN@H$0H',
    '0MHW2u+I-TO6B5x_91=Irh`9Fv;+Vxku3Z4fTLU~)pL)T%QhYSk)kC4Xo=+5X9paWYWX4G$X>Xu;SGwG0H7t3XP+E!RBM&T!c*?jZ4G~-XbAvXA_eyG0Y~k=',
    '+9)>j7jK++lcFU6Xo(crhX)+@_1aUZRd8OsapEnCmH?n7Qeqz+aMT~}o8@-V?YdatZHkrvpe0gf9~^KzJl0#4PRZ-JT;LswmH?n7Qep2Oa6C31+SP8^@4G_a',
    'U5b_fpe0ge?;db8o*p~3UL_c~M&Lb)mH?n7Qe*EOa6B~|-TQtu9J)&2eTtR<pe1t8-uVsGY(4ergIY9loxleaEdfAFq|W~Qh0<y_`wzqWc<f4n4=Gv#fR@Mu',
    '`{VaRyVDvxj_P0E7knh}5k*S?&=PrMzwhol-S)8Y{BX{V#0LU@rf3NOS|Sbh+upm|>x`bpkLTTayf5%EMN0tC5_w|3?u>i=?sId}IQLfNU4c(1S^|KUNR$1t',
    'Z|x6y<JR=){Ck`C1U{u`2>@CmE%x)Saxm;q+Oy^*H$(3Td`8g{0JKEf?5927a5R{9=B>-_p8gd0oT4QFXo+;#e><|#^KjN(v@gBg`a|Fgik1MNCDLX8?w6j&',
    'qj_)Hx%~d@cY!Y{S^|KUNRR!0H#43*FZ!$QH8*s>34BG-5&*PB`s|;*#$-BP4%WTv?f`!k_?n_60BDH}*xx&W>1?tZZu-~WGX5g)4Mj@;&=MK4zt-v5e7YWO',
    '2iM<Y{w(k<MN0tC5*e`{tLS_&+dS`v-?=IMN#Hw*mH?n7^32fEVmaTA_oMIK#r`MoJw;0Z&=MK5(Qvt1>?VhA-}e41@B>9l0MHVdu;<l!xt|`#<C_WmNYN4i',
    'v_z(Cy;&V*rwN<fOyDPqmH?n7GTUs|$GKoSXVaSrTtLwh0JKE5yUl4KoRI~a-Av#@ik1MNrQLojSc>LrvSjm{30y?c5`gVyf7l6E;>C7DR%~%Ifr}|x0<b$A',
    '_oB6Ai6JLzw!E3ZCG^MtCcL~JPY3Zvx_ZTslMTDse?Q2%l%l1#my_Tq*~-?-SB+FB-YbuChgPJP7+rdgHDnGrRd$2d<W2`|eoHhP&fgW|_ZeR*Qi$aem2RnB',
    'Pu8BFnvac6wN+kkwyW{O=rmtUXM$m`KRC#CiU}1m{_;jdE5Sy#lN?lbg;VF&cujso&=$5RU22Ecr}r3PS!3}?G?_}=Wpn9Fv6L@VYvszr<9&VDdVZSpW}U^T',
    'F=$TP<L<IQ7jDIC=~2FaBmDHj=<87}(TdCpql{>TDzU+-lUt-FzawhXd+uDRfYq0a6hihyCFV|hleK&>8!mT#JWI9L7(9&H^Jb}E?>;_14Y#xXq_tWvmb>w0',
    'dJ-Hsqsq6}m#NqwH0jsYts3u$d88t<#ORYpg0XNSs`FdCNqgRDb2|#IQUHH*<0%wx-!)VH&Ty2@WOL<lv9_95m-qEeYbQALPJ^!OSus(~G>g|4^2W7PHCr3E',
    'E6c`Y794DPyc4lPDYI*=I(NhwiyQ8;sdUCw@_4KMaxfGQ)SInFG}%iGy1D+iIL#Lp%lpbhZMUD`8HC4nM=Fv_h9mWyGQwX^FK;^ie6f@pq_&;K>aq)jGIzkM',
    'QY*BfxW<??Co-n6BUsFpoxYl<UiIHcA08u5u~r&xzA!1xD&1*&fH7Skj*U)JB$jMOtG#mjJmzoog}su~{{WA7oQn',
)
PREVIOUS = [
    (88,'9d001cc4cd06abd5abca642bb0885b361fe90027fe1a8087bac063de37061602',3455,(
    'c-pPm1$L`Y5CG7GxVu7v6L)ua_x<nWx6}SMNh8<>E*yAcZw~wOcC%hB7xUS4G9C>F{a&}zZZ#YATD4Lx6$|-XHj_>z6Y*Fy!m$iZkpvzNVQ4Vm_jx^Tm(yXl',
    'SuJLh(V*99HEPvGsW=^x-RW>V?_`xPN<^XBUq0cztTLifsufy*6>`cdHKI}KbpR`6l+_xQ7WsGpz=(XZMyuATJ|6(EN;X-m)9BUk>Hw?dl688mLG$(M0BdBD',
    '^#+|$`~6V>*2*IrjCzyq=W~C+UjZXoHku5V^UvpoH<m><nT;01@8<^CAcJhSn5@RD9|^Egx@@tUZKmrV39w1BY_(bJ=9?n|uvw~Xvs)dO+am(7MWSqX*qqk8',
    '!w0Zcn(T1eUAFtf2e3_&>~uNY_CLoOV7nCA<#u`;e~&f54hgc`<MKKm1Ps7V@v_J3_PHJf48ShYve)PFyB~%kz;3a!&+iR*9)}{p9+9#?;0t=61UbN7adIH&',
    'M}5zN9AKX)Ifw=@|I_pVuwRUfV!=@0dHMi2AVS7MXgK&HF##MDE{DPxj=oAv0HcECFdibXmnjcmOsI?#VKVeO<pCTLC=(=3h2JDofWyLMk|JpQT`~n27bH_O',
    '$q;YTG{A%qnPw=Ke4nNPCI!e0OLG*D0st_@UuHQbLh~sA0Moo>F2Y6`UZn+KhOZonaxs=)X#tq!DMw?GILEVS0nG7}WASJr!nbGv%xmC8;)z%?%DWr_%xmCG',
    'B;%<V|8fX0pMf)(N~Gfg3N64q2F_GEnMnvKv;e;!IMbO_HYuot1N?U2%w*HKl&}&G@VkLCo6F?W0-FPX-wd3&e72Ag+8hA<df?0#a>cCRwgcdo181R_FXe={',
    '9RR-?IE$r1IWMB20r<thSt=JR1u+c`z|RNHa-~!)q9PiaI>1i{&PughD}^vIGQiI|#%irnFXLfRGQdyzx>~*3sE~v>8Q{m=SG`edR%uG44DiDqsnM*rYAhpG',
    '2KZ4Y(`+@`^#~_g2KYh0(P}q44W7584`qP=b_MNDtJ~y#|N2M<_)qQbblbg_fScV1GQjs0w%hCU+k)<l|H=U0)xloBJLm|!js7D8d|R#hgWj+!_@4V-2Kc6?',
    '42JztPs9!Soec1G<{yp*<G!f7`CA#_tNc6~4<`eWxBfRWz`t2^JQ+=gqW1~cGQdB%ZZaLuMiMp^S2Do=GtzW6nU5vyKz?O_zw^dyK3z;CZdZO}fWM-9zL+hi',
    'lJ_?MWq=_D7t8r-Cc{SPTL$<uQkJX5dM?YZ=}QLq<2<j{%gsWjEf&ZCFXrpbYAfG<>{AAKx!JCFtCg%Wz}wwszdo;Jl|SL#eyi9V&$4a{kq>yU*eSQjQK8YQ',
    ')CQwYZ?T%p4!6zgvAdiB%oh&%(ICm-981ttEE!3sqKSB}m?@XCg?z19X}7A4dT-bnkGg~YY&lu4ri=M*zuBIZm&0kNQR@(;QFSqC4R)K;Vs=>_eqYezM!f+7',
    'r$QJVCZmx!%Otp1Hj_^!3+Y_7QZE%7<yyDXZ#4()-gGkmh=%cOyV<XniuLhuKIu1G?Oty{Olpl)cXk+EPK({<4Y<*u$L|Z17)^x;oQpAuI2(<mbIC$JmCclE',
    '#YVkUt+ad1LBG}QjAz5ed^DY`cT0tGr8->>=A&A*Qz~?Njn-ne84Y%m)#LU#9e$TLgyF#efreQoLXlCLOC>Y$ST>O^6)X8%wNP#~JM~(((H;#a{oZsiUM)BC',
    '*><r;PM7okc=!j?SQR(',
)),
    (96,'0ee9bb01328902b09c392fb6d8ebfdc4018f729e2d77cb1cfdec2e68fb8c3ab2',3991,(
    'c-pPng?eha0)}DS-Q69E6f4r=P~4?$<o@sC{Cj53%$5pJuHb#v%D0k`@NzmH_GHV}tL0)on@+~hqv4?6>vr0$r^jZaUVErk%BA9cA)m|MWzwl+A|8uI!l7Wm',
    '@AG=xE~mq8vs%n1qd~9JYSb#Fg3G8xED{RdUZp$v=I!Mb0@<<6%>*u|Qi)h763F(7tptGJbR>JWy_vujR3;UPh4O=PCzApY3Qpv}b~h8alFG#rk>aS@E95c&',
    'cwMI>+uuy!Dy2j!rbK<9N`)K%285j0;bsC?OJx$3Ky%bk3^@P{IT8G5=~jYFE>#OT<64R#2Y?|bLUubru8?U&I)Q=fD25z>Oe!HFcC%+tDCJtQUT89MJ;jg%',
    'kjtb*%!D@*lq!WzVi1Ai28tmEfR>1aiEbmP)Jnb7DE>ilBgKFKKubi*#5WPt8kIq2lKk~B+(a?t0MHVVG080ijaF@xo27q03^!8@IRLao<V<=4L95f46c*V(',
    'uZvqKq5^=Hh=R$!FX;4Iv(hU6|Lfvbil_jfC8A{VZwq>Z&Z4p@{v8l*qi6{LS|Tc@_^x0u>aA+K^1lJ$c8Zn&pe3Sa%5MrrlfkBOsD2u9?x1K109qm%ruv>>',
    'G8^q$r~2n1=T3^20H7tJW$JGUW{b(8b7_8win}OU0)Uo?j%mIlSgdBJ-mU#LD(<Fe2>@CmdZzt`V6|CX29NHyY`KS`B>-rN7?|#Q!DhF*jb8ol*>W#MO90Rk',
    'F*5ztg56>Bn0$smJ`C=oXbAvXA|__IR&Y4&UbEl$=ZC@l6fFTjOT^5KR|-y-!)FPY-ud)+fTAS;Xo*;u={mvXcKWSB^Lw8j4^p%Q04)(KGhZdRJ+6Q)WO?`F',
    '<{^rf0H7seW0q?KkJlZvhpq2_+&oOt5&*PB?96(F;PrVzj)?7p>4QfoS^|KUh=bWK7kqwi*cr8dG=1<WMN0tC5^*y7#ezTJi@0Kr4<{%dqi6{LS|TpyxKs!P',
    '{ZV(^`SAqB;}k6cKug5UoEHkgP$1?>xIUQzd4i%P0BDJLnCmhj6b{C{N%v<{AWu@X1OP1&FLPfcgd?GZFXj1klI1CimH?n7;$xmmgh(`;^ryX_PqI8s(Gmc(',
    'MEuNqfe?*FQh|)`i)ox^C|Ux5mPmm4&KF|wXgYZ3|7sfNcN8rFKuaXZ{AUaCL@X1^2EJS<c$T6i0BDJXSm0bCk&NGkbHT3{3ZA2A2>@CmVHP}7NTw3mNIrDN',
    'QpEEVEdfAFB*H@H38{247cGR(S&Ddpq9p)mi9}iWEFqmq<zx4evlcskPtg(pv_xVoa*mL>OBdqB=y{7BFH*Dw04<R?i=H9eWi$7QQtZs-l$R)40)UoCg2lcT',
    'vbnorvK&8mIpt-FmH?n7l4S8Og<L*cN>vhPFW9_7(Gmc(L{jX_W1xH?S58-x=P%g2O3@Mkv_#VEt3#T?eZG=;NL{cc;13in0YFP6!@f8|xi1!~ceV5-TLNCA',
    'XbAvXB6sZb1CC<p{vlh>T(s%nb&8e%pe2%JpB`|O%Eel)ad+9KgEuHz0)UoCj(v8(QLdEg`DXUQZ4GZyv;+Vxkv#k4fTL0^HwurrOSd)rk)kC4Xo(cq#|IqM',
    'hf4GQDSz?Ci9b=a1OP3Od-mZ0$3w09SZo!X7jK++i=rg}Xo(crM+Y3W`omMHeeZT%Ebul(O90RkDX|X@IO>gBtK2DiJ(ml-L(vidv_#76{R56hv)-<BOMc%K',
    '0`F3^1OP3O3VZi}qxsnARD0!M;2MGVC|Ux5mPnPocfj%Z)a*X=E8);p0`F6_1OP3O2lmcypr_VjuQsSgBi9LhK+zHav_xv`&tE95_EWz;e2B-c6!?&$B>-rN',
    ')Y%`uAKIPPpfRd_eP8gAz(*7<0YFQn!G7P}ce?Fi^SOS`jl>56f2L>&09qnV_S@dO+v|)T$BpyuJl+@hn4%>BXo)<sUw6j6e)sul(meN8<z0bKC|Ux5mdF$P',
    'W#8H#^v12}<N5bC?+JWL(Gmc(L|W|UUFBfdpR{LBm)s1!Bk&nTO90RkX|td9e8bUT+L^a5yL<Xm;B$(W0H7t(VgK#OM$f}pchSD|cIyv;FDP09fR;#?{kva!',
    '9*^d|W#{tyv)={2q-Y5MS|UC6|J}@Z^1SG;y4T#${U-1gMN0tC66v#l_8ODvcsW@2uDb*LRp4uimH?n7GGKr21g5jeYPjiNd&~HXz&8{v0YFP+$o^WVXY=WL',
    'v>jZ3kNLB}w-hY_KucuAeypPN#ccDu8-C}e^e2JuC|Ux5mdG<hON-@vJKm4JcNhDg!1oj_0YFP+%tpiIYO$LfzJ1&KufPu!EdfAFWWt_T>*aoW9FK1%@FPV_',
    '0MHVdvh`+ln4KnUax;OSC|Ux5mdI?gT_5Ly>6}e(CU5~oO90Rk+3q%{g>Xg|Y<4q&3n^LxfR=XqtzapdugQ|lZzgaNMN0s-oBd%YT!|Ok4Oy|p%>*u{XbHgX',
    'aNLX5k|l<mtl9Er0+-Mq|4n##J)REYjdb;jAtxJlvwuIxxs;-%x0jRPDA~%^%U6w5C*CWMa)(x=mKa@nk2PctI8}Co*W}IwZGKBM8_p;1;}3Vfbfgf=CCc4m',
    'yOydxKRz{@ol2{;-fUOn`sg%YOlN{&uRl1*c8UoVGXC;Lj<fk<tG8H9>b=rt_egzig;yrmXk+n&QD-*XrNa5(ea_)@RRgt(zZnfRB9BkKOmdj+7qZ3DxI1l^',
    '>&u7rp|$G>MdHC`w319z&jQK_e?7gtP1O>u$gD8Rh(@Rq8=N}1MQZXpqBgxJ=}HHzzFedbvM0(hcgCBl=7ZUAsq^DmD!t~QK5EaOiv3!*@%%VE&IFUzYQ0$Q',
    '_M7c#eBg{K-(FutE5Sy#lN?lbg;VF&cujso&=$5RU22Ecr}r4~uB@?mB$`SmlG$A5?!K5WRH~(Nz41^Rww@m+y;)~5Y7U;J?QwV6p9{C*we%?8zY%_VVf0m}',
    'HyD@lwRCH?SY1qjM+_)c>PRr;);Lq~MABq;+}VmHug~u(*TWBwPpx(|mhN}5qs(}c%NOpet3jo=t8E(1{o#0$bY;(q;S?|Z^@Y4~EmeuvLet8yvF!whqu!yF',
    'nI%S_U18OQBhi@O;?1TrPM6zLs1!@VP$N*Q$D7GiD>3Ni@^|;sS$VO1m=CM{{bY;r?zKBok$kKisWtqKzOYwv`X7&XoQn',
)),
    (100,'4cf220af0270f868e901ceb4e7884a5eff7a46f751e4651a5e4b8e4b3a6f7104',4669,(
    'c-pnv1$t^h3<l5^cXxMp*WxX%6`Vr%zlWFV!?`kd1?K~1lAlaIw!8PudbM24XVbUWm*>fNG#vDM-A=pJe0pruYt>4*^iVA1bJ<Kfl}yBA(MUKH4ETLskK5&R',
    '*lkve*<>{6by|&DrBujeQi)h36!3Xm4x7bf(C=w?jF0W^j!K0_zh^N4xu;N}GiX2oLZeP$FzKHZAau$UCX4a)fdFAprLfq{?+*kBlOl!9Vf}n<fUu}hI9&Gc',
    '*9Hii5{1j-{QWq9aHvpteD41r2M{g=3SYq6I|6|4&?^EVfBy&o!bh$MMS_Ea28aN)A`%M^4;mms#EMuVIy%mPh|nq$srdLf10qJMNM(|fO9O}mr6Q9{PcIE1',
    'QiO_JAv<$50g<6o6iWHIs|ko4nW9uF&K3Yb6sQ!HT6w+z0HQ>ss5Pn!Wd;xx8bza3Un(<zsF5gIo#tXO14M&D(do69iy0tV1d86EyHYX%(UDgSM*X#t35cGw',
    'Vl)}97G^*UWEGRyc)c(KVkD`UEv6gg9}p8c#bPzzD*u3(NhwyF<z|xs#6m`~*{!#m3?Nn#irrzu(8>U@5my{eJC;@kh@G(FbU83JOh6n&6_?wItziP<B&fJO',
    'E{ts%5En7U<8@<g%Ye8EDPErkbMptpLqzfUz1W*SAYKBBKj6a=F#z%5R{}vlo`?a6AGZ<=1#kr!KmvG`P&kM$$N&<=se~gToN)<|5I!Xm4dabVfZ!Tm(W0>k',
    '?ob8@t|3`09>pKZ0KqdPizi|Pq8}hQhGdCkoJjNo1pAOInMx1}n1Em&lBLo~VgVBntV6PNCPgsD0)lZ!mdU1x##lhG4au^(4B@a02&N%fE}tbHmI1*sB+D0a',
    'BqBK=7=~npVxCMS2jupUtoTqM75o9YIV5{170CsEKyD4mO63P~!M_T~jUidNQnFgeDS%x6msF{i?KYAMAXoptRBIKdgRBC`wSN}1de!YBtpIW*^Vb_SuZO$>',
    '$mKNNc&z(<2oyjr=H$nxMlgUv0pwDGeQG|2Lr4@rE@aDQ>j~#;-$ezG^Qo`ZZsLAZyrckfHjlMCEdno>7ZgCwC8bWcP3V2}yaLFX4Abp(2)@FeRRB3n7rlO$',
    '@LTUW1(1`z-yifyyeOYh06Ff+gJGZ4yY;C8$WgBxjs_%O$4?YM4!hWBJS6=Ff2;s<&|k)r5rUWgBL$HC%0GD?BiSc7Q~=ql$<HqnL|Y373LyWh<;&|cvfYS%',
    '1(3fw_WJgMa06pc0pz#ByiH$`?s@!I0QtH5)7cy1ZIV9)kndYLn@^GNto$l~eBGD%Vn)Gc%#Q-d=Sf~H=alT<d@F#!8C$Lv6m9u@DS#~It2K4IM4t*E%k^fp',
    'qErE7^S<7#DOEnU?{}LmwcA&ppJlh%F_<(uhs$CMggm}PDiSM{GPy>pQX7mqy~S!WJDfJV$Ln$jf<AvF8VV<pv3Mq%N*9W`e7W*asyC{&X6x~(+iQ1*qyFIe',
    'WjvYAUf-6h`QrU<{c*pg(eLhAYzC9Z=Ws=0flwxwNL6ZuQm5BwO=g49X17>fZimz7_jp6$Krj}ML{sTRGMCR}A4-K{wN|b?KGhrTPP5e?bbI5;aP<22{4!rm',
    'XY0*!^|9N&{{x!?daM',
)),
]
LIFTS = [
    (43,
     [0, 29, 1, 42, 2, 41, 3, 40, 4, 39, 5, 38, 6, 37, 7, 36, 8, 35, 9, 34, 10, 33, 11, 32, 12, 31, 13, 30, 14, 15, 28, 16, 27, 17, 26, 18, 25, 19, 24, 20, 23, 21, 22],
     2072076,2623,'e3f861de7f8e0f221db3e30b17989ac18e497b31e6c29e548a71e996740b4d0c'),
    (43,
     [0, 1, 14, 29, 15, 42, 2, 41, 3, 40, 4, 39, 5, 38, 6, 37, 7, 36, 8, 35, 9, 34, 10, 33, 11, 32, 12, 31, 13, 30, 28, 16, 27, 17, 26, 18, 25, 19, 24, 20, 23, 21, 22],
     616105,2537,'e0ef246cd00dc885377054fa9a27d9efb102a998c4016ef4169b900b31bd07af'),
    (43,
     [0, 1, 42, 30, 14, 29, 15, 28, 2, 41, 3, 40, 4, 39, 5, 38, 6, 37, 7, 36, 8, 35, 9, 34, 10, 33, 11, 32, 12, 31, 13, 16, 27, 17, 26, 18, 25, 19, 24, 20, 23, 21, 22],
     317324,2537,'96a6bd6075b696b4cb69ed9a16a8b30df6c6d20a8ef0c2ea50c7b051a8ae5f42'),
    (43,
     [0, 1, 42, 2, 13, 30, 14, 29, 15, 28, 16, 41, 3, 40, 4, 39, 5, 38, 6, 37, 7, 36, 8, 35, 9, 34, 10, 33, 11, 32, 12, 31, 27, 17, 26, 18, 25, 19, 24, 20, 23, 21, 22],
     155089,2451,'91225856b24aee7dbfee842cc6066871d8a68c4667c6b9dc9e2f9e6b0580c54a'),
    (43,
     [0, 1, 42, 2, 41, 31, 13, 30, 14, 29, 15, 28, 16, 27, 3, 40, 4, 39, 5, 38, 6, 37, 7, 36, 8, 35, 9, 34, 10, 33, 11, 32, 12, 17, 26, 18, 25, 19, 24, 20, 23, 21, 22],
     1420453,2623,'f5561ec2e0f851d8930e4123333c410fc5bea7a0cbd7d93a957b46881053804d'),
    (43,
     [0, 1, 42, 2, 41, 3, 9, 35, 8, 36, 7, 37, 6, 38, 5, 39, 4, 40, 28, 15, 29, 14, 30, 13, 31, 12, 32, 11, 33, 10, 34, 16, 27, 17, 26, 18, 25, 19, 24, 20, 23, 21, 22],
     735512,2451,'616ab8a396bba59e929e40d8566fbdb1d15d0120e16718bbe02371aa66bf9e97'),
    (43,
     [0, 1, 42, 2, 41, 3, 12, 31, 13, 30, 14, 29, 15, 28, 16, 27, 17, 40, 4, 39, 5, 38, 6, 37, 7, 36, 8, 35, 9, 34, 10, 33, 11, 32, 26, 18, 25, 19, 24, 20, 23, 21, 22],
     176524,2451,'c0c04abac018096129f81a2bdf51e61bccb38ba3beae9e2415d4b4e4befc1e23'),
    (43,
     [0, 1, 42, 2, 41, 3, 40, 32, 12, 31, 13, 30, 14, 29, 15, 28, 16, 27, 17, 26, 4, 39, 5, 38, 6, 37, 7, 36, 8, 35, 9, 34, 10, 33, 11, 18, 25, 19, 24, 20, 23, 21, 22],
     108531,2537,'4650c52a56405bf3fe0a591a882832e9b016403b65d2bb560f5f065c78c790f0'),
    (47,
     [0, 32, 16, 15, 33, 14, 34, 13, 35, 12, 36, 11, 37, 10, 38, 9, 39, 8, 40, 7, 41, 6, 42, 5, 43, 4, 44, 3, 45, 2, 46, 1, 31, 17, 30, 18, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     919417,2961,'51c8e7ca5d23189cf65952f10fd479fbebeb9f9f38fff8a1af6674f5af72c74a'),
    (47,
     [0, 16, 1, 46, 2, 45, 3, 44, 4, 43, 5, 42, 6, 41, 7, 40, 8, 39, 9, 38, 10, 37, 11, 36, 12, 35, 13, 34, 14, 33, 15, 32, 31, 17, 30, 18, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     6601114,2961,'d8f6170a5d9653d03fb024a90be2ba65e48d0196d42a4183faa447f17d534a3a'),
    (47,
     [0, 1, 15, 32, 16, 31, 33, 14, 34, 13, 35, 12, 36, 11, 37, 10, 38, 9, 39, 8, 40, 7, 41, 6, 42, 5, 43, 4, 44, 3, 45, 2, 46, 17, 30, 18, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     3542570,2961,'9134f96abd97593f11771f94fe45f1106667c300b2a08c9b84bbc9fa51153843'),
    (47,
     [0, 1, 31, 16, 32, 46, 2, 45, 3, 44, 4, 43, 5, 42, 6, 41, 7, 40, 8, 39, 9, 38, 10, 37, 11, 36, 12, 35, 13, 34, 14, 33, 15, 17, 30, 18, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     1332689,2961,'df4c597e2d7f3d3824c2fc89cba4fcaf1077e363a271adfae345e9388343f5b3'),
    (47,
     [0, 1, 46, 33, 15, 32, 16, 31, 17, 14, 34, 13, 35, 12, 36, 11, 37, 10, 38, 9, 39, 8, 40, 7, 41, 6, 42, 5, 43, 4, 44, 3, 45, 2, 30, 18, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     2290289,3055,'d69eef858992d2a806a722856d59ede05c4ef2c36140acbfad1f03b452595230'),
    (47,
     [0, 1, 46, 17, 31, 16, 32, 15, 2, 45, 3, 44, 4, 43, 5, 42, 6, 41, 7, 40, 8, 39, 9, 38, 10, 37, 11, 36, 12, 35, 13, 34, 14, 33, 30, 18, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     6338551,2961,'72f31f8487c8623804724d2a1f2de25d01c675f9eb0227122e7ef496fbc75674'),
    (47,
     [0, 1, 46, 2, 14, 33, 15, 32, 16, 31, 17, 30, 34, 13, 35, 12, 36, 11, 37, 10, 38, 9, 39, 8, 40, 7, 41, 6, 42, 5, 43, 4, 44, 3, 45, 18, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     1673226,2961,'22b806c22f7c586c3e7968c735aed62cbdd1de6f914e8ba3888c52b59a1ec30f'),
    (47,
     [0, 1, 46, 2, 30, 17, 31, 16, 32, 15, 33, 45, 3, 44, 4, 43, 5, 42, 6, 41, 7, 40, 8, 39, 9, 38, 10, 37, 11, 36, 12, 35, 13, 34, 14, 18, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     7350458,2961,'275dda76296c32cccbef7d7d1ef9296a5c6445259845c734278ed9fd9c222ce5'),
    (47,
     [0, 1, 46, 2, 45, 34, 14, 33, 15, 32, 16, 31, 17, 30, 18, 13, 35, 12, 36, 11, 37, 10, 38, 9, 39, 8, 40, 7, 41, 6, 42, 5, 43, 4, 44, 3, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     4360486,3055,'f4b5c28bdb795facf9c10562039172d11fbb734fa710c38d7381f4146cce45b7'),
    (47,
     [0, 1, 46, 2, 45, 18, 30, 17, 31, 16, 32, 15, 33, 14, 3, 44, 4, 43, 5, 42, 6, 41, 7, 40, 8, 39, 9, 38, 10, 37, 11, 36, 12, 35, 13, 34, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     666455,2867,'b7259ca8ec9d1cea1dc719a0fd3679a28e4e2732de94bb563f50f620bc578216'),
    (47,
     [0, 1, 46, 2, 45, 3, 13, 34, 14, 33, 15, 32, 16, 31, 17, 30, 18, 29, 35, 12, 36, 11, 37, 10, 38, 9, 39, 8, 40, 7, 41, 6, 42, 5, 43, 4, 44, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     2328176,2961,'f776e0a38298897300d37593beadcbc2d08d3d6172cdce1cfd7fed7da85dea48'),
    (47,
     [0, 1, 46, 2, 45, 3, 29, 18, 30, 17, 31, 16, 32, 15, 33, 14, 34, 44, 4, 43, 5, 42, 6, 41, 7, 40, 8, 39, 9, 38, 10, 37, 11, 36, 12, 35, 13, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     1787813,2961,'50e332e553d932e0bb1c8868ef97b212d53b99fcb4ce5a38e04613310823a9b5'),
    (47,
     [0, 1, 46, 2, 45, 3, 44, 37, 11, 36, 12, 35, 13, 34, 14, 33, 15, 32, 16, 31, 17, 4, 43, 5, 42, 6, 41, 7, 40, 8, 39, 9, 38, 10, 30, 18, 29, 19, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     1710219,2867,'ded362877cf70b2336f7757151419bc02d198be97d4ee5d2ea345040d1f2d504'),
    (47,
     [0, 1, 46, 2, 45, 3, 44, 35, 13, 34, 14, 33, 15, 32, 16, 31, 17, 30, 18, 29, 19, 12, 36, 11, 37, 10, 38, 9, 39, 8, 40, 7, 41, 6, 42, 5, 43, 4, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     1160845,2867,'d419000b0942a9914343605cdf42699a02ecf3607992a50c6d70427eb55a9c59'),
    (47,
     [0, 1, 46, 2, 45, 3, 44, 19, 29, 18, 30, 17, 31, 16, 32, 15, 33, 14, 34, 13, 4, 43, 5, 42, 6, 41, 7, 40, 8, 39, 9, 38, 10, 37, 11, 36, 12, 35, 28, 20, 27, 21, 26, 22, 25, 23, 24],
     407363,2961,'fbba454f3243c4c6d1e102f0c030480c66136645839620b88ce5fd82edf61263'),
    (47,
     [0, 1, 46, 2, 45, 3, 44, 4, 12, 35, 13, 34, 14, 33, 15, 32, 16, 31, 17, 30, 18, 29, 19, 28, 36, 11, 37, 10, 38, 9, 39, 8, 40, 7, 41, 6, 42, 5, 43, 20, 27, 21, 26, 22, 25, 23, 24],
     838867,2867,'d8e41742070bed2087ae9fa77f7f620de5cfbee488e43c9ab8c09198845707f1'),
    (49,
     [0, 33, 1, 48, 2, 47, 3, 46, 4, 45, 5, 44, 6, 43, 7, 42, 8, 41, 9, 40, 10, 39, 11, 38, 12, 37, 13, 36, 14, 35, 15, 34, 16, 17, 32, 18, 31, 19, 30, 20, 29, 21, 28, 22, 27, 23, 26, 24, 25],
     5924026,3087,'3c6d70c5519194499a12c88ca4460d08bed57fc59ebe468fe5add970e639eecb'),
    (49,
     [0, 1, 16, 33, 17, 48, 2, 47, 3, 46, 4, 45, 5, 44, 6, 43, 7, 42, 8, 41, 9, 40, 10, 39, 11, 38, 12, 37, 13, 36, 14, 35, 15, 34, 32, 18, 31, 19, 30, 20, 29, 21, 28, 22, 27, 23, 26, 24, 25],
     1113364,3087,'25a6d7eccc9e9c76bb278d456c8b14eb8c6bbef2e1319b15f7295fc1ed0a8b17'),
    (49,
     [0, 1, 48, 34, 16, 33, 17, 32, 2, 47, 3, 46, 4, 45, 5, 44, 6, 43, 7, 42, 8, 41, 9, 40, 10, 39, 11, 38, 12, 37, 13, 36, 14, 35, 15, 18, 31, 19, 30, 20, 29, 21, 28, 22, 27, 23, 26, 24, 25],
     3115249,3087,'2fd6efe9904c10ead3a889d481988380712fe5d28f33b7909a25e12ec4ed9f63'),
    (49,
     [0, 1, 48, 2, 15, 34, 16, 33, 17, 32, 18, 47, 3, 46, 4, 45, 5, 44, 6, 43, 7, 42, 8, 41, 9, 40, 10, 39, 11, 38, 12, 37, 13, 36, 14, 35, 31, 19, 30, 20, 29, 21, 28, 22, 27, 23, 26, 24, 25],
     6094518,3185,'e88dfb6f10e01984a3ed27e69a17054585f70080413d4d15e2218e501f4da9a7'),
    (49,
     [0, 1, 48, 2, 47, 35, 15, 34, 16, 33, 17, 32, 18, 31, 3, 46, 4, 45, 5, 44, 6, 43, 7, 42, 8, 41, 9, 40, 10, 39, 11, 38, 12, 37, 13, 36, 14, 19, 30, 20, 29, 21, 28, 22, 27, 23, 26, 24, 25],
     2974607,3087,'ab8bed8f9ed0d92cdcebff6014ecb97c288d94bc01b0c7a00f21c751454acf2d'),
    (49,
     [0, 1, 48, 2, 47, 3, 14, 35, 15, 34, 16, 33, 17, 32, 18, 31, 19, 46, 4, 45, 5, 44, 6, 43, 7, 42, 8, 41, 9, 40, 10, 39, 11, 38, 12, 37, 13, 36, 30, 20, 29, 21, 28, 22, 27, 23, 26, 24, 25],
     13826669,3185,'f0eab3ebbdc82e5c53e87a79ab1883242f615b9b70c2f658fd48c921a3ae31e4'),
    (49,
     [0, 1, 48, 2, 47, 3, 46, 32, 17, 33, 16, 34, 15, 35, 14, 36, 13, 37, 12, 38, 11, 4, 45, 5, 44, 6, 43, 7, 42, 8, 41, 9, 40, 10, 39, 18, 31, 19, 30, 20, 29, 21, 28, 22, 27, 23, 26, 24, 25],
     13008242,3087,'d590b022e02424ead47fe885e670384a38e43f80a7b7b2c0a5f9fc4a9c046fa5'),
    (49,
     [0, 1, 48, 2, 47, 3, 46, 36, 14, 35, 15, 34, 16, 33, 17, 32, 18, 31, 19, 30, 4, 45, 5, 44, 6, 43, 7, 42, 8, 41, 9, 40, 10, 39, 11, 38, 12, 37, 13, 20, 29, 21, 28, 22, 27, 23, 26, 24, 25],
     4096073,3087,'ad0765b7bd0c0ef2fd9076e529823af0f8e2830bae85b9388126330fe17da986'),
    (49,
     [0, 1, 48, 2, 47, 3, 46, 4, 13, 36, 14, 35, 15, 34, 16, 33, 17, 32, 18, 31, 19, 30, 20, 45, 5, 44, 6, 43, 7, 42, 8, 41, 9, 40, 10, 39, 11, 38, 12, 37, 29, 21, 28, 22, 27, 23, 26, 24, 25],
     2109270,3185,'ce9fbf704133743f112eba84472beb10ab9aae54a1f75e26d25d33a9d4771c4f'),
]
RUN_SHA = '13131e2ab3fd20537afd5de6fdd3a1ae9f630476825c1951aed7129575d6bce1'
STARTER = [
    95,18,93,92,91,90,89,69,87,86,47,84,26,82,62,80,41,78,1,76,
    75,74,54,72,33,70,12,68,48,85,65,83,63,24,61,79,59,39,57,37,
    55,16,53,71,51,50,49,10,28,46,45,44,81,42,22,40,77,38,94,36,
    73,34,14,32,88,30,67,66,27,7,25,43,23,60,21,20,19,56,17,35,
    15,52,13,31,11,29,9,8,64,6,5,4,3,2,58,0
]
CYCHASH = 'b349b185b34fbbf429ddcae3d0e02e719d8b3d9f3bf22964b040853feeedc03c'
CRTHIST = [
    (5, 1),(6, 1),(7, 2),(8, 2),(9, 2),(10, 5),(11, 9),(12, 6),
    (13, 7),(14, 12),(15, 8),(16, 12),(17, 1),(18, 1),(20, 3),(24, 5),
    (25, 6),(28, 26),(29, 21),(30, 41),(32, 144),(33, 143),(34, 89),(35, 95),
    (36, 258),(37, 630),(38, 347),(39, 143),(40, 111)
]
TRACE_FIRST = '83bcaa9d572d54e81a934a59d556c354c0c18c99aba4ea8db9f1acfecefec1dc'
TRACE_SHA = 'a5954801552ccccc397c8da09a3309774d314957bd67c2ebe429bd23a4cbc3f1'

# Fixed fixtures below; the mutation runner independently enumerates AST production definitions.
MUT = {
    "swaps": [("x = s % n", "x = (s+4) % n"), ("if z != 2]", "if z == 2]")],
    "trace": [("worst = min(worst,d)", "worst = max(worst,d)"), ("before != active[i]", "before == active[i]")],
    "compare": [("if a != b)", "if a == b)"), ("int(i >= cut)+int(j >= cut)", "2*int(j >= cut)")],
    "matrix": [("len(data) != n*(n-1)", "len(data) == n*(n-1)"), ("row[row[v]] != v", "row[v] != v")],
    "components": [("count += 1", "count += 2"), ("(row[vertex], other[vertex])", "(row[vertex], row[vertex])")],
    "census": [("rows[:idx]", "rows[:idx+1]"), ("bins[components(row, other)] += 1", "bins[components(row, other)] += 2")],
    "lifted": [("int(d in seen)", "int(False)"), ("((v%2)^z)", "(v%2)")],
    "cyclic": [("[(i+h) % q", "[(i+0) % q"), ("buf.extend(row)", "buf.extend(seed)")],
    "path_key": [("in (word, word[::-1])", "in (word,)"), ("if math.gcd(a, p) == 1:", "if a == 1:")],
    "paths": [("((1,2),(2,1))", "((1,2),)"), ("found.add(representative)", "found.add(y)")],
    "profile": [("for c in range(q):", "for c in range(1,q):"), ("j == q//2", "j == 0")],
    "c3_cases": [("if (n-v) % 3:", "if not (n-v) % 3:"), ("range(n//3)", "range(n//3-3)")],
    "check_payload": [("obj.get(\"score\") != expected", "False"), ("obj.get(\"mates\") != [list", "False and obj.get(\"mates\") != [list")],
}


def test_need(pred, label):
    if not pred:
        raise CheckError(label)


def test_trial(name, f, data):
    row, goal = TARGET
    if name in ("swaps","trace"):
        old = zlib.decompress(base64.b85decode("".join(PREVIOUS[1][3])))
        origin = matrix(old,96)
        if name == "swaps":
            rs = [bytearray(x) for x in origin]
            f(rs,90,93,1543015774)
            test_need(hashlib.sha256(b"".join(rs)).hexdigest() == TRACE_FIRST, "first real switched state")
        else:
            out, h, low = f(origin,[[24031,1543015774,3990,2,90,93,94,-1]])
            test_need((hashlib.sha256(out).hexdigest(),h,low) == (TRACE_FIRST,((2,1),),3990),"real first ancestry result")
    elif name == "compare":
        old = zlib.decompress(base64.b85decode("".join(PREVIOUS[1][3])))
        prior, current = matrix(old,96), matrix(data,96)
        test_need(f(prior,current,89) == ((90,91,92,93,94),((3916,74,1),(3916,74,3))), "changed rows and three bins")
    elif name == "matrix":
        test_need(f(data, 96)[-1] == data[-96:], "matrix semantic")
    elif name == "components":
        test_need(f(data[:96], data[96:192]) == 1, "Hamilton BFS")
    elif name == "census":
        test_need(f(tuple(data[i:i+96] for i in range(0,192,96))) == ((1,1),), "unordered pair census")
    elif name == "lifted":
        p,x,mask,_,h = LIFTS[0]
        test_need(hashlib.sha256(f(x,mask)).hexdigest() == h, "path lift")
    elif name == "cyclic":
        test_need(hashlib.sha256(f(STARTER)).hexdigest() == CYCHASH, "cyclic development")
    elif name == "path_key":
        p,x,mask,_,h = LIFTS[0]
        for y in (x[::-1],[(3*i+2)%p for i in x]):
            test_need(f(p,y) == f(p,x), "affine and reverse invariance")
    elif name == "paths":
        a,b = f(43)
        test_need((a,len(b)) == (18,8), "independent class count")
    elif name == "profile":
        test_need(f(STARTER) == tuple(CRTHIST), "component-reflection exhaustive local histogram")
    elif name == "c3_cases":
        test_need(f(96) == ((0,tuple(range(2,30,3))),) and f(88) == ((1,(0,)),), "fixed-vertex and color cases")
    elif name == "check_payload":
        record = {"order":96,"score":goal,"sha256_u8_rows":row,"mates":[list(data[i:i+96]) for i in range(0,len(data),96)]}
        for key,val in (("score",0),("mates",[])):
            invalid = dict(record)
            invalid[key] = val
            try:
                f(invalid, data,96,goal)
            except CheckError:
                continue
            raise CheckError("accepted broken "+key)
    else:
        raise CheckError("uncovered production function")


def test_mutate(source, data):
    code = source.split("# PRODUCTION BEGIN\n",1)[1].split("# PRODUCTION END\n",1)[0]
    names = {n.name for n in ast.parse(code).body if isinstance(n,ast.FunctionDef)}
    test_need(names == set(MUT), "all production AST functions")
    all_names = {n.name for n in ast.walk(ast.parse(source)) if isinstance(n,ast.FunctionDef) and not (n.name.startswith("test_") or n.name == "main")}
    test_need(names == all_names, "no uncovered production outside region")
    edits = set()
    for name in sorted(names):
        fn = getattr(sys.modules[__name__],name)
        test_trial(name, fn, data)
        loc = ast.get_source_segment(code,next(n for n in ast.parse(code).body if n.name == name))
        for old,new in MUT[name]:
            test_need(code.count(old)==1 and loc.count(old)==1 and old not in edits and old!=new, "unique scoped mutation")
            edits.add(old)
            env = dict(globals())
            exec(compile(code.replace(old,new),"<semantic mutant>","exec"),env)
            try:
                test_trial(name,env[name],data)
            except CheckError:
                continue
            raise CheckError("surviving mutation "+name+" "+old)
    return len(names), len(edits)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", help="optional external JSON, pinned to this exact new witness")
    parser.add_argument("--trace", help="optional exact 174-step ancestry JSON; full edge and pair validation at each state")
    parser.add_argument("--census", help="optional native 33-class JSONL run; check identity, full domain metadata and winners")
    args = parser.parse_args()
    src = Path(__file__).read_bytes()
    test_need(not src.startswith(b"\xef\xbb\xbf") and b"\r" not in src and max(map(len,src.splitlines())) <= 240, "source encoding")
    source = src.decode("utf-8")
    for node in ast.walk(ast.parse(source,feature_version=(3,9))):
        test_need(not isinstance(node,(ast.Div,ast.Assert)) and type(node).__name__ != "Match","old Python syntax")
        test_need(not isinstance(node,ast.Constant) or not isinstance(node.value,float), "integer only")
        test_need(not isinstance(node,ast.Attribute) or node.attr != "bit_count","3.9 API")
        test_need(not (isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow) and isinstance(node.right,ast.UnaryOp) and isinstance(node.right.op,ast.USub)), "negative exponent")
    data = zlib.decompress(base64.b85decode("".join(PACKED)))
    for raw,n,sha,score in [(data,96,TARGET[0],TARGET[1])]+[(zlib.decompress(base64.b85decode("".join(ch))),n,h,s) for n,h,s,ch in PREVIOUS]:
        rows = matrix(raw,n)
        stats = census(rows)
        test_need(hashlib.sha256(raw).hexdigest() == sha and dict(stats)[1] == score and sum(dict(stats).values()) == (n-1)*(n-2)//2, "full matrix receipt")
        print("K", n, "ham", score, "components", stats, "u8", sha)
    if args.matrix:
        with open(args.matrix,encoding="utf-8",errors="replace") as f:
            check_payload(json.load(f),data,96,TARGET[1])
    if args.trace:
        track = Path(args.trace).read_bytes()
        test_need(hashlib.sha256(track).hexdigest() == TRACE_SHA, "trace file hash")
        old = zlib.decompress(base64.b85decode("".join(PREVIOUS[1][3])))
        out,h,low = trace(matrix(old,96),json.loads(track.decode("utf-8")))
        test_need((out,h,low) == (data,((2,143),(3,31)),3985), "174 ancestral graphs exact")
        print("trace: all 174 graphs verified, 143 two-row and 31 three-row moves, low 3985")
    records = []
    if args.census:
        ledger = Path(args.census).read_bytes()
        test_need(hashlib.sha256(ledger).hexdigest() == RUN_SHA, "complete per-class JSONL bytes")
        records = [json.loads(s.decode("utf-8")) for s in ledger.splitlines()]
        test_need(len(records) == len(LIFTS), "ledger number of classes")
    families = {p:paths(p) for p in (43,47,49)}
    covered, winners = {p:set() for p in families}, {p:[] for p in families}
    for row_num,(p,word,mask,score,sha) in enumerate(LIFTS):
        count, found = families[p]
        key = path_key(p,word)
        test_need((count,len(found)) == {43:(18,8),47:(34,16),49:(20,9)}[p] and key in found and key not in covered[p], "3-cut equivalence class")
        covered[p].add(key)
        if records:
            v = records[row_num]
            test_need((v["p"],v["idx"],v["path"],v["mask"],v["score"]) == (p,len(winners[p]),word,mask,score), "class, path and winner")
            test_need(v["start"]==0 and v["stop"]==(1<<(p//2)) and 3*p+2*p*v["best_tests"]==score, "full native mask interval and orbit score")
        raw = lifted(word,mask)
        test_need(hashlib.sha256(raw).hexdigest() == sha and dict(census(matrix(raw,2*p+2)))[1] == score, "fully developed non-Walecki lower bound")
        winners[p].append(score)
    for p in (43,47,49):
        test_need(covered[p] == families[p][1], "all canonical classes represented")
        print("p",p,"3-cut",families[p][0],len(covered[p]),"class full-graph maxima",winners[p])
    raw = cyclic(STARTER)
    test_need(hashlib.sha256(raw).hexdigest() == CYCHASH and dict(census(matrix(raw,96)))[1] == 3800, "q95 40 good directions")
    test_need(c3_cases(100) == ((1,(0,)),), "order 100 C3")
    print("q=95 rooted reflection conjugations",sum(y for _,y in CRTHIST),"max",max(x for x,_ in CRTHIST))
    n,m = test_mutate(source,data)
    print("AST production functions",n,"semantic mutants killed by CheckError",m)


if __name__ == "__main__":
    main()
