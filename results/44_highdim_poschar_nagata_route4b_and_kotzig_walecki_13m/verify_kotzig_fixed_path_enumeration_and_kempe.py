"""Standalone exact graph certificates. Python 3.9 stdlib; integers only."""
import argparse
import ast
import base64
import hashlib
import json
import sys
import zlib
from pathlib import Path


class CheckError(Exception):
    pass


def need(test, desc):
    if not test:
        raise CheckError(desc)


def core_graph(n, data):
    need(len(data) == n * (n - 1), "wrong matrix size")
    rows = tuple(bytes(data[i:i + n]) for i in range(0, len(data), n))
    for v in range(n):
        need({row[v] for row in rows} == set(range(n)) - {v}, "column is not the open vertex neighbourhood")
    for row in rows:
        need(all(row[row[v]] == v for v in range(n)), "nonreciprocal mates")
    return rows


def core_blocks(a, b):
    seen = set()
    cycles = []
    for v in range(len(a)):
        if v not in seen:
            circuit = []
            x = v
            while x not in seen:
                seen.add(x)
                y = a[x]
                seen.add(y)
                circuit.extend((x, y))
                x = b[y]
            need(x == v, "unfinished alternating walk")
            cycles.append(tuple(circuit))
    return tuple(cycles)


def core_score(rows):
    good = 0
    for j, a in enumerate(rows):
        for b in rows[:j]:
            todo, seen = [0], {0}
            while todo:
                x = todo.pop()
                for y in (a[x], b[x]):
                    if y not in seen:
                        seen.add(y)
                        todo.append(y)
            good += int(len(seen) == len(a))
    return good


def core_refs(n):
    p, steps = {88: (83, (1, 5)), 96: (89, (1, 5, 7)), 100: (97, (1,))}[n]
    hs = [0] + [h for a in steps for h in (a, -a)]
    refs = []
    for c in range(p):
        buf = bytearray((2 * c - x) % p for x in range(p)) + bytearray(len(hs))
        for j, h in enumerate(hs):
            t = (c + h) % p
            buf[t] = p + j
            buf[p + j] = t
        refs.append(bytes(buf))
    return frozenset(refs)


def core_groups(rows, x, y):
    back = {row[y]: c for c, row in enumerate(rows)}
    hit = {back[x]}
    groups = []
    for v in range(len(rows)):
        if v not in hit:
            orb = []
            c = v
            while c not in hit:
                hit.add(c)
                orb.append(c)
                c = back[rows[c][x]]
            need(c == v, "palette not a permutation")
            groups.append(tuple(orb))
    return tuple(groups)


def core_trade(rows, x, y, subset):
    next_rows = list(rows)
    for c in subset:
        buf = bytearray(rows[c])
        u, v = buf[x], buf[y]
        need(u != y and v != x, "traded row contains the axis edge")
        buf[x], buf[y] = v, u
        buf[u], buf[v] = y, x
        next_rows[c] = bytes(buf)
    return tuple(next_rows)


def core_labels(rows):
    k = len(rows)
    n = len(rows[0])
    one, two = [0] * k, [0] * k
    tags = [[0] * n for _ in rows]
    for a in range(k):
        for b in range(a):
            cyc = core_blocks(rows[a], rows[b])
            if len(cyc) == 1:
                hits, pick = one, cyc[0][1::2]
            elif len(cyc) == 2:
                hits, pick = two, cyc[1]
            else:
                continue
            hits[a] |= 1 << b
            hits[b] |= 1 << a
            for x in pick:
                tags[a][x] |= 1 << b
                tags[b][x] |= 1 << a
    return one, two, tags


def core_sweep(rows, refs, labels, pairs):
    n = len(rows[0])
    one, two, tags = labels
    threshold = {88: 10, 96: 8, 100: 11}[n]
    present = len(refs.intersection(rows))
    base = sum(bin(s).count("1") for s in one) // 2
    top, far, masks, maxorb = -1, -1, 0, 0
    for x, y in pairs:
        group = core_groups(rows, x, y)
        h = len(group)
        maxorb = max(maxorb, h)
        gains, losses = [], []
        for i in range(len(rows)):
            diff = tags[i][x] ^ tags[i][y]
            gains.append(two[i] & diff)
            losses.append(one[i] & ~diff)
        orbit_bits = [sum(1 << c for c in orb) for orb in group]
        allbits = sum(orbit_bits)
        # Per-orbit difference in number of surviving original whole colours.
        lost = []
        for orb in group:
            changed = core_trade(rows, x, y, orb)
            lost.append(sum(int(rows[c] in refs) - int(changed[c] in refs) for c in orb))
        for mask in range(1, 1 << (h - 1)):
            selected = [u for u in range(h) if mask & (1 << u)]
            left = sum(orbit_bits[u] for u in selected)
            miss = len(refs) - present + sum(lost[u] for u in selected)
            if bin(left).count("1") * 2 > n - 2:
                left = allbits ^ left
                miss = len(refs) - present + sum(lost[u] for u in range(h) if u not in selected)
            members = [c for c in range(len(rows)) if left & (1 << c)]
            other = ~left
            delta = sum(bin(gains[c] & other).count("1") - bin(losses[c] & other).count("1") for c in members)
            top = max(top, base + delta)
            if min(len(members), miss) >= threshold:
                far = max(far, base + delta)
            masks += 1
    return masks, maxorb, top, far


def core_cycle(seed):
    q = len(seed) - 1
    rows = []
    for d in range(q):
        idx = tuple((x + d) % q for x in range(q)) + (q,)
        buf = bytearray(q + 1)
        for x, y in enumerate(seed):
            buf[idx[x]] = idx[y]
        rows.append(bytes(buf))
    return tuple(rows)


def core_poles(p, flags):
    n = 2 * p + 2
    path = [0] + [x % p for j in range(1, (p + 1) // 2) for x in (j, -j)]
    row = bytearray(n)
    row[2 * p], row[0] = 0, 2 * p
    b, used = 0, set()
    for x, y in zip(path, path[1:]):
        u = min((y - x) % p, (x - y) % p)
        c = b ^ ((flags >> (u - 1)) & 1) ^ int(u in used)
        i, j = 2 * x + 1 - b, 2 * y + c
        row[i], row[j] = j, i
        b = c
        used.add(u)
    end = 2 * path[-1] + 1 - b
    row[end], row[n - 1] = n - 1, end
    rows = [bytes(x ^ 1 for x in range(n))]
    for z in (0, 1):
        for t in range(p):
            image = [2 * ((x // 2 + t) % p) + (x % 2 ^ z) for x in range(2 * p)] + [n - 2, n - 1]
            buf = bytearray(n)
            for i, j in enumerate(row):
                buf[image[i]] = image[j]
            rows.append(bytes(buf))
    return tuple(rows)

def core_dist(rows, base, refs):
    sample = set(rows)
    da = len(base) - len(sample.intersection(base))
    dc = len(refs) - len(sample.intersection(refs))
    return da, dc


def core_unpack(chunks, count, digest):
    raw = zlib.decompress(base64.b85decode("".join(chunks).encode("ascii")))
    need(len(raw) == count, "encoded length")
    need(hashlib.sha256(raw).hexdigest() == digest, "encoded digest")
    return raw


def core_2opt(q, word):
    encounters = []
    for j in range(1, q - 1):
        a, b = word[0], word[j]
        u = word[j + 1]
        if (a + b - 2 * u) % q == 0:
            encounters.append(("prefix", j))
        a, b = word[q - 1], word[q - 1 - j]
        u = word[q - 2 - j]
        if (a + b - 2 * u) % q == 0:
            encounters.append(("suffix", j))
    return tuple(encounters)

DATA = {
    "base88": ((
        'c-pO*g?b`M6h?7(cXxMp*91s%@B6>W{<FI?6Cr^HUf{rY`gGl@>bIBI)A2x0``vc4UM&~%*>o}<4F~;Rx6^Jl8}(YXQZ5w>`CK-W',
        'P9+oZSTqt21p|Jc*W-3M9d?`5Vm28KdYx9IRw-F7lZquG#k1_~<yCY#(({AJtdL8jV&y?02UsjR(cwX4R!U_O)lsEX04x!U==dNq',
        '%j8n^i6I4GsYFbt2a)9pnMR~zNC8+Tm5}H$WQ9_$6&v&nDFEX^lK3HHrAncb;0G8|09MFlBzXi`rB>>tzkYxr1z@E@PSOXE)f$yS',
        '_U~V3=mr>VknDc4Myoc;|NH9<-2kHvlHX0%>NF<B|56y90Y)37xR<QcYt72vQW%~AMjNEOldL!BEUG`c8J+<~8>G6AY%uDr>c6@f',
        'o&iQ1q`r%6G#PA~cMp=`8DO+QntRA5v(c`7{~#Hj0Y)37y@PDFm>jwfi7-3^j5bJjJK172JM|wEVR!}@ZIJ$EvejmB89v3w@C-28',
        'Aj7R>o89U*evXgf8DO+Q#v93Yhs|U9k~PCKz-WU^w~-xAyVv|RYldfl(FU1sB0F6UpXJO8!|)6++91m<WS86Nx1M`p7@h$}8)UtK',
        '?Dn_<wzIDy!!y8WgKWad9<MuSKmRH+JOhk2$S#=d^?5>$Z(eeSXMoWLIfRmZes9?M-Am5!3^3Xtr$Dkl;ETAvT|O9|0Y)3-5=IUL',
        '{ZaS#%Ll_Vz-WWqg2=&8Am;gDVPbd&7;TV82ssoE#=So+ObpKeqYd&3AcrHNgzv{CkKq|$v_Zb>$&qL{>Hm4jV|WG_ZIJ(Jax@l6',
        '1uiV649@_g4GLUKj>V(t;HAZs;Td4GLBT7@@kA^Wy0}a;JOhk2D0Ce;k&I`<mzQaVXMoWLg|8wfQ;A&UiUGjz3^3ZD$Tj3tI+>4N',
        'GXNN#0Y)1Xy@H(1qzbXCMhn9;z-WVFm&uuIx){H1v@kpaj5a8Kk(|wCN{K6n7Q-{ZXoD^tWfi%6ww%0nXfZqkj5g@fQ8r)5RZ>@v',
        'LxyL7(FR>Oa2AUBYWn(d$nXp>+Mu5goW)Y1mJu*$8J+<~8}#FWvs5nDvqA<f!!y8WgMK=2mMf)3PS6Nvcm^14&<_XBO10d~3mf4K',
        '&j6zh`u@OKtyNkDftv${XMoWLeS6@n)vN8I(9HqEGr(wrzB_Q%8?{c!EpT(tV|WG_ZO}Id&PKD|Eqgse$qdf`qYXNL;B2-Uy^7x_',
        'n9T4DFxsHA2hLWz*{=oz!pRKJ0HX~$x65sJT7z0RbOV{;8DO+QXZE6<ZhKgdMs6W9JOhk2=<ANL+v|)P@z_mdhG&4$27TGr_4?g$',
        '^Wu%;H)MuqfYAnh-hK54y-DkeyUg=shG&4$27THi4Tk+``>I>gvt)*6fYAnh+{p|_gIVXw``2@1hG&4$27TCXjK;%x_v)M7Gh~Km',
        'fYAoM-xZ7}qeV}^o$*&P!!y8WgWk>V$#lHz3%ZT|LS}dd7;Vts2|JxlRs(_e+@Hw|&j6zh`ZEV-^XYmh_y+wGnc*2=v_Ze8)qFAA',
        'jBdD_|43$d1{iJ7|1)K=oNvcB-THqZGdu%~Ht4^Vf4N%hCO3Xhcu!_{1{iJ7zw7gAz1&Z4{!;Od%<v2_+Mr*n=z6nyn%(gY<S&`w',
        '8DO+Q@VwcspXYadUHL<1cm^14(0sPtZ4UQ-xA{$Gcm^14&|<gW9+%4pkr|!=MjNz$+MQOkdJvi68DO;W^t>0Xx3qo`nc*4W{qFhj',
        'B;M?Iw0RJj;Thnk!|_?N#e<~ngUAfe03S~W>FyN|l6DUwGd#b&oJ2?2{^e0$vEH@u_R6Gr-OBe;liH#b=^a{^Sz%P!16G~e;Eeeb',
        'URyX5%;h~rU%HYE)g#eXywgqf8`;{pFfEk_)!us29JLqEv*TvCl03<F^V9OcVtRWyYGpf#QDs(~bYhLuBsVB+eoN4$cX)knk2Pcu',
        'L}TGdG8Io`Yw1R@lrL0!<xDeIpLA#K%5c@+Ok3m5@-QE4M{6loiiJr1MtFFVjYzK`*+FAf*$q;i+u}8;9a>x1V|1AVNnbkR48;@C',
        'm_HLt<qO$dxl%0E2h~x#(`@w@-P*V@+|8e+z4d7+-cPo(qw;z6`oi+JwNxiID4*p=txYX4%Jd$q&#ZBV?2)J`ZV9IRj;zaF@RrJf',
        'YA&2<#@dNwEnOM5@{M9|-dT?7gY9fT>8|<<(Qdq%9u!ZiH{#RF>p#<26*v',
    ), 7656, "a9b10f3e76cb496d04f168cb4a7a61d3a67ee3f69cfcff09a5bd2aa7a6992f3c"),
    "base96": ((
        'c-pPn1$t`98iirp-QC?1ToT*@1lJ@b^Pk0Cr@L?Wkq8h*@IFxA-t|+(%jtO7lPz1XmW%oGY&v-wkA{POuiI(2nvV~SdaYV1mx_h_',
        '{ar4bNvD#Dcq|$Thk^mW&+Bo!oDRFqYB8IP2E9(JQLB^+E~65$NGN!FmG0!5x0hE4WXCo)6S$m8C1RmSAloap5&(kJk?h&_W&&4G',
        'nN%be$`8t&ObS3KIFSR}-Av$0Di=#cilb_;kjntz>pC6T{$>JKDJ4=dCF%oJD&zpLAmqdjHxsy8DwC)Lnxlqd$pK)=iQq>|w-RJ>',
        'sanVx*HSDw04zBXvfBxAg-j#T2@G6EvE%?`QV9{Un|%g_Qmz&2g(f4{Q!F_ExlBsLOn4(fsZ!`91`#N3pjdJMXo*Oe=r)2%t<+16',
        ';vW<@QY;7nv_zy#d=o*fQ5j?=$zLCan<$nX09qn4Cb@;6(W;Gdv-Ix|!_5>+4gf6?Ig{Q%(CRcMg+=zy*TpRqQ2{_pM8Ra=7j$~9',
        'S!tF3|Lfvbil_jfC8A{VZwq>Z&Z4p@{#_7mqi6{LS|Tc@_^x0u>aA+K^1lV)c8Zn&pe3Sa%5MrrlfkBOsD4^<?x1K109qm%ruv>>',
        'G8^q$r~2n5=T3^20H7tJW$JGUW{b(8b7_8win}OU0)Uo?j%mIlSgdBJ-mU#LD(<Fe2>@CmdZzt`V6|CX29NHyY`KS`B>-rN7?|#Q',
        '!DhF*jb8ol*>W#MO90RkF*5ztg56>Bn0$sm9t`fIXbAvXA|__IR&Y4&UbEl$=Yzrh6fFTjOT^5KR|-y-!)FPY-g)$RfTAS;Xo*;u',
        '={mvXcKWSB^LvjT4^p%Q04)(KGhZdRJ+6Q)WO?`D<{^rf0H7seW0q?KkJlZvhpq2F+&oOt5&*PB?96(F;PrVzj)?7p*9VVKv;+Vx',
        '5eKtfF8KW3urq4^==H&)6fFTjOT@|S7YqJ?FXD<hK72v(7)46}&=PSm$E89b=#RSN&W~SEJWkOP0JKEh%z2>@3<YAIgzJ-6AWu-V',
        '1OP1&4|826gu=nNH|hTD708nmEdfAF#LL_l3E@a6;Y)cweaZ3^MN0tC67ez5B|;<`PWsc{&tI}UP0<nnv_$;Odw~#*MN)x`?~B(s',
        '&rq}k04<RK^PMlm;?Z<4>;LLC&a)IP0YFP6$oyvu@kA^W$_2jMD0q&dB>-rNgjnEQA(4z{!*{{2Hwu17(Gmc(M8Yh1rjSe}a*_Mc',
        '8Cwy*r)UWPS|Sk^I!{QYlXua4_?)eX=P6nOfR;#<h0hYwnbdu(5IJkJ;{}SA0H7rjW07-&Og5d57o+EGcDzW@5&*PB;w*ZGkj-TZ',
        'iBjy$?Ua`&S^|KUNP@+_7IJslVzL}RcRS@}ik1MNC6Z+EFNM4NTq#vaoV{W53Pno*&=N_pFOPxl^LOQRHF^Gq&8rkG0YFP6&AvLM',
        '$rtV`nOf?Ck$~4IS^|KUNQQlJgi<KxtJ!+`l97PdDOv)6mPnR;e!x*I6>7Og=Axm4Hz-;HfR;#(eR{xADi`Z_582Cx4*o#V5&*PB',
        '?$~Ds9OX)>asQaRaIE2v6fFTjOXQw?a==lkmLKxXyGzF!-lS*=09qn>_VEEnwN`m7wC*n+oOp|(B>-rN6xfFc9JPA2S#0N>7Y|On',
        'P0<nnv_y*RqXUk5qt+^Q3U1fM0`E|?1OP3O68qqQqw!F0m%Bx;=W>B}DOv)6mPnbsf57qZ*yvPxCBN?qf%hm{0)UoCg}r;g@z{Lm',
        'R{P~(;2MGVDOv)6mPnPocfiqXJ@#sYN;q_tzy}m90YFQn#@_i2)M_{T^<gy{xlZ6iik1MNB~oX9{z7SYT7$-@7LQ#i@DW8z0MHU?',
        'us?o3bh_=~!?^zSeZfZpA5*jh04<RR_WN|-?R7?vPmObKBt8)M6Gck^&=PrMzs=sges|oQJe+su@xH((6fFTjOQgwuos9c~-cxJ(',
        'c<!yry8@q5v;+Vxkrw-9ZXFE!llH86{=Ln60-sT|1OP3OHv4(19F7Ll&U5RMo1u3E{!Gyl0JKCp?5CM;G#<{n^Y&$TPk#!0PSFwo',
        'v_!h>zlm)8G<xnWI+xyV{UPuLMN0tC66vvj=cT8~c-~)jFTX$gUEoWKmH?n7(r5plW+v08#bDLD=7#P!fv+f90)Uptfc-OTOlOnj',
        'aNWP|4)9ljuPIsrfR@OR{XGfHo~NtPW^nB-<1Yf=P_zU9Es+uXYoC6e&(`DZ@cMhqp9Q|9XbAvXB4hSr7o9JjH&46KcWz3568Mgy',
        'B>-rNJTbJiSkAYT{rG!#vHuBtPtg(pv_vLsJX)?6yXoQEx4r)g{6NtX0JKD=>}j=L?q|oz<YodtQnUmBEs+^pZ&rur)09nbCh!wQ',
        'O90RkdERW-$GKoOXS16LTtLwh0JKE5yUl4Kd?pL_d^3RyDOv)6mUjECU@4lf$&$@)CU6l&O8~Z;{b46ui5J@qS+T{<1TLm%3Bc}f',
        '+>6$dC6=75+45!rm(U;oO?Y`do(|%TboGiQCmVLNe?Q2%l%l1#my_Tq*~-?(SBX?4Rw!k1i`J%g7+rdgRb|#Vb#{Z-<W2-r{!BC%',
        'zEAq%fov!p$;a*<%dKLk-m4Cpg@;nN(yk2~{ncbM-pvoQ(|WXg+E2I7f&~>a{_;k2VuNt2Ut5nm$HBz}QjtI44ap-xRa_HInKMR{',
        '-IBMtOU_EsQ^w3)Z-qO_SUNEr-92S<v-?S5`8;1#Yx_p~)a>;K-HmJ|QI6G$>FW!5<61gXueD3_-nb<ip-OD<>f{!w$?u5T!k(l{',
        'AF%rFBF>OKk&n4E^;Gpfn2VRXg?=qtNk0x7<IcQQ9F%(xPtDQsSuky{Bn#0_v5}o72hOPS?e#^3k0RSi4l1+4s<UgHCbvOpQ(Lqy',
        'y~F79d%U4=AQ+2BqN#KunY+tm3&s0<rCKUC9%}Vb`>8qYuezJ@<FGaBOoU7Eytf^!rAPUmGQwX^FK?=qW}}lEq$agMDbh={GPA<y',
        'vj?mpcf=WsTavc4BkQ{JcnkhguoA9C8xM(Qs-5ZP`uF)(@v+>icIu<$U_ISF?H9-Ap>Qmo9A>-u8{wxHMqiiuxzV(;Y;5+u^XT>n',
        'ePT&a7FH-@>V#I8He_?=duyTSD7&gPZ^IvGhT4&6FFr`7#+k|V?m54hmDZK*u6}rU?6yQ5fwV6lj#N(?{zhNeD>?lSk9VAl',
    ), 9120, "03b8633fb07a728e43dccfa216033b9030b2b4749e2c9371875e031c494c5b93"),
    "base100": ((
        'c-pnv1$t^h3<l5^cXxMp*WxX%6`Vr%zlWFV!?`kd1?K~1lAlaIw!8PudbM24XVbUWm*>fNG#vDM-A=pJe0pruYt>4*^iVA1bJ<Kf',
        'l}yBA(MUKH4ETLskK5&R*lkve*<>{6by|&DrBujeQi)h36!3Xm4x7bf(C=w?jF0W^j!K0_zh^N4xu;N}GiX2oLZeP$FzKHZAau$U',
        'CX4a)fdFAprLfq{?+*kBlOl!9Vf}n<fUu}hI9&Gc*9Hii5{1j-{QWq9aHvpteD41r2M{g=3SYq6I|6|4&?^EVfBy&o!bh$MMS_Ea',
        '28aN)A`%M^4;mms#EMuVIy%mPh|nq$srdLf10qJMNM(|fO9O}mr6Q9{PcIE1QiO_JAv<$50g<6o6iWHIs|ko4nW9uF&K3Yb6sQ!H',
        'T6w+z0HQ>ss5Pn!Wd;xx8bza3Un(<zsF5gIo#tXO14M&D(do69iy0tV1d86EyHYX%(UDgSM*X#t35cGwVl)}97G^*UWEGRyc)c(K',
        'VkD`UEv6gg9}p8c#bPzzD*u3(NhwyF<z|xs#6m`~*{!#m3?Nn#irrzu(8>U@5my{eJC;@kh@G(FbU83JOh6n&6_?wItziP<B&fJO',
        'E{ts%5En7U<8@<g%Ye8EDPErkbMptpLqzfUz1W*SAYKBBKj6a=F#z%5R{}vlo`?a6AGZ<=1#kr!KmvG`P&kM$$N&<=se~gToN)<|',
        '5I!Xm4dabVfZ!Tm(W0>k?ob8@t|3`09>pKZ0KqdPizi|Pq8}hQhGdCkoJjNo1pAOInMx1}n1Em&lBLo~VgVBntV6PNCPgsD0)lZ!',
        'mdU1x##lhG4au^(4B@a02&N%fE}tbHmI1*sB+D0aBqBK=7=~npVxCMS2jupUtoTqM75o9YIV5{170CsEKyD4mO63P~!M_T~jUidN',
        'QnFgeDS%x6msF{i?KYAMAXoptRBIKdgRBC`wSN}1de!YBtpIW*^Vb_SuZO$>$mKNNc&z(<2oyjr=H$nxMlgUv0pwDGeQG|2Lr4@r',
        'E@aDQ>j~#;-$ezG^Qo`ZZsLAZyrckfHjlMCEdno>7ZgCwC8bWcP3V2}yaLFX4Abp(2)@FeRRB3n7rlO$@LTUW1(1`z-yifyyeOYh',
        '06Ff+gJGZ4yY;C8$WgBxjs_%O$4?YM4!hWBJS6=Ff2;s<&|k)r5rUWgBL$HC%0GD?BiSc7Q~=ql$<HqnL|Y373LyWh<;&|cvfYS%',
        '1(3fw_WJgMa06pc0pz#ByiH$`?s@!I0QtH5)7cy1ZIV9)kndYLn@^GNto$l~eBGD%Vn)Gc%#Q-d=Sf~H=alT<d@F#!8C$Lv6m9u@',
        'DS#~It2K4IM4t*E%k^fpqErE7^S<7#DOEnU?{}LmwcA&ppJlh%F_<(uhs$CMggm}PDiSM{GPy>pQX7mqy~S!WJDfJV$Ln$jf<AvF',
        '8VV<pv3Mq%N*9W`e7W*asyC{&X6x~(+iQ1*qyFIeWjvYAUf-6h`QrU<{c*pg(eLhAYzC9Z=Ws=0flwxwNL6ZuQm5BwO=g49X17>f',
        'Zimz7_jp6$Krj}ML{sTRGMCR}A4-K{wN|b?KGhrTPP5e?bbI5;aP<22{4!rmXY0*!^|9N&{{x!?daM',
    ), 9900, "4cf220af0270f868e901ceb4e7884a5eff7a46f751e4651a5e4b8e4b3a6f7104"),
    "deep88": ((
        'c-rlk!Ak-`6vm$j`W;5;Fo#D-r*3tLghT|7B3odMA!g9QJwynCtg*=A-`-n|ZBxTlDGc6kSoY0)Z-$SzyR!_DqO37+shD2&Tx2=X',
        '4YZz$q9}@@D9Uj&?j~V%V}jc-mYVZT9&0^U8EzUpm-bVQSG9D?Q0w{Msk_Xn+cWE0PeoCbth{C4b$yB^N#|XZR8O=liyhAEE`JK2',
        '{BklVZe6M;TDHZGlWF!;w{>u;-+}VCl;pamo82ZYC%Couxb)SxhnR9JvDN4F`<xNzk)FDiSfcn0U6Cja$Sm%$ZlwVn#5=jU1Spso',
        'Litw2wxnTFAnx4fIt2#q3|h9=mxwK_g<;gVS~Cq82n~tY)|gRYQSFHRndQKS5kkxZMDsA>F!T)Cv!NH@IiJfFPe1+k#m5CT7rt83',
        '(r48*zau`0HRGX4LF|&kh2NgED~j?Dd-;V#iC>6cllV1751)QN08G6<R{',
    ), 7656, "c23f60df4cd77d27559d05d931a475004ad43aad15d904a37fd506dda86b87b7"),
    "deep96": ((
        'c-rlmze~eF6vw}{mzv=X5hC1h;}tSEIAmxc4oAsQ#6dz32g#D*h6oNFI`ohCT}%TN5nE^nc^^3P9`}AfG94fs!TJa3d~WBg|EOY4',
        'bQ1(Y5ClOG1VIo4K@bE%5ClOG1mUtAKISdY>~`)RmKSgn{x7emJ#PQ%_JS&WGz{W0UB@h?d<gMqqDIN|mVphQ?I1a}Ab7rA;SnWk',
        'qeqOyh2$&FQ=*2kMFC`NkP$7YP&Px66-rrTsY#9YsfOx0Po~`}>_YtZq4Q{csN)UVHPqmCqM|5zj_|Zkq&3%Hrx@zbxPIGTWJ3dX',
        'Y^CMn$CfDkX@4B+{NU$YAm?<%>Go36YkQNReRJD0yP954XKI4VReeznnmTkrAf0ox0tMx2!C#Jjr&ONB#49qfCm-xPW5W19u<=7z',
        'o~MgSRp9x!F@EDxSE;bLq%N`4iM_XZ(74WbPV%Mk!pK?}ZFup%MK|wSw8@T$r;m2+I}Yz_-i(4HD0ef={}aLYHk$',
    ), 9120, "8b567bddbd9b8187a44e2d4e393cae00759c4849e31f7489335a1d82f00c6b72"),
    "deep100": ((
        'c-rmS&kKSu6u|L!3OjfSkAi<u-aMOlP|#zr`tN&53`OT}DDwLmV(GT%y(wEJf`c-hcj=xTrbPFLvu$7cldYa|ZtX_-{}!=O0^Ldt',
        'S1FZvyLKHiAXo9^-sHo4vO_)q00000`^)-=YAtPM<XpEx_Py^>%&BB%Rw)=4_zQN#$HV6zTIO6Q-Fh*B1pol+-L}u#jia-xmPWo{',
        'reqtrJ|rh+8zfpJS~!Dk8o6>35!B-@Y$^%tGxJa`lh4l={P*M3yO+3z;rlm{!F7~2s*^eyTW`GpDl{OE',
    ), 9900, "8bc41290d8c44ba1f0d0b4c29edd2a0db3d147366203c256d500dfb2b234e94d"),
    "best96": ((
        'c-rmJp^n2a3<h8W0|SGB00YB-g1~@+kgA#nPSrqF9V#m*7#Ii$*u$S!Z98(hC-7G#a?{4G{s1`VoO8}O=bUrSIp>^n&N=6tbI!T{',
        'Eil1q^IQ2;{c8Z=XI+kgcJZ;^pjx%t#SlQ2Fv+Tm96OGkGn@uEUxrbx6DWYj5@YJR6d`6PJ#vhIn4mC3M9~el-TEPK`}SyvtySxG',
        'Lw-D1d0xJk5k|zn|NnP6*@#Egz1HLBjm^gXd6WMM19-H@GtBE{1!fjT4jFPPsi@s^&bcq41l5yT0D;0iklLM9TpzVDa0o5jtp4U_',
        'NE~?mTHpQ8I>0&)vjEvcdS+;Iw%iN!J>^V27wUV-O3X+^!b(zaP3gpysJ2EFLKV{MLKZYkv(EDFKk;Ngh8M)?I<cq-cM=n(6t%Ow',
        '?L&Q3v;*P7<$1I$yX^Z3LaTbW)GKVyW7})EFMI~DK!$O6_x}NZUO}S',
    ), 9120, "4b0218a78ad68117f7cbec108a57aed6434bda4c8eb22c3abedcfaa56efa5614"),
    "best88": ((
        'c-pO*2~YA`5Qf_UhF(IBT2T?P{E3^JFUHheR73^b_kG_*Ma1&g@AQnHD6+KBG<eFfJb~fq+c^bQ0K*snL;xW`j+O;Ko*Tx`=cZZr',
        '|2fQoy0+{$G8lvm7*X(uoQ14URsE1zB5*DP{f0;645&e0I3t#F1ST>X9+8)Vsv6GiiM^~1hFlOlBCEb&7;qPMcL+?={){(ds&ANv',
        '9oX5n!3e84PsnPA&yRH2Hg50Pr9fN*FUTF_1KNje;nuFKF)o7#WYyQ<2YJ{gY;F*krdP0ivh<e^+W=U{;5JQXv28N>n_T*wUN_da',
        '>{1AkgLcW}Z(RJHP8!KgS!1yTZIa2~IDAb{!}Jt;oDuDjslM@V(^D`t$sX^Dw#aIN{QdStPU2*eJ>G+M$O-B1w=Z%6C#KosZD@n6',
        '`V!LL3V9sH#|TV^?O^NVioajvF&G;~8El)_GTF{wqe{L}F*;$F!Z5a=RkEGGMzws4VsTv7*jR@a$(+B{S}(vtnmyhyS|fkvZ#6j$',
        '>3Q~e+GvUVH-D?i^EkiA9w(s{@>l*=lT(;lV2>xE1#%^StI2aPH_LfEh3?7U^0%5i3$rseSim^CCX>Iz^-l5`b0)=kJOOUW<nOSk',
        'cap!FuXCKoqu`QE{tiRk_;`VrXZCnZxFb`2ha1GlGd$<n;|1Z0td5Ys4T33;`B(OM5!{eRq`wV<=?R}+*yDL{K~{Yu(%<^zM|gZ7',
        'Fr9;GbWX1LTbKL*5BE0MggJCfw)59)5~la!{>d(dX{Nv_+0I|HS(uhZ`BB!`oB@aA>in%uw!r#ek7rG1<lp&Qll%c6CHDBmbVRO|',
        'zqQCEES1^gS8zhEoxe56@Az)9$9Zr-mig=G(o%%t8|U#eHYc;cj>vEDR^U8-#HM8OH!d7rv<gPyo%8sq*-{p`|8;oLIy26SoX7Xg',
        'ma?+{b$mHIh0_!E_@T*yllx!C<P$hKW{<7L3r^Ypy139D<MA1LTyD7F<o?&ih4u)KPTAv9qXnnze_dU|58?2D`{R!W3(ik}-H;F9',
        'V4wTrV*LfD?0;Q02m50Gi2LLBx(iP3e_b{QcjE4l`{P2r1*gnk;j%fvTe!VpkKgJnI5~e^lW*YWnms<Pz2KDji|Cqsjn{YV@mb9U',
        'XUA`UosqBb>Xtn|uGQtr{58!M$d_<=!FhaAKYv>xU%<sV=ka09{4EK@mdNMU`4#8!QLX$fHNWFnhumlNU2-1p*T~<JlY5!9$-U6q',
        '!yX^}&fgM1%j6#DiLl4FRry=4^4BFff{{M<`0mF`%D??}NAAY%UiSF<Xa1J`ZtfZXChMSg5tz=wo96lJhTH{Roi^Bl%b)pcxxCL^',
        'P3{z(-F7J~>*`1TTCVS)SCJDUq01Uu=Z^B%G1&lPkUhSz9ObW5@*oVx+2dYL{-*iskQ~Q&f<5k&`RpKnoskD{z+jIf_BSZ=w~gOG',
        'D&!c%`Z<q#D*k#w?uY&;=du2+|Mh?zHKGHY$KBui-}cEtBN*d6?v(v+msey246w&k-$gn=ctj3l0)FW+^}iYNHvt}z*K%t?yA;&_',
        '=4^lC;1PKhR#ym2{ci^BW_A!gBCo*8G6sEF@;B)B>i02zzPy&rt^`(5Q&O}=l&GT7BckYvp$K~D%8+8xo=`&CP}sC*qajU?h=`$K',
        '6bpJ@gi(`Q3B&dbF47hujH;-J^um-vr%7fbq{X73K_nIqX%Gb^qzr}WIq^dZ(55T+IqFKU@}fM_7NQYpj44GLb4q|_l4>BJPN!qI',
        'C-!hl^rF75V~AdY^3BF*L^>=a!T-s>F$s=op}akY3Pla_5H4z=0=<#hP&lS#5K^k&|BsqhcIYi9l{NY(8q%d3?T`5f|24xy@?(l&',
        '+KcLcWO*XGRw-0bvA9rjFD>`d^iWkL82lflEY{K',
    ), 7656, "8c2942d3904ce28ee21be62e2d579856b95ad27fce718313671639c5b87f5d8f"),
}

EXPECTED = {
    'deep88': (88, 3141, '709399a591b309ef5338f75368d58626a48f61c08a9f0ee7976100501bed649e', 12, 10),
    'deep96': (96, 3861, '0c4fb35148fbc91ef8cd390802527844030b38e7bf1371e4e33b068351fa9046', 11, 8),
    'deep100': (100, 4287, '06109ed0278f1b8da2fbc7360f2ad5c09526589ca671d02c7fc5b55cc564be63', 12, 11),
    'best96': (96, 3987, '74251f227e3e5f1fdf3ede0cf5935cd0ac6deee318eb9d9409abfb4d64ab2d01', 6, 3),
    'best88': (88, 3455, '9d001cc4cd06abd5abca642bb0885b361fe90027fe1a8087bac063de37061602', 87, 83),
}

CYCLIC = {
    88: (
        [
            87, 86, 85, 84, 83, 82, 81, 80, 79, 78, 77, 76, 75, 74, 73, 72, 71, 70, 69, 68, 67, 66, 65, 64,
            63, 62, 61, 60, 59, 58, 57, 56, 55, 54, 53, 52, 51, 50, 49, 48, 47, 46, 45, 44, 43, 42, 41, 40,
            39, 38, 37, 36, 35, 34, 33, 32, 31, 30, 29, 28, 27, 26, 25, 24, 23, 22, 21, 20, 19, 18, 17, 16,
            15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0,
        ],
        '1e85a91db8b3d5e78f661eaa0fda7f1335f42722d41c138ce6393112906056bb', 2436,
        [
            1, 2, 4, 5, 7, 8, 10, 11, 13, 14, 16, 17, 19, 20, 22, 23, 25, 26, 28, 31, 32, 34, 35, 37,
            38, 40, 41, 43,
        ]),
    96: (
        [
            95, 18, 93, 92, 91, 90, 89, 69, 87, 86, 47, 84, 26, 82, 62, 80, 41, 78, 1, 76, 75, 74, 54, 72,
            33, 70, 12, 68, 48, 85, 65, 83, 63, 24, 61, 79, 59, 39, 57, 37, 55, 16, 53, 71, 51, 50, 49, 10,
            28, 46, 45, 44, 81, 42, 22, 40, 77, 38, 94, 36, 73, 34, 14, 32, 88, 30, 67, 66, 27, 7, 25, 43,
            23, 60, 21, 20, 19, 56, 17, 35, 15, 52, 13, 31, 11, 29, 9, 8, 64, 6, 5, 4, 3, 2, 58, 0,
        ],
        'b349b185b34fbbf429ddcae3d0e02e719d8b3d9f3bf22964b040853feeedc03c', 3800,
        [
            1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 28,
            29, 30, 31, 33, 34, 35, 36, 37, 39, 40, 41, 42, 44, 45, 46, 47,
        ]),
    100: (
        [
            99, 98, 97, 96, 95, 94, 93, 92, 91, 90, 89, 88, 87, 86, 85, 84, 83, 82, 81, 80, 79, 78, 77, 76,
            75, 74, 73, 72, 71, 70, 69, 68, 67, 66, 65, 64, 63, 62, 61, 60, 59, 58, 57, 56, 55, 54, 53, 52,
            51, 50, 49, 48, 47, 46, 45, 44, 43, 42, 41, 40, 39, 38, 37, 36, 35, 34, 33, 32, 31, 30, 29, 28,
            27, 26, 25, 24, 23, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4,
            3, 2, 1, 0,
        ],
        'c8702ef389144557aa98cce039f429d7714eeab8657bced20cf0566f52b003cd', 2970,
        [
            1, 2, 4, 5, 7, 8, 10, 13, 14, 16, 17, 19, 20, 23, 25, 26, 28, 29, 31, 32, 34, 35, 37, 38,
            40, 41, 43, 46, 47, 49,
        ]),
}

POLES = {
    88: (419430, 3053, '82cab0bb34aec43f9aefc6a1f00fc1342a542db257429da9b738fdb1d3e3dfa0'),
    96: (1271001, 3525, 'a17242718f44a694fa0345d0c40ee2a4c29035d5107ae17628cd1a0a1a99e606'),
    100: (205007, 3283, '30751237aa3c501856b545de01bb7498031e9db159d0954911c01b02505ac574'),
}

SWEEPS = {88: (3445, (13164, 5, 3423, 3119)),
          96: (3980, (64550, 10, 3979, 3855)),
          100: (4669, (9127, 3, 4651, 4251))}

MUTANTS = (
        'c-nnb+j5&Q5dD=6GwDD>JPmF0;EDSqjM5Px8#NdaNnmIu{r2ukTx`eA16Z6ryL+@3zXiF{;`dJTrVQ3;8f-RTgbg*XcOtB#2=3vn',
        'dk^B^>C6zYI1PAJg<2g_dOF4cy*t<{jc-}Q!i{HU$Kd7)iLuzL$tsn<7$+x}I&Y<2iQbC32*W;x!Nof_3^DYhs2(<ur2|729XTE6',
        '*oNLNG$|NJLCDjd#pu$rXpK(i2JQ_MdZ$zYcN;X?uo87>gs3CBHGOa=>@wwMq0CaW*!oL`34DbdE8RzM3k?PdkG?3c#d{!j2j#>V',
        'k^2dmqwch78z0vnSG;McM7C`z5h|T|ncg;*FI|ib<ko4W5BLQMh{^~^nJ;cm#pU@6wcMmR!`e`xKfnV!D!SFY@I}wstuHqI4mdB+',
        '#n7Vv2fU4;a|sD)M@vT*>h$Pwg41X$DJ!0#ZkMx^*2K`r`~_L67BS>Qo_=HL!+M>N_)iGTX%N*|6U1G+6Pl9`==b%}oE?N{d>6Q^',
        'mnIxkDj9r%LT<ON4;QWfyqR)W$`~;-P~8b5zGhznpvb+f-7N0KJ`>tRF(SrbcQ;^5EljDZf^Ib4XQG|i=eyy3E8k8(HervGS<oE5',
        'y1nj~y?%AWHq-7up-s(}MNdP8t)P=z<5T#k%Z;jpZ}PKSxRye;Mii8Ff@)<Kn6lgfO1Z_!eulr%xfI&PhTJFCHO4HWkj6R<Zr%AF',
        '@4CXwSV56nsp>G}Mz}g05!(95;`)5Wnf@g%JCBxGM_V_zfwL0L4{j=R)z)_Oci7W}QQDH5vXa@#lsx(Q=m@J)^o86BV?!6fpT`LP',
        '!{LuVmfVSId<{5mB=+c_bb%Wb`@<h<;$;ht#Dib5b~3&qmf+*OPS6LBGWPx-IT9Ij',
    )


def test_case(env, name, data, rows, refs, labs):
    f = env[name]
    def digest(buf):
        return hashlib.sha256(buf).hexdigest()
    def reject(fun):
        try:
            fun()
        except CheckError:
            return
        raise CheckError("malformed fixture passed")
    if name == "core_graph":
        need(f(88, data) == rows, "baseline matrix parse")
        reject(lambda: f(88, rows[0] * 87))
        directed = bytes((x + d) % 88 for d in range(1, 88) for x in range(88))
        reject(lambda: f(88, directed))
    elif name == "core_blocks":
        cycles = f(rows[83], rows[85])
        need(tuple(map(len, cycles)) == (10, 18, 10, 10, 10, 10, 10, 10), "cycle lengths")
        need(cycles[0][:6] == (0, 10, 8, 18, 16, 6), "alternating orientation")
    elif name == "core_score":
        need(f(rows[:8]) == 28 and f(rows[83:]) == 4, "full and partial Hamilton patterns")
    elif name == "core_refs":
        need(digest(b"".join(sorted(f(88)))) == "b4e8fabb321e4d2623643e3c9f847ae91e8f44c8f9fc2f0161668b08a923e829", "old generator identity")
    elif name == "core_groups":
        g = f(rows, 12, 8)
        need(tuple(map(len, g)) == (82, 2, 2) and g[1] == (4, 86) and g[2] == (14, 83), "palette orbit identity")
    elif name == "core_trade":
        changed = f(rows, 12, 8, (4, 86))
        need(digest(b"".join(changed)) == "79fed63f49af7c5ed059da400b2b5af1a9000bbc423b82e8215b5bcec6b0e6fa", "whole two-point conjugation")
    elif name == "core_labels":
        result = json.dumps(f(rows), separators=(",", ":")).encode("ascii")
        need(digest(result) == "0e91c30b7385b51f9f0ccec224ed187a5ebe9b36a5d40aef8fee18bded2fd1ac", "pair type and vertex parity labels")
    elif name == "core_sweep":
        pairs = [(12, 8), (84, 7), (86, 8), (3, 1)]
        need(f(rows, refs, labs, pairs) == (8, 3, 3423, 3119), "unrestricted and constrained local cut")
    elif name == "core_cycle":
        cyc = f(bytes(CYCLIC[96][0]))
        need(digest(b"".join(cyc)) == CYCLIC[96][1], "nonpatterned cyclic development")
    elif name == "core_poles":
        need(digest(b"".join(f(43, 419430))) == POLES[88][2], "double-pole development")
    elif name == "core_dist":
        moved = core_trade(rows, 12, 8, (4, 86))
        need(f(moved, rows, refs) == (2, 2), "two notions of unfixed colour")
    elif name == "core_unpack":
        chunks, size, sha = DATA["base88"]
        need(f(chunks, size, sha) == data, "unpack")
        reject(lambda: f(chunks, size + 1, sha))
        reject(lambda: f(chunks, size, "0" * 64))
    elif name == "core_2opt":
        for p in (43, 47, 49):
            path = [0] + [x % p for j in range(1, (p + 1) // 2) for x in (j, -j)]
            ck = (("prefix", 30), ("suffix", 30)) if p == 47 else ()
            need(f(p, path) == ck, "residue endpoint reversal")
    else:
        raise CheckError("unregistered semantic fixture")


def test_source(raw):
    need(raw[:3] != bytes((239, 187, 191)) and b"\r" not in raw and raw.endswith(b"\n"), "UTF-8 / LF source")
    need(max(map(len, raw.splitlines())) <= 240, "physical source line width")
    src = raw.decode("utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        need(not isinstance(node, ast.Assert) and type(node).__name__ != "Match", "forbidden statement")
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "forbidden floating literal")
        need(not isinstance(node, ast.Attribute) or node.attr != "bit_count", "forbidden attribute")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            need(not isinstance(node.right, ast.UnaryOp) or not isinstance(node.right.op, ast.USub), "negative exponent")
    return src


def test_mutations(src):
    cases = json.loads(zlib.decompress(base64.b85decode("".join(MUTANTS).encode("ascii"))).decode("utf-8"))
    tree = ast.parse(src)
    all_defs = {n.name for n in tree.body if isinstance(n, ast.FunctionDef)}
    infra = {"need", "test_case", "test_source", "test_mutations", "main"}
    need(all_defs - infra == set(cases), "AST production function roster")
    actual = {n.name: ast.get_source_segment(src, n) for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in cases}
    base = core_unpack(*DATA["base88"])
    rows = core_graph(88, base)
    refs, labs = core_refs(88), core_labels(rows)
    anchors = set()
    for name, specs in cases.items():
        need(len(specs) >= 2, "two unique mutations per production function")
        test_case(globals(), name, base, rows, refs, labs)
        for old, new in specs:
            need(old != new and old not in anchors and src.count(old) == 1 and actual[name].count(old) == 1, "mutation anchor " + name)
            anchors.add(old)
            altered = actual[name].replace(old, new, 1)
            env = dict(globals())
            env["CheckError"] = CheckError
            exec(compile(altered, "<semantic mutation " + name + ">", "exec"), env)
            try:
                test_case(env, name, base, rows, refs, labs)
            except CheckError:
                continue
            raise CheckError("mutation survived: " + name + " " + old)
    return len(cases), len(anchors)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    parser.add_argument("--export", nargs=2, metavar=("KEY", "NEW_JSON"), help="export self-contained ordinary matrix e.g. best96")
    args = parser.parse_args()
    source = test_source(Path(__file__).read_bytes())
    if args.export:
        key, filename = args.export
        need(key in EXPECTED, "unknown matrix key")
        n, score, sha, da, dc = EXPECTED[key]
        base = core_unpack(*DATA["base" + str(n)])
        delta = core_unpack(*DATA[key])
        raw = bytes(x ^ y for x, y in zip(base, delta))
        rows = core_graph(n, raw)
        need(core_score(rows) == score and hashlib.sha256(raw).hexdigest() == sha, "export certificate")
        with open(filename, "x", encoding="utf-8", errors="replace", newline="\n") as dst:
            json.dump({"order": n, "score": score, "sha256_u8_rows": sha, "mates": [list(r) for r in rows]}, dst, separators=(",", ":"))
            dst.write("\n")
        print("exported", key, score, sha)
        return
    for n in (88, 96, 100):
        raw = core_unpack(*DATA["base" + str(n)])
        base = core_graph(n, raw)
        refs = core_refs(n)
        oldscore, expectedcut = SWEEPS[n]
        need(core_score(base) == oldscore, "archived denominator or score")
        labels = core_labels(base)
        pairs = ((x, y) for x in range(n) for y in range(x))
        exact = core_sweep(base, refs, labels, pairs)
        need(exact == expectedcut, "all fixed-vertex cut masks")
        print("K", n, "archive", oldscore, "cut masks, largest #orbits, best, deep", *exact)
        p = (n - 2) // 2
        mask, goal, sha = POLES[n]
        pol = core_graph(n, b"".join(core_poles(p, mask)))
        need(core_score(pol) == goal and hashlib.sha256(b"".join(pol)).hexdigest() == sha, "full double-pole certificate")
        seed, sha, goal, directions = CYCLIC[n]
        cyc = core_graph(n, b"".join(core_cycle(seed)))
        m = n - 1
        ds = [d for d in range(1, (m + 1) // 2) if len(core_blocks(cyc[0], cyc[d])) == 1]
        need(ds == directions and core_score(cyc) == goal == m * len(ds), "all cyclic shifts and full unordered-pair census")
        need(hashlib.sha256(b"".join(cyc)).hexdigest() == sha, "cyclic matrix SHA")
        print("K", n, "Walecki witness", POLES[n][1], "cyclic witness", goal)
        for key, (nn, score, sha, da, dc) in EXPECTED.items():
            if nn != n:
                continue
            delta = core_unpack(*DATA[key])
            need(len(delta) == len(raw), "delta shape")
            buf = bytes(x ^ y for x, y in zip(raw, delta))
            rows = core_graph(n, buf)
            need(core_dist(rows, base, refs) == (da, dc) and core_score(rows) == score, "deep/record witness")
            need(hashlib.sha256(buf).hexdigest() == sha, "reconstructed matrix digest")
            print(key, score, "distances", da, dc, sha)
    print("AST production functions and real mutated sources rejected:", *test_mutations(source))


if __name__ == "__main__":
    main()
