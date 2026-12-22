"""Finite arithmetic certificates for the specified Erdos 889 phase cells."""
import base64
import hashlib
import json
import sys
import zlib
from math import gcd
from pathlib import Path

A = (1, 9699691, 38798761, 58198141)
D = (93933841, 103633531, 152131981)
L = 7436429
PH = ((1968300000, D, 64), (2700000000000, D, 72), (21870000000, A, 100))
PAL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 31, 37, 41, 61, 73, 97, 181, 241)


class CheckError(RuntimeError):
    pass


def must(ok):
    if not ok:
        raise CheckError("certificate mismatch")


def cells(H, residues, stop):
    orbit = {pow(2, 1440 * k, L) for k in range(11)}
    must(len(orbit) == 11 and pow(2, 15840, L) == 1)
    must(all(pow(b, 1440, L) in orbit for b in (3, 5)))
    targets = {}
    for r in residues:
        for g in orbit:
            targets.setdefault(((r + 29) // 30 * g) % L, []).append(r)
    for p in PAL:
        must(all(p % i for i in range(2, p) if i * i <= p))
        must(223092870 % p == 0 or all(pow(b, 1440, p) == 1 for b in (2, 3, 5)))
    tab = {p: [[pow(b, 12 * k, p) for k in range(120)] for b in (2, 3, 5)] for p in PAL + (L,)}
    masks = {p: [sum(1 << k for k in range(z, 40, p) if k != 29) for z in range(p)] for p in PAL}
    rows = set()
    count = direct = missed = 0
    for i in range(stop):
        for j in range(120):
            a, b, c = tab[L]
            h = (H // 30 * a[i] * b[j]) % L
            for t, x in enumerate(c):
                for r in targets.get(h * x % L, ()):
                    count += 1
                    one = two = three = four = 0
                    known = []
                    for p in PAL:
                        a, b, c = tab[p]
                        z = -r if p <= 23 else 29 - H * a[i] * b[j] * c[t]
                        m = masks[p][z % p]
                        four |= three & m
                        three |= two & m
                        two |= one & m
                        one |= m
                        known.append(m)
                    if four:
                        direct += 1
                    elif three:
                        bit = three & -three
                        off = bit.bit_length() - 1
                        rows.add((off, tuple(p for p, m in zip(PAL, known) if m & bit)))
                    else:
                        missed += 1
    return count, direct, missed, tuple(sorted(rows))


def split(n, p):
    h = 0
    while n % p == 0:
        h += 1
        n //= p
    return h, n


def determinant(rows):
    if not rows:
        return 1
    tail = rows[1:]
    return sum((1 - 2 * (i % 2)) * x * determinant([r[:i] + r[i + 1:] for r in tail]) for i, x in enumerate(rows[0]))


def local(B, H, d, p, records):
    h, m = split(abs(d), p)
    v, _ = split(H, p)
    if h < v or (p not in (2, 3, 5) and h) or (p in (2, 3, 5) and (h - v) % 12):
        return h
    bases = [x for x in (2, 3, 5) if x != p]
    for x in bases:
        _, m = split(m, x)
    if m > 1:
        bases.append(m)
    key = "%d:%d:%d:%d" % (B, H, d, p)
    must(key in records)
    e, b = records[key]
    n = len(bases)
    must(e >= 3 and len(b) == n and all(len(r) == n for r in b))
    P = p ** e
    vals = [pow(x, (p - 1) * (P // p), P * P) - 1 for x in bases]
    must(all(z % P == 0 for z in vals))
    a = [z // P for z in vals]
    g = gcd(P, *a)
    M = P // g
    must(M > 1)
    a = [z // g for z in a]
    i = next(i for i, z in enumerate(a) if z % p)
    a[0], a[i] = a[i], a[0]
    must(all(sum(x * y for x, y in zip(a, row)) % M == 0 for row in b))
    must(abs(determinant(b)) == M)
    gram = [[sum(x * y for x, y in zip(r, s)) for s in b] for r in b]
    prev = 1
    for k in range(1, n + 1):
        area = determinant([r[:k] for r in gram[:k]])
        must(area > (12 * B + 60) ** 2 * prev)
        prev = area
    return e + h


def reduce_box(B, H, rows, records):
    bounds = {}
    hits = []
    for off, ss in rows:
        must(0 <= off <= 39 and off != 29 and len(ss) == 3)
        for p in ss:
            key = (off - 29, p)
            if key not in bounds:
                bounds[key] = local(B, H, key[0], p, records)
        hits.append(sum((p ** bounds[off - 29, p]).bit_length() for p in ss))
    return (max(hits) + 11) // 12


def low(H, residues, B):
    roots = []
    for u in range(B):
        x = 2 ** u
        while x < 1 << B:
            y = x
            while y < 1 << B:
                if (H * y ** 12 - 29) % (30 * L) in residues:
                    roots.append(y)
                y *= 5
            x *= 3
    return tuple(sorted(roots))


def shifts(H):
    ex = [split(H, p)[0] for p in (2, 3, 5)]
    out = []
    for k, inc in ((6, (0, 3, 0)), (12, (6, 0, 0)), (12, (6, 6, 0))):
        d = 1
        for p, v, b in zip((2, 3, 5), ex, inc):
            d *= p ** ((v + b) % k)
        out.append(d)
    return tuple(out)


def cyclo_height(B, records):
    weights = []
    for p in PAL[:8]:
        e = local(B, 30 ** 7, 30, p, records)
        weights.append((p ** e).bit_length())
    return (7 * (sum(weights) + 2) + 3) // 4


def cyclo_low(B, ell):
    # For a positive integer Y, Phi_4, Phi_12, Phi_(4ell), Phi_(12ell).
    count = 0
    bad = []
    Q = 9699690
    for a in range(B):
        if (2 * a + 1) % ell:
            continue
        for b in range(B):
            if (2 * b + 1) % ell:
                continue
            w = 2 ** a * 3 ** b
            c = 0
            while w < 1 << B:
                if (2 * c + 1) % ell == 0 and (30 ** 7 * w ** 12 - 29) % (30 * L) in A:
                    y = 2 ** ((2 * a + 1) // ell) * 3 ** ((2 * b + 1) // ell) * 5 ** ((2 * c + 1) // ell)
                    u = y * y + 1
                    v = y ** 4 - y * y + 1
                    U = y ** (2 * ell) + 1
                    V = y ** (4 * ell) - y ** (2 * ell) + 1
                    must(U % u == V % v == 0)
                    factors = (u, v, U // u, V // v)
                    must(u * v * (U // u) * (V // v) == y ** (6 * ell) + 1)
                    count += 1
                    for h in factors:
                        while gcd(h, Q) > 1:
                            h //= gcd(h, Q)
                        if h == 1:
                            bad.append(w)
                c += 1
                w *= 5
    return count, tuple(sorted(bad))


def masses(n, y):
    hs = rs = bound = 1
    for p in range(2, y + 1):
        if any(p % d == 0 for d in range(2, p) if d * d <= p):
            continue
        for k in range((-n) % p, y, p):
            e, _ = split(n + k, p)
            hs *= p ** (e % 6)
            rs *= p
        q = p
        for j in range(5):
            bound *= p ** ((y - 1) // q + 1)
            q *= p
    return hs, rs, bound
REFINED = (
    (0, (31, 43, 71)),
    (1, (2, 23, 43)),
    (1, (2, 23, 113)),
    (1, (2, 43, 97)),
    (1, (2, 97, 113)),
    (2, (3, 41, 71)),
    (3, (2, 41, 43)),
    (3, (2, 41, 127)),
    (3, (2, 43, 127)),
    (4, (5, 71, 3361)),
    (5, (2, 3, 29)),
    (5, (2, 3, 71)),
    (5, (2, 3, 281)),
    (7, (2, 23, 281)),
    (8, (3, 23, 211)),
    (8, (3, 23, 2521)),
    (9, (2, 5, 29)),
    (9, (2, 5, 71)),
    (9, (2, 5, 211)),
    (9, (2, 5, 673)),
    (10, (11, 41, 71)),
    (11, (2, 3, 43)),
    (11, (2, 3, 71)),
    (11, (2, 3, 421)),
    (12, (13, 61, 337)),
    (12, (13, 73, 337)),
    (13, (2, 7, 29)),
    (13, (2, 7, 71)),
    (13, (2, 7, 113)),
    (14, (3, 5, 71)),
    (14, (3, 5, 127)),
    (17, (2, 3, 71)),
    (17, (2, 3, 281)),
    (19, (2, 5, 71)),
    (20, (3, 7, 71)),
    (20, (3, 7, 211)),
    (20, (3, 7, 2521)),
    (21, (2, 11, 71)),
    (22, (23, 29, 43)),
    (22, (23, 29, 73)),
    (22, (23, 43, 73)),
    (22, (23, 73, 113)),
    (22, (29, 43, 73)),
    (23, (2, 3, 71)),
    (23, (2, 3, 211)),
    (23, (2, 3, 281)),
    (23, (2, 3, 631)),
    (24, (5, 23, 71)),
    (24, (5, 23, 337)),
    (25, (2, 13, 71)),
    (25, (2, 13, 113)),
    (25, (2, 13, 211)),
    (26, (3, 37, 71)),
    (27, (2, 7, 71)),
    (28, (29, 71, 113)),
    (30, (23, 31, 113)),
    (30, (23, 113, 631)),
    (32, (3, 11, 127)),
    (33, (2, 17, 29)),
    (33, (2, 17, 113)),
    (33, (2, 17, 2521)),
    (34, (5, 7, 337)),
    (34, (5, 7, 631)),
    (35, (2, 3, 29)),
    (35, (2, 3, 127)),
    (35, (2, 3, 281)),
    (36, (37, 71, 73)),
    (36, (37, 71, 113)),
    (36, (37, 71, 127)),
    (36, (37, 73, 113)),
    (36, (37, 73, 127)),
    (36, (37, 113, 127)),
    (36, (71, 73, 113)),
    (38, (3, 13, 43)),
)
CERT = (
    b"c-rjUX_j5bb|mPz<nM#EPTz1UxipfReA#Dy0lrE_D9Jzok5UDnL;?}_p2mIq?#=f9^S_pR-_L8`=WDy>=Qx&gIsaIm^WJ9v{PAtQ|5&&G^~e7{@9BU4@8!Oa?YWk1KA!8|w)I@MXIrP^y3Tz6xaV#6"
    b"pLKbb<(|G>x$eEL$2o6XemLi5>$)t{x#oxWa;$#vZ2P)j%XwV?G5zm-y`Ss6p8YxZdA;s=zK>je`nD`bE`IO1Qhs|M*E8Sqb05>P?b~*4^S;dIxovs2b={U@+Sc{jp5<AuW1ZJ?esZ7dd~%O(%X%)k"
    b"^0Qsndgdzgem?s#&$-Kft<U^i&vqQ=I&b%quO9jNee4z}*U78pIr9JWyiD7Y<va5h`*ojtR%2V1ylQT;<t6UxzMgfPulZcAEzf>T`?;+ywVe4+E`84TlUJRVW4oWM$F}87=3M1k_k8i0mgl&i^>~)`"
    b"$Sv|5`D^a_{KtR%$MlzWZ(p)|$DZB$wq*&ktoJ=<$!yJa-;Zs|fA{&EcmK+oEn6-$eOs4&cFF!^le1Xoku`jtDQj?CM;33(>OCIrdd|FYcJ#>7pV{$zBRiBkoNF$VKOXb39!H+=zP8!bv)0GD<z2FT"
    b"xon>MzK%W1KYhza-Dh@p&!c7ow&l6+&9<HEnKgOxP}_AZ9`?-se>={sZT3C?AIXUrJx}&y%2!wKGUukN^^RQ3>$J@Cm4|#DTYDe5u}#h8pWHlhv|i_))!vRZ5^;I@D|-`3xw9LQjdedsO8$JD$CE8v"
    b"a*KRrxyi|y7rZXZkbC7v+1~A3|MFffx6RrdwQYT#`8@XL+Vi-_eQxJ@O<v;O_Pk@(W<Qr)aXIcO*T}jq$N6L_j(N=;mOcA=dg_Q&UTh|F5&E+S;LMfn%ev;IWwrA*YXrgDuZu&GP01zpyxlhCu;vYK"
    b"XLVol1jl_}`!X##(cAWTr#$JEd*pcb>Uqg~-Pg-0U-xYJzFd{3C)?IHA=UY5PE2$`PEN!+_ardeGUt}xq7kzG`Nn!?yVfH=y($ItMpig0o@dDSob@~Jx*s{+%l6!}jk>n%*}6|_Rl`Oiv%k6K>Q}T$"
    b"q;@&3{CHimcUha~{;T`6|FQK<Ei__wX<imWpOwp7XG5-BVw<v{hu`KbXDhA#9I4*tob_n7*@d&0*Oiw%a?GOFW@5NKd&EDNyQ66Hdgnq_<^<$xl-_>i74jT;-27^ef;%_w<D$eoFB0W(+3F*Uu-Fg_"
    b"odZwD=FCRvE?aJpb>1h}$Zd{j9U3P`EFzbKzD&_F(S<qMIas-n6L;^V{x7c5`Y(1PTb_kpZy#8qK+khuY4xm0^i6&h1#^<Z`(9&Ua!7M<^48n#oJQ0mi;;wUKAIw*iL6BFMs-GbqlvuZ5lOfRMOOdF"
    b"&+~@S;L)qmE_XyLcewKqF<yCv=ZwH)F{9~e=RF$Y-g9hozesx|E}C&(`&zk5UVlB@W3z`@OJcg)(|k9Vx@eAAA?hKj<H};?sN7k>oRtV)Ui%<<S#OJ&-O9_I{a`f3ZnJt2?NvUo(s21VZ5IKJj*P{O"
    b"80X@7u4sd-WUO2iTHa!bk&7bQmOC0JTbT8XUOO1fyjxZye~GG(WUhJE9N)jbeV6Uqk8Ix><DU1;(T$CwI$|@oDN^-p*|S)~h;_8^&N_U%Y9M_ksy51!yk$|hsLC9M>}6bsh*(72l4hMF`%jec(Z$Jo"
    b"J+bLItZUTwZBH+EIdAGIPs#Sgv_^t*l(If|K78iRtFxb-j$q|%^wN7CBd3aOJDmMJ8fA()y6%U5irUCu^6J@=C(q0vXQLdEY*-d$A`(l?AB{URl@YRT5-Yjp!JkM<EK;OmpQ5JngYAmW&l7L1b)Qo{"
    b"83jb&<?gxal6z-!uH&Es;vVof=A4TB?=SAm{Ks0GzCO%EltE6;O(It=QEU>K{I>YK)4k;_Bl>yZ<JfbA;-p1}BPfxRtXX!$pSxhugR!@>SE9@}CgK^|G8@DLyP3ME?(24-@^<+SH!3P8Zd>#npNSEO"
    b"6wc9HOJtd<^NHB2SpCbnipq_?kGYQNp|<bHP0n@{)WtzO<M~;iXtnM5Ypb%{f1DO&pE)|Qn%Tq%R{ovE%C6o^bdXb#!+pex$40KXULGSNmIs|!$ZC|hDt0g0C%)&!U*ya5I7WL!!*G6b+OE7zmOKv="
    b"L&WWfR?DBxJls6R4&?PIgLp4KpCg(LpsCm~8ff=$k>TjCxXoFCNI&EDu!>pYjaG^FJ)&P?$Rq60IN6Auphx|z+h1Op;Z{^$zQu#O8SMJGF*UjA#^5eT{4=NP%$r?nlw-U_-Zh_Zc4lIl<49GV45M;+"
    b"peUWZ5Glx$XC31-MO)sKCPyi6&d9}}A36F_lil&lIf%pzt$JIKTrP{p2<B4JI+4MJubi`y2Z-&C_(Y$_H0CHpF4)NI$3^`9qE1`3KbGseN&0q24mV;Pdth}5MjlgeA&Q9}i02;F)Q8EYN1!7_XVxiK"
    b"k8tp8>6NI0oUo|nSdc7jPtwUv%^u%;!8+~BBf21A6heeQclBIX^w-VR%IhY^h^30_mQ|jzhPnLOFd|DHzb2wtL+9`=Yqo-2i+jmnGAWlpDgHzhX;$Up>c=_GL+o6gSdplK*ptY+C*iN;4!O)3-yw(n"
    b"AnK6?XFn&IZxjcUh(ylwzOgYm_OXX~`#es>KPNY@66uT<PG}^=S+DHSHqK7=!0~hO<u7m0zeFpsgR%V<ap$o|Q|C@un4FlW5z9(R=LE;?^GewSVzMx}ai_B4T;rHUp6M)VjY-P4qZR6=MpEO!=e+Wv"
    b"XQn29Sy`Ff)9SIC3HNx=IXjVH5nkTFc_w@(mw(Nw62>TDzV4aR+<jUrP<u8a62kU#vdC8qNp7%;!hDy~j$fY*h#`u^*{f(wh9M^Q;l#x`%Y{y1Sv1z#5H^lAZ4<3EAF=MaRGjp<mI;G%Qu90hPUJOG"
    b"c*P3k-EvKC{KoC$Ky7ScR9dub-ZYYN9(7dy@>V_9cmLp<jKCwZiVx=nZ{o-)&nE38I1iDNv(brHJXz0f%}B~(BlEo5Iq^cf=ndgFKH#xl4JjCwNPZ16t-02LiZ#o*V{oIdma3Lnke?tjuJbT*dGn1j"
    b"6+I?E%R1&tk?h>_@|F0LBPnoNgDC7M9q*BYAtL8u#i`=*UBcsRVARI3<~T?8y=nG&jc<{Sw)&2FG)oqqYR|gG&2X9)HxZG>C)$OyPed^{Iz=fg;pOEQC#oWpm!*6gb8?ch02k-$s&97+jxQGU6k@~?"
    b";*I{rty{n1m%p@1`=1U)JiVDSlAB33M4fQwBFHO&V9n$4?lfIC%Ik3U@+#6~*}`c1=)s;_iZwzR?Vq=aVUC)(=<l0zn<Y)y6Di8Gi%6$ssmH%GQDS={f#)^io#>H6Kp$yxx7_-Sw#z{hmDHYP*{w#@"
    b"OT^IPMH5A%%C6<j|Dsa9zVd(nee-|USNiY2OZx8`0Zg~*pfd8mJSPt;%a;?gdE3Zk)-0zw*WezK-MXSq^~SJVOTQa~6SI`KM%Wc^EiQV#XWv=8yDog*OES)q#?junSr_#*u~;#iu}x2nV%8=xM^pga"
    b"nuXsu6sw$KG<alTZldkt_g#5Mzl}KOOT%~zCHSH7sVN@DjJ=pRo(EkN1LMqdCL?mO>rrpyl+s^`eU3_f2EOPeLlf<`L?s`Tjb!KAkbjjD6!xA{0ki9hM8w10^tehnY>}gc!*ONjg{!bi6Vzf6tsFYu"
    b"Q!LygR(9|c^hMKMOjOiFPVryVoadLF{l72LG0aOBN%S0}A}reDsL4CWYDi@B!*kQPxQrWp9t~YLZ<R<qWyHkAiRoiHj*(fqrT#?v37_O2nmfzI@)(c&vK&Y4BYT?{$w69TOXF|F{gRW4$(`%AZ8T*x"
    b"dDbKj8@=4fXIdDkIQJriMXa*3eDn0k?8W5LmGn;}J6FH{>Wb8}-Y9~^PvVoCn||>oa|#~`>^R3ct&bxZZFMzIwliSd`JCQcg6U+O^T_Ky@($iNpJ(v0=?^8F#TBT@Z^ax(q_QAOWhJ|MNLJbCILx$V"
    b"R=!L75H}gSn-X+9qZ&8CW;S1(A5}`xi`Xv~X5rb|ka+gd^f~Jbh5FalWBWQre`S%ryw$M|U&+z`oHG7{Ldh#-O(I>Y0#0Fs&%r-zd^F|G=ZnG+Z%P3<zj?JqT_KKw1Xj$V&@^sA-sfKVrPt<!M7%37"
    b"S9A6P1G$?;%^`QYI7E4iEOtb1mt9)PTZBB<-Kxg6_|lPwcp7=JtR!n+A8fWJtoxZ?<!BL$IIwkMqsC(xqz*k>?q&JU2$JGXUXEK6RUL;S4o4l^ed85HVM{L@&Tx+7UtPuje`c7k>&=Fc#X2Nd^Tw($"
    b"Xa6|FAe!NtA^|Z8jolLPaIvpt;&o2~LD|z=+z@NC^&?!dvo)>x*x$Kx&vqlx-15Gfl^bq=E5!sR9L!zg?ME4{^Y97RX?=RXIPQ7Y>Z52}DY+>QV07d=cN=;0)9nuL5(S<Ir6$goTX4!KB@Emtf(Yi&"
    b"6w$QD7B$vN^F2J%s0a@$ff=82+U7U!`6?}6x#gn{HZ#z%cjFofE#hd4&8XgyWSp{$Pc-Sdym`U(Up6aOi`*n?t=fuB_YU(?y`7he)tN@R?H-Yj<%;IdSI%+!^UPv-yPKyGf8w26wsLsY63w>b5QbQ5"
    b"cZ_G}`J1fF#dp`v5uGYOQJ!%;4jUIGBZ08gLEoqKon87~4U>n==1O_r0tgPID{u4B)a{hmuEBqTi2NjmD?1;9|JFsn7n9DWp_hHAE<uUszpv?#vpZg^67h}1=HCh<Z(nT)Qd6a(;%Tpx#vlwUy9z_1"
    b"HVA2xAX~&u=o+mShx5&gzG@juy`p#uQ~X)$m%}_n{2XP0vk`UnaO+R`H8<IxZ=&!@heXpTUD{Nl5v%;pJ%60P2z2eJh&>j1dIez7#R(oOUh+S2iTcw;oK8tM2dlo(``+>c(a@?o3bXIrwC-@lX|3}S"
    b"`It`K18WllN*0rhk6o7F?|aTXST*B>wNaMihCA^(8rdxh32)zV{p3UVJ(cK!BRicHxML57FOb8u$Bs-RMJz`@#V47xw!C$<>))k*uivSCU)c~hi>0e$l0}}Wj`ekFv?h_VSjA_OR2zi?Hkc(OgM5~="
    b"PPx3GP0SVIX3W#}y(sm6-1q$Cy?=$b<H*F^W=m=-;vd&i&lS-~<W+5wxNIF-?~FV1_62(!j-g#6<q9X?;;Yab`Y#sgn0S&s267~JbXBN&-W2!klizszOkv-Cfp&j+!$TX#@tP!gDEGsbJQN$(pWb}x"
    b"`X`K{{rULSd0FANulqAbBTC{eFY6^ZO<--)=@QGU{x^-tz%d{CZHbGqI)Jq7KC;k`-myfc_NObgzH_r5dlrvVz1s=N$*Pd%M9InNKWwHqE>A60KBuDjjDsH8-sVP=n?rZLbE7{^VSIC|*`~&68HqxR"
    b"7BxkYS5=&Zdtqu4ka(;i)bSefJPgORzj>dRAJx5B*rcAk`r0{e+qhi*b$8jKB%7spdneXEcj9zDvcQQ~r~P%nZmY0(&aH|m+kEaC&*Ylx4<@p!g|&P8^3FZ#Gu71`yLwDi>sHO3<)jtrO}3Sy2a(&E"
    b"zn#)PYrClyA3OY=yOsOBd9Uvt)2ql%i?gL9Xmf#FB?odeGAtLjb(2Pk7k9n6K;ONk*MVAUhxb0?PEf2^9F+X^Vw4kL_ik@rX^6*ov^a_v(M_CcU9%pEo2FwKEv)m+mEIzf+nd*VIY>P~i|8{x?(xF}"
    b"$^4GCfl*wt%qvG>h~w*+_5(~z>%iyw&W-jTVL}|*n$y;dtZ3wJ)rD|KcGus|62vnh*24j}&8>-Rd%NDbLv{W+j;HHC)zOV8D$?h)Rctr`+bEgm7D`w3z4oqI6b@0D<$OF~w9)bA{npPrJ>Pww(I#Ly"
    b"6AKJgEwuR71pMeHx_J)P?YQ5%()Ak^;`N*K;q|A<*l3Y+x_|5`o3ut|bD*2BYM7Lp>Z*uMp6hbuG(?&takn=Q`}ui0`SN5c=2?zLxFa=o?3`)J{HPMy^<=Vq*Yfs-M(0Q)Qu{cM%^dEcRjVudv>P_Z"
    b"G3WexQzEv{d%5kiq;&ga<@$0~)-INfu6uXXF=^PBu$`Jbhd1R8g7-y*@6F47SXIxz(?6Mimwz(<CjVsqME_*|4gSge8~u~{ZU1EJ;xti`;PiU+Xo)QI|F4(JA8X0BH|6GMJd^noJ(Kx&c_#BO_e|zD"
    b"J(CfQ#(XU!fshl@gIS@STYS&SA9<Opsd~Tghh`uwdzLRj;@fvwKku~sj6X8}Mt@}fP5#LItNoGr^Zb$dv;2|yv;2|y^Zb$dv;2|yO@HL)mFZ7=BJ*c?BHDkB`P3zR!%YE)otLuUv0djMYmCr5|EFqI"
    b"HTN-V7}^zS^>EC2aJ^&uaq1gd4_kI_7c`jiUeO0p>({2gYrb!ZMXFRk*z!Oq=v35&za5X>ZoQ0J@pJg1N*DKAj#%G>VFg9Z^WM(5ebL`kEtyBV&r_l9eDslBaUPCSgNlas!&(2<Dq@W2rX_0DO}Dp!"
    b"T3@k_tL;%SxNj|aS`sxj-?`rC8aZybtx*Hq?(DnXv@BTONt4$Zg9Wdk5Uyv#1}ZyWqj7zQQCpRJZoP5mYWts@f~82TtL@UBZ&qkOHDm2ZE^}%~S@ugKbe{NXXO_M@wea<Z7_(Xj$lbP`XThA$4eNJ7"
    b"V`{llP*)Ki$<b}gv5Cm4d4h&M*$$m%xzth2r<Ka0EqW8R$UVzCP=f8MJm4szC&qea3!W3iRac9e`@HGgYny=8I}2L76^*rB&nG-c-X#~0dv(B(ZOio`i5$_q4h4DlP3LG<1>{Bp$hu~Al-bWYzS3Dc"
    b"e?QNm;byt#N7Eaa<F)DA$=it^9%!=lx#!5vv3Tb!!If3jF|gI(>OhGU&e~7cBVU6d$eP|+xaT2zBiWg^*dPn;TT1^1YJu;8xV^8NGSz^4W>e-Xi+1!gPs{7tK_KI@r4L9#)-TJVOIWA7K7#!123>?U"
    b"KJ)opcvtAZZFu26ZPeHIf1R}VVb8Njk6u(KE!!KFmP4aCW>$014{<xuvyPcLI~qe5QS4T%5&dBbuH%7*geuvJgn0lTa$v4}qYXc&CPZk{oQ74+eQ8^wp5Jy&41^5$qRx?cv!}Mkh?S1xNP~9J_3BD{"
    b"?HoDy(iM^*@0V+8K2qT)ThTp{D|cSz{QH2h(nz4i`iT6fp=4zuX%_@*{t#oNyHxkpWhstp`+)deuYCU~twiSLNb?G)vD)`2gd=ZsZ~2KvN!`ZGUp64uiqLGjEWAdJo=V;|A5mb};xe3r9Lv1w;+Q^!"
    b"IQxE*x=a5?RuP=F<=v>V1J+4<NF)`!=1?2BL9gI|^-WA0fC`O}wa9NG01G_m7J1w>qvT-U2SZxLtL1a+$vCv3=vUIslEu3L#P{I~X*<y>u4@oD{@S3U&RuUwPDi#iR}z~?CGMJ4>0#(Erz-EFcVh=i"
    b"&n2FVxjNc=_!L^Ai;mvWgr<cy`x~9D*XH@qb`2kXZ3nmY(b)=w&-mnx7QK?XbLXd(kt@nI(ysq4?{j*a=*StgEdST~Ywovbm)o@F6Mg`$1)Nz|Z@w}7fgCF+z;$!K$ZO64j2Uf_^H;2Idr@wHpGSo)"
    b"Uv<3nT+MJ!ah`PAY{1koGlvcqlA|{-8f|VOWP#$z)8uiYZ`Y-$Y1kS>0gKjmea|stIaUvYo%M+}zrmXGF-_%1&C%TM+y~$d&|f#ZJ~CjZ9KP>uyMJ@}U-_JUcy&3PcN7#`8A+isBDE_GX(x{9>h?ns"
    b"_Tn1Nq7F6TQQ`VX3o^*^?5iSRcIe*sMQhNZb5Ymm(I&A4Qg72SrTcsM6wnrhaYeRbDyE*4g__SU>SxQbS>U0v9{_E|kmbxk3dJ{Apw@vuSEo|rRJ7(?gC9{@^`OP|fzE%PDkix2EN(tiX#6)SIBw4d"
    b"1b#43n&g(+8J$bf1j2z6gG7$sp;`CTxu)4P+L@}&9p>W$8?k?#gMa5aSpU_HCSth^>}}*&t6ILrO)D7T(4gCfJg66zl+51M<7|a~g)Dk55)B*2acd)KUI!@of(mvlXwN-@C_|d<$@@7(aX+6;^YRW|"
    b"%!JRnFxx|i$bn0eLy=<=m40%zBXo5GBJFFv(F@_pp1T%6v4DNv7vh0igJpv7e9*V``^N)Yiuyoa0J^hro=1u#i+=k_{rlwro`?ZDb%XY$n;LS?BPP1(<~GCXUcVcDto3L%JPI*t*#iCN2^n@6-V+TA"
    b"#s$5U`gLHchw;BODCTkCDdAOitDoCTsA+}i^6UP47G0WIOkM5ycQnvOqIrL_X6FbBH)|369Q^he%?1OaOEF1aaH*z<ui@SEm{DaA-8<fcX@zmh<s&sS2UWOZXW2?!i$tj&`NOI4BYY4ycMza?M+2e5"
    b"cG*89k)s`DD?vr}3A{9dmU!bR4j{V>nse%Eo*qu?0Rp1&f2No<J3_a2-xJd5+XU{>0IqK}XPlRxuY;&23jGFMx`98Vs+iH+<Om{h*vZSay`ZZ87>Aw<v2gB)OeD3)oM@?aN)Xe_Zgr}h|GrvbX%2rv"
    b"-+1Z#!8jP3-Q(3zF83g<nD6PJfi+1(S|tS3S&xXKK(hR8d!-`pI`cUdJfTbL{RaCRhct5QrAA9}9rul$SwO6Iry4v6uy5+ltpNRb8VoF_-U{G`N00s5LgaG-1FTzHg11_jZ1DpsB(Urmh5X97%f^;t"
    b"15_%0l3v-F^Iptw7AZa?mX{)Qcut;4FLv}`#I2a_lka>2>TUhqih}?|3z|O0dN1Y-9nyV_fEijl&kl%?5Mw<)Byz9nz%#mUc8;Ppa6$%3eh(s{gc*<r&F&oH_WTUWKwtq7c?y`<@+CBf9v=Yc55A*7"
    b"=9PEPtyqBSwD{!W1N{=itbsbZ4>L@Z=k<!%zm=gyAOQ*^)Wf8ch#Xw5=2$Z!con+<EUhVhd#Z2rMGw#icYGFGM(VO;1#M=1q2L~fi1xXjZET+hrf!2KLmHL!T`lndK~Mq-PT?t}0DS+!B6T&A6uoIX"
    b"#SZ|QwuyNza+g2ekSki2+gli&lPy}WvL0mTfWTSPc<>BFd)Ky{H{TFP3nBmtBCg9_%znF0A3jKVY(zY4beD9aCeO8*>Q#CwGG-U%y_77Av_{FIjspBp+7yhoh<XuJ0DH(h4C}{SEh6<p(!x=T1GN^-"
    b"$h|vB<MM$pV7dNSYJbZO_KkVlZ`dNPoJRa2V{tw>2hmrs3KLolS*%M}BxGt1&m*!z7^K~vp3IwD62N>ImMW}8xQ=Aul+d{>3!;id@bI4KfKH5D;2}9oJ4n)uuEAwnO1SuYNPXB<S%4GGMATrej`4^s"
    b"LM)ckkk!0OPI2H5dJ27kgUAkUU?+*gVk;7<LUCO(blJRU;PvV`s@>TngeFKJASR4K97K9IR+meTn&3W~?-@;O@v7tt3b_YgiPLd9UVQQ$^mIK7UWM&o<efPB5!?z3L!!|<WlXVTjhrctl7<G0_!WCw"
    b"j@2qFMIS!M2+o#kR^Y_-z<NdZ6%o<qeOVqUj%{=@;(kcfT<DPQT?xR*VwHVD^E=Dib`SX51Daz2dGN-Ja!wgYLD?NHNxqzZ+-p$`G4)WNS<)LYbEBhfJ_*qA!KlaUsf9$51cG}yN;x@@vjaZxovi3@"
    b"%J82STlRQcO8a(^n)-!NBXQ3;w-Fw7sVEE#SVh}xb9q`~gSVy^mU1wlE5Y?9`vdA0A6_;O!^~Q7nry7R6v`9envE<--O)z#V4;F%!Yh>@ZawNaP%g;P>{8UvzP1bfzH1hVBXmbx3h<N#iUvK2O32o5"
    b"EnWy$=LDC@h61DQPD7bjiVOF-MLy+l_@GXnrqo&{!sigd<Ok-ofp^>t<XX=rD-!c|Na13_iM0dKi6g?O94Ji&#gwk!QvzazQ|8O9Q1|iNa9^AS?arY5I55_y>X|EYG!T>(k94=Fvr?+CELp{?m>23H"
    b"J63ehJ;7WqpvqaY75Ld%yO3t=Z2bX?zi<>SW{x9cHpp5cH2Pc-wH0_hL)0yDq2h&jG8YEHqX+k65_kTPxP%NhGgm-R7IKpjl$t)Jq3X|E+2$Bw(HFX#V%uOFg=LodC_4@s7la&`7NcP{j7jm64`@}W"
    b"RnX@ROkW5j-JW%YYl|6X9A^wN@kK9@H0(2%JYV)=;O$q56E8%D9O_5XI>+GP!{#iq)e@xm3jAXS*s%rsNCJq7?B;KB#IwL(_G{;yK`PmzYagY&ymgrzE<1x-4jyO)$ZI&iy=wdLSa{c1yX<44u;%b0"
    b"Ax{$tGxYu>T5H1k9GsBoZX*7iv;6d2nhdaRlAOC#SxnA@Oo8+5<Tplm7=kG~$(xCHB6>OSs;%(1G~I!OPjo(#7La56A|;nC%yQ2!-GI_BpKZ15BImM(uw6GyY`(~&mwr5=?e7v`;hEa_N|0fUcFy}%"
    b"z&e$mt$Gx=3j*HJ_ADeqsCzakxCwj&O7p&aNK{9M#USb8OH+AV#Jt`mr$T8_BXN?s(}K-Qz*}-b9te<FOlb~Hj-&%N3w`n50D{8C-JoZ3mgTMzIrx_idqELlS`XwN!vr0;y0}U*AQ#>n@W=y0LiTr$"
    b"gK@MX(?Z(AY<ef!R@QZI`7aM(wIZ~eQ-=*_EdVg5{u=Z;JElW=mZ?FkD6Y83B~mdpz!=$+8xm*nrk*cu@5;}SD=E+=x;H9B;vHkgqSn*{^WY)4Pk04+T;hz9sa!=;KeHOZ=}>b@vPxi)j$ho$rnWhh"
    b"V#!e@mA_K$Ae>jD3?1`(J+i%+2$}Gx1;(AamT)S0fM~vCX%V6Ya~EKxy#FR@+9Z(ZU6f)|)6Mo5iB@)DCzd-%mQ2$ze?Y*Fue|?%qr88%>nq>+@5^^C^Q#la@(ZKlBd?fk5)vhxvj15{IZLKLah;S|"
    b"owS?F{KQ+LH%V)$WThdblD2}caD#!~YCMoXZ~-*1O|e}g{U5oe(r~7V`z;UHHoG{}>y)Ty(~`*3lZgm&1Jk7xNo6hLajocTFk686(*Fgiui(B`ZD~8iU`EQm3dC62{AdO-1|@ce3Cmh`g_!XRq#46Z"
    b"snw1W${~*cVpi=?6w!t#KPi5>SjVm0PCRQVKMWbTeLu80wUx&>8z}Rhv*tb#5tc*jm3Z`8FCM7d{7uSnMjw&gL~zaDTE#q5mPi62(u=<!TDZ(=mp~BnUNcwma-Q-wVzXWxw$i?qZ78<rXsn1Y@@mW!"
    b"`><oe6&Tp5yWrWqtW)`wR9_yrjKIy+#sg~2hksA<BSz>Z5NkJ>y9Q|u1QDHkv{a<_a^_SlbTkRbji=HY3o7S(ggsJHfM&OI|9oJ*??0C1NA90rh0JeNxId*e4>X2?hMf_U)})jXjmW)Vr(<Ik3d95Q"
    b">in4p5>sEvSr?a45W_~WFQxEk)18rR(vX6Nq?fIa&6<Tp*uHkOEch^|98M*IoWq$lUXdtsS_HNw2*_&z{^1usOBGd;L{Vp~9xEsk#l774OVBNuDM&qS=|e;`)U0@(d9{<cNI%Jneubp0?GMVSDTU0T"
    b"b0z1q2O9xIc6AYTI1E=k0QATk5A#D?a{nkxGD1f?o1|Q@tP1G`>k=ejnJNpYHZ}>$O?O0#j<}q}!7H?}ZUcFvmLe=S5@Q4kIXf>#<$M~M0&;Cmp4{5gVx&yPj*Uwq?`}WHrtTtL!{X2$H?D#N3i41`"
    b"R~NLKP4=D*qWST8(*jj|xmM0mL1h`?U>7h??5zp$?~c7EU>VdtbE%tEMphIyOCrjLQP(x)7O10-I)5AP&_8LM{@%KOm4p8Y<>2e9tM99;@1NAw_x}ywOLZt8#?6TR$l{(%WE?`7w5b8lT>icqf*sip"
    b"ah#FO^3|W}mfiovXSqbYsAz`RGrT~$ndcJeV*{cZXF7kE`xk!RZ7%<&`hrR7L~BGh-BiB}QA}*J$GpzDfpiqV`5qQ|Lr=t?Q`ozt@-8z)R`mMn#nuD~n`GWK;S5WNag|td)RRR&(bNiogJR;aa;*u+"
    b"{^aB!nG#B`Wx-#b=};Kyr<xGVMjH{qq^+F+F$uyCw{Mcr+=z&i8lX13t(fgug-42wmk_z&o=N3M+{7tpIew!Hk^V%+u@J^zD7T;TzLxD4x=R@LR6Ah77OW}+l>`Pir22BxS~0s%&5NV9VOV}99At42"
    b"h>jU2Li(H|%wfYQenhtZkFsNHCYxNWJeq$CRhi_SSE}iJD|-@VF@@(1zcNBDgvwFpYJqD{l0>0S2s}Wsxzdob&}V5xRA-y`s$RXyye<DiKQ(~E?p{_eKC=!1;!(n7(FTM<n-#BehU?pqmp=x@=vumU"
    b"W(bcQE|g~8_U5m1Y)&>yk?@qss-G+#lCR^+NEuQ4qu_L1VqM-R5^lPYH;ne1$G$g}kqap<=8JMz7-Y{_Ic~n`5;GD3b)sEHLmdrgt;CJ$J7V=)UPgJsyckC>*L|cVm0b5132lWPC6sI>DO)(g5>ZjL"
    b"`T>wRd#Un0QP>(<#2iStm1|q&j-TYBqwyp{lV3{P9vm(K2v=KuWY#aRppI6Fr)8Y01qYYn_}`bc^DFJ}Z%jM9FfAiTS044YK3&Qp3?UD?Ovl2XV=cO8#L^g0NA+~?#D>8nCXe|P{+<7pl~7ZJb`@NR"
    b"bF0(xmV@9)CpeevRth{s39GVsl<61{aH+}N)b3WAa+MRMlNc!MmpJgn3WEV%)5EHcA6;z<i?XzSj+`&#7{flP1RU+{HvJ`nONAfGPq86w;%;Ew`s34fmwZvactfp>1nzEp45g&*%7xm>h)$6#DkYd3"
    b"<**MG?hozAm&5-LaQOFE|HJ&+hs1D#ST##Ycvml4Avf`lB|>&~w}0(spEmw$2P`xfg0h)Qs=KHttw$5tdGjG9%?|pQn=g~1e6jAM%g}+FRj<^O=Q8j~4?C6$d<itmk%oMetuserlUx_gt_lOZiKD|0"
    b"%B`bKG2WYVeYAYFS36~UZXVtJm{T&UF>oRaq{b#NKI9ropMK~{xmwoU23};n`w~kDkK>`pv*S9v8XG)VuaPJD*(uX<@2%3wPdL{1(jg2T(lvi%v$pHI5m6<BCV5)o-1NPf4Y!OAO*mF;kElZR*{vAl"
    b"n>4$qc;!%${MkVg8t-T<-IQm$Nc3Oq>+k^d?(KsHchPhvO@YI5GbU!h<Q8t5K14-OT-2OtZqM}siE!>BIPKthI$Fb=2|IIXdi>tlgowKRDVsyQ84M+XCufz<N=C`=@W`@4E8l{yXxE{BkYn&Gm4WhZ"
    b"{#D9KxPo1D)phyzPssXZI{sOvWBsbP{r9Q2?E{kE&C=gShiezUtEN@kg~8SGK(oBw8`e&otdkQXxEVe2k4N9faH(dRB&pjpp{9@WFe_D*>!$fKLEJjlMHSk*I#kU7+_E+j0J1eA5D~f7k8X>*#3o^_"
    b"=g6AtAjiC|Z75sC3J}`ngqlXvzEKq`wQH(MGYEjcaiP1Oaw(sz=4DhKtlwH7-#P6KH1lK^t#~3cC$(fV-}!)f*uM_Of1iVKyvXtf_Y@REZU-hYmsCHY*{tE@7M4p=wxp9+2M*W_TGVs@D8#@OG!T<7"
    b"5!!P`7DjwW-&a#0Svm{<1&d~ib?LG{dwH^BTShub+DDV4ve4~?%Sdg!lx7e1?(TS7gzlw3?10%vM^`Dz*$o}mc_8%~Ln8n=Pn-$gGzRHzemH=N91YBsJa`@w2$1g@V_qBqOWRJ4QtxvBmc2tk^fNLi"
    b"IQQ4PUGN>?Q79?1nw>?%y)k6F9zA&)jD(7cyp#F~yJXJOsZ)bh`{35-Lj~}iUwPHM&Gv!K{R(dW0m02z&gI{jb2+~%ssD~j>ix&^e0Ks)x&O`@HwaJw?L3(d)o5?Ih91-d>qK|#)Yb`LW+I<$SZ{;2"
    b"In7(chpX)>lxU|2Lh%pE6XSiJtCn4ChU)rgx)(rTUk1D-!JirHz;hkK)Dg`2fFbCJ%N3eHm_)~Gn_)FMibkZJkL^Wryu$?KSP1uz4tLZ5EO)O&sXykB%r#wzeH5`S(gkP?8WCcAGJG`#MGMJVJPjrR"
    b"03mynr~AOle<}TcfYSeJV)}$8rsW;7pQQtSwHV<>@AQ=EJ2(2SM|XcsdOb|uyROdk#$vUZY_Lwu&mhe*<8L>9J(^u@>)jjwAgMq1@<(5o&C8I_{&hl8yPb`&jpjTC8@73O+gc`j>~7caCt;b|D|pX&"
    b"rsX`}x$BF{qm1mzO1LBs+Pd7>YsF^M0dH{V=w9B3SJ|mra82)C`DaMH-@4u>@Ob~{%kH22nCrjDk5LA;?VFAQWZg|O=6Uu(q@RUUz8(XgDrMK0)UzSg8-owjed7?62J{(#ko|o3-hG!*<Be*a;t!hL"
    b"`)&O`LgXy#)_fFWXl7(i!(e2;dwo>$Pg(hM$F9IR9mOsg%v64^ckex%pvo^YJFS`1;SC28;JJ#$yzviaW8y=Wn&$;^HU2^W1#rpW{j+x{(7u^8)SZ22$$tPF_s(mo2D+xbQoD^Qg*k&;2Omzim)=Kv"
    b"EZTchyQUb!$wZ;P@ZN!t8UpuRCXwg*?rndpc0|VFc*70%V(f&M6MjoL+Sq*>eEQ`_bApWrMV2|V#Et9k^6;DKZ;a@>xBW5J0KT?lbDhRfz}BF2yVeR*q4S-T2`u>P2)3e_fjX{XAM0ZZkZGsO;Cf!y"
    b">;1L9eoz)h?L|&iy}v#6S_d1Ul|b@$*)}7o#|{+Zh(d53?KsC6FAygHb?7zS9bW}j_0Fx2U!|(PH_CsO4*1de{ZShK<?UwW7f+!P8JJPmo>10)ih3FReJ}3D$8eLQvs~W3<oABur3tj<{H|PJKYKJD"
    b"tc>tplZ=V`Bz9qxZorcFuln;-YTmf&uTcEgzsb&D|1#R>pf$44cd1wh@cCP(<Fys-?)aTvzFd#+^wVV`)L`NG)=v7kcb+m%W~B1Hd;a<{RR8Iw=jR@(pPz#A)+K*|V0|w$FT)CFCuRPq$jXixd5Tq&"
    b"gy8o{J4?+v>dR|>@2cB(@32gkl02s04uB<gn!GI)m}qL0dJW>)BQ-ec-n{1e=_|VaA`QL&$#!hK%#I{<yk)0HE#;)$YkuVGUxN%1>b-NdU-Oi&Jon&k)k!rOJ=sd_cRt^G>qW;-V#n8f%yUe`M6bOi"
    b"qI&1zzd%+$_lTaqLi@jxJl!m#ii~|b<FIwFFJ846>1=D}+UoB<Mm4Y3JJ<UK>-Y%<dV4zz{YBK!+dF)sgPFXOnl=sLy;j*cn3xyl*Rw30!pBE$fI8qhZ4V#h;Qao1cUGV0?OR?y!*sm89czAs>v(&Q"
    b"t?$Fr7q+(}%+GkZU&7PBy&Xl4;fwqHatZ3t_Zn_7l^VR>&}oSEjZY#Ha}Fi~pH<^Vb8x-;F8`t~h*}Yl=l!Cm2N57}SWLGOBcB~a)~LcO-i_C;d+@-cFwcU%eX}1S;uyR-Nbz4&7sf2O63$cEXV=t="
    b"Im1f>8M9J{p~X$U-5o(d^_=hB?Z*nDt^d|gYm38Fqs78>jVRb52&MJNiy|&4oyfTs*1k_fWZB-m&!2I|#se_<xGBl{jCUys62P0C*)fMFmW9ityC$it)*JX^JFl0!ymzM`3Qir}vq=nCz2OwHj8#e-"
    b"9`5ZGRMLBs*#^sNdXT0efktzpag^V_+wqCI;d^lR3CHhyT=x;e@$DV_DVL^C!BMLq?%9!T=@6#Dostt_ddR)Jy;`qO?k?eehpzV2IR1H_Jr-acho9%aw6)|NP4!a)Dz<k}Zl9$_uit49|5e<VKGrs_"
    b"ytMHq%4wU%AW%Oa;(qktIkK{`cU9x8-9I0l6Slo~r(ZNJW_vRl`-D^Q6GIcWcN(KVOGaLyS7pS2&`lkC9ILo_cL$eE*Hh(wD?<pU_jfL}T|XjbXK^&ezMkc*0!$>dk0UC(c()R|zv=F*pS5P|=V`|8"
    b"{c3Hn71xY`AAP9U2c(VP_T$A^(gx?Jne6TDi+$R29X~rHVtczm<&%W$(+<-4dD`|BBw2mNUEn!F_$aK-a~;mhPVDMBE$iEt`P`-Y86!9U)_7?C{qfNJneov4dGXNvPCWFn=`Wua3C+JF5}MzRgkF0R"
    b"Pj>4xD`vUzNE_hmb$_dWou_qPrjETD3f-waI)EMq;l11Z!boWTt&!0Dn<An4w?#tp+mTT7M<sKc8wXvZwr4r<dMvMM&&p$Lf^r!X?JD*KDexZOzQys0s^DkBpZW8`pZV?Zr<Mkr*^D!wJJpqY8L)57"
    b"7`96C_H}+D_L)C1_L<*~eLg{DUcb}q{lchc{!LNO{Ap3o{Ap3o{C3py3DWU1@y`6Y@y`5N@y`5t@y`62@y`5t@y`6Y@y`5ayz}$o^=XIa{5;+I;YeqGGt&9_Mf#{E!#Y}O8_mJGWwl+Nf2`jx{AW~9"
    b">`bNO(JTI-0=<le0CU0@xO6avX$O^SJgBjHiQhm|OF_TgATi4`=1I&wiHYS7*i!&YA3G5CX{|&9yqf;eDe>0;a{>yPp->?31IYXUP+_OOm%sT!os>Doy&jry(ZQW<_bfB_W%R<X6CKmI`4J^hcjrh6"
    b"!i`g_^N!qTUoc@`qrGg^McaPzO*{O$TvtyWMiY>xZ9!~vuf?kI+s$jaL3j7UfUFqem1|_GO{eL+gr&0vkmWOKH<E9_=3|Clm<tOXeR*IBn)J6Fn~`w^UhVI#&IrJdaZ<+I7^EaK+z!|`w1ghx=O|VI"
    b"0{MY`MyIc@3@6cpqkG2649el%Usdeu!nBfoMD&u&Yiyp6!VL_hyWm#K)U$VhM65;UlOVE1S`5DkP_mDD@QnrN0vLfVd2+MDdfUx(q2?`Nw-G4llFmH1ei1az3%t5^e4W-=n!mF|FU@;g!vVi%E&X}6"
    b"ZQw2*coI~%0vN>WrSLM3?>+})>Vc$dM;^eKc6ozr23N{bvcbL{F78W*TgMJ*VaD|Ydf)dLNY1n42()f^TZ2y8ri1i&-%S*`%`8Cij2C$wp%dyF#Ke%oV+P}jMd)e!pq}PDODW<noSxRi5Wsc?mQ~D4"
    b"Zs^A_!e?U;d}lxZ-Xea<+5dHkhSA!nUf4b>eVC?*@l4;W5?K5hJVLX?m7zH++D3d(6UgXeoJj|AqB8~GsY8VdV$T=-dc!H?Gq*D84rvcf1IrJ4iBhTN^*BIN$^w0WIPPQMP4T%0N+J`MuC34=YymNd"
    b"4{CbT4<2i9nw~<9EpS0b`sB`tqD`9YoT9&_$G>w0)WzeLko9AAPNJ1TuktU!*p3DQQ`n5?t?l?`Tf{g&_&A-`l5ON=4Q-i6OWS7f(`G`8;T&6p9u-$Z4p4f?=M^1>Q5Mic@Q+i8;db0yKmr}MbpV#d"
    b"sWR$v0S1n2$Etv$%q0Vj890rjK-Pd}!9K@zh8Sr7^FAiS;JC|~1Ihx!MmJUn5rB3lj2r;Y_&nxE&o$GL1<4sk@qH{E_aK1;RR?o4=eU&v%B+M}yB&@v=&Jd_L%89L+HtupqdhDJtn8(*CJ;&oUbka1"
    b"!wk^Eys*dM)uqZudr9Yh9GE5UPAf$_k>5w}{k^RoS+Hh|uy3H}2f`_2V>6|d12-7{E-W0;q>wfn@{$Q``Zz%WFQY&9F)!=FU^kc53eCvznrCKqmVCn1*+bYJ44T=1)3+XZvvM}@wHYCQGzEgi`onHo"
    b"$~PnorV%{#1ByN}QQ;t5<i8yF`}Okn4nX_ej2B~t_&G&w^ZfC{99fnPFq{oQ7+bg-NS#?G{Q_3H)hGyIOh;Zs+jBxpm?Fs6HIOsxh_)goV*s>`w9zYZn#u<3JE$iR`5mK+;xf^8y_Zgu!H<7EjgzAs"
    b"SF?h+FWEvveRGswA;DkU*yV>8T<;PRZSmYU`V%AHjv7YAdjA8oI!vrV+zS!ZScOJ3@ax1_vW@8}7H9N1<=}64py_7JeN~6qN-q9PaT-Jg{dDk8ON%|>=fB}d(cZy`E@f=odiYny8w2HnQ~{CS4mYqH"
    b"sE%dwM%0H6WHn7I+Bm@{0M!mJbD7C;qay)OxSzkXRzK3Fqpfqn^2kBN%K+AD1cd=APm`}V{=-<Y1!1rG7EvFU@h4*D1DEkV2A{+oIY8WJh`iElqa@zp*le(QBjBy1V;yw|{l*B0ji6bU;>@t;tz~m4"
    b"B{uNojjA9gbuPGfE(itu>^_a3qSXM%tp#G8J%<tfM7-BJ9!O?(BnD9$TVY=jmf4&c+fU;;&`Y)Crn|$eHoW0$>ACj~o{ltk;K1|^&*A(q*Jva!W^^XiQEB&NIv6*sta!$c-8)bvPM&dNESFZdxH$pA"
    b"3R!|3W-VC790c?%i%EzmDvht(by3S-ES<HKO*ORV9$Et%xrmR-IuV^yjHe+u2OuFo@o$R8^W798?lbZ#Dg{@2M{dyX+q4<|vR~!E$?9hF=*S~B0l^N!RYXwqwK-cm;=}zZwR=?Kin0l%P}Zp7iK!c2"
    b"yDZaBnE(xCnkO?NYnXVqcyt!8(?;&PuaVTH)2}I2nF)CdLnBHyi}q<~&?8IwTK)$s1D4v`JZ?lGmt(M)go3VwH+&a!iw&MWL!X55W-Un79Bf8#Z)svK*JcDIVyEZU-VfsV;ZYjNXNn3{3wb-O24pQ}"
    b"l0T(T&{=yO=Lqd6S%goJr}#s$VVvF;C6xh+wHpS1-Z)fW4f20^V+YH~Ag-XF%UNWSAvX(*cEg3GE@3L01&tNBjY2m>#kn*#D=x=@7c(jvaYI(dh@Z|oKT3{jjA$%U$JpU<H4bnd7+~m&eb9xX7(uv{"
    b"y)EtT0A3rn<Q4gh5vY>iA~bETyN3s+{xqJ%5Q2_Dn&$#;mqtnuPB(gDD*8s4yS}Pu0+)+pYl&?9&L=^VK6kDe*v{Tad7e#9+zqM3KM9Vs!cD9=(M;7e#~e@EgR<7yGv3J{DHI*1oGm4>Irf1H+B)%y"
    b"5sC>yxCLzy!7zqSE{*zIjgs4pZuQFz>DQ&}5a-!LeI0otSlXw&@%PrJUf3rSO;7V}7E^^T6EHje^zRABzj{Suv>8K(L=zp$>_ANDaBloq`%?#~s9&YT>iP0_8c1Y<8j~b;v0;hCAe)a}H1-HO+GV#P"
    b"0e(trwsqhv$G=llFN`58<nD?Y|149`{7fLmWvJyxbR6U9+|CMPOi2F9Bh13#62Lh;l>IWsaGBhA6@NQs*eQQ9=nr~b=L!)}VQyzB)rf(t(qnVZ;tBBuG$J`WrRg@|Ho`x!UyC6-*pYaCWNj8-!PQtR"
    b"N2K84g(WnjGxov;^8fEan6en#y3Cy)Y8aaHcOzcniboA0oBey+I?8+9RuR>L;Rjm;`WvS!@8ql)ceWW-;FNbRF2Q_^2)z*5aF;Of9d&_EJ}+_#Njhn&edL+$4)sH~U`nUQNBO3{BaY;Mc1G!Ls)y$&"
    b"bcgSS26n+H!STw66uV*oFbx?fO8l6!;pFC^89Td{^r&oexRPOy*x_6w=W?xL!<wsb0N?$Hl>k5<6Gep&Dz(O9-AzQEU3_cQ?)&(BSJ`Wbb4jgkWPJE;u~wOhhgQ1t@z#RgfE`wbLy8e`g?Oh{VlhXr"
    b"9OVej^T^=*e@k~CUm1@7+Y+r`nY5qIq<v5Sccv;rog+F9ji#)|Y$*AIf@9&M<G9Df<^VX%3A?Ti$=&dwV0ked4V8fin4e|ZrsT?2){r`at#Lny(X*m5+{j^YR7dzEu!V4FCGdM;Dj8&9o%7ofvc#GN"
    b"&(YNTz)TxQdb+4^X7~MQZ5~sJ&G#`$-9VLN`8!K<{Y!?(*A04M>#>a1O+jd-V=5;MQ9H}f!HRImPqok(jxAm`7=Z7Jh7o1vgy=##VHx4WIb6KhxbeD&*}LVbkGa^(4lWC|6$<ZlMBzI|?HHN8uOM!V"
    b"fC+Cqv2X4e;1#v0EDL^CWtPTkIlTrK&G$UI-)HPM?5p8UF<^*YaxQ^o5%3wUNigO{`KHroO<0<I;3y+rdrZ8fvq8xd$)PvOMh?zOc_IelYK0$H3FqxOh9pq<LP`iSLn0qRIfBtri5X^#_O0`^`BMiP"
    b"!W|=qh;>J10*JJk5-Jt8H7_Tg;->C@Ys>#Mo``gw!AOK{3|-yby063sGALwf24BvDx3xU)CA>u^W1eiccbiW0Nztz0mOXIgmFM(j*v_Q`*_Tdal=NH7eC{y3C<P%4#})q`d?oTZVX>zv>&xyqv}fdT"
    b"t!HisWQ-PV+5wRVL;T=ZMX{F$M`7R2KMu%_e~z1AOgt*KY2|?($bTegpSz*uwzqe|XhPI?Tj^XL1*&^cES0s9gUeqwz2F>`-udj1A>+91o&gj`_gN|o59?+u<AX9LYPmcK8(t>NHe$?Jj1zm`-#fYO"
    b"ejGlKoXm{1P-YTsPKUjo+S#b<tO;jx6_j+E`lz`b27z#pOkrhFET|68Z&>K(`89!9P>Bs{9?&9#pk$c@a}tYB2b6=6BuHKdxe;ywY|09k=MvY7V#2(<51Jd3!{%i$EFB{deI&LvlUdA!ED=J_9-gs9"
    b"s{AZlED!#ehU=^zxpaJ^SkruR-2x~qMOtfzIbh~j1uXIfZu~ww%$-vu!;Zaa%$~vzbOM7KXLUAo(O|K4=BmxWk&|tebKy@;c+S?wGuPe9Wv9nNVIwR;WXm3Sp#_tds^j0--}B4x|Fq#hzx>PpdWF`J"
    b"6|0ctP$I`lyjxx>B@N1ME*5NWO$58SL2JSs*uwSc5LqRT?LeGu2+rssT4m9(HN@U`XvTp>H=1)Yq^0w2MQdL1s3?@s#XJwL(JV#N_%WKbWtSC;YS-m3J$$c8-rE{Gck-Gr9Gl!`+!`N4b6p3;=2$EJ"
    b"AvxoCndAL;R_Od8LQ4z;2B(9oa1N%l3)9syn4Jt4mq$K2^BjM>sVeG1K;<U2tEL$~{&ZUMi$_a3QfMkFi(p{q#&2rm$TQWRcFc?%gA_ID(3`@Ht;*S(J3{F(3*~4^5RYp63Gb1OE2rwLBC2yqYsd}*"
    b"`gCSE<GOq8KA+l-7Jt4kmyh0fnyk(yZZAanGr!XSvzFnkY_R3Sx?Tq*`e8?u@1OtT3P01?_U09T1~&i31wV_C;LS^a`m=rl%Kwe){yyHUH*dcG*nnBTeGSRcj_^UyWC+Bo-Cvzy8a?A}^nOapraXC#"
    b"_BdIyHnAa;_qgxfcli`Hf;X=FTNtt4zVGvcR%opXy)<F38j$zv1r;t6)ZX%8h2<Gs9ymu!JT~om@S<+&sOf-&3P9f2BG&Q#-M1g4M&B-Yh@<2hD!h@>%DB?;gyYdz&A4FqAhn5|6CD8V+-;r~SQFm9"
    b"JdRY?$)_h&?e9OpZ(sy_^S*y_3Kh|CuZ450aTf=5F7OGk0&}ttv$wP$W01Q+tgQ!(Y@rEvRzjNk+y0^ledDgjC##la{bg$K=LtIg^EH1Hfz(?!{^bl(Z{76Qvs3=(yPm&HBF@hh-t{MGYTmfuPf^Hi"
    b"?{yNtYMFH%&q5TVBU@IO&;R19KZ}Ka+k^Tbi1uyo>BHFLw>_rMdbXbf`M&KWeLDZk+wRaWV1RkY|M@Az@q3**zl!SRZJ%dAw2HsHIi3#p3)!5P@-CEe)yWG2xShk9?92IhmT#eW?)Pu?Lmht8@2K*N"
    b"(*DKP2R3yG!Pd%Xfm3Hu2y?92Tz9$+l&|xf4byXa{ufL6%Xn<w_F#S;zs%dd%cmUjW&KnI^pn&uZ#pTzjy2^?*W?%Rro8Eq{9?|sH~o=M+UfK2gmC={28g%(jt^pdKk9RQde&x{Khx)!KiB7&Khx)!"
    b"KiB7&e~-`cZVKiXa4o#o_53mH-*5Fc=HKUS%)i;&n17qM@ov84lQ|qd&&8NO*Tr}@9r6+Sh2QC4%)imUnEws_#r&!M#r%o>#r#?R#r%2x#ow5Wv&~;K2mj~J9L(;H=>?tSt<&N<RZkx+C^{nSn#oP>"
    b"sYQ1j#jWiZx)b*Hwdx9wL_827*WR>k#Xy;L>txT%yysPM_tKfF&2AeV9oB0vfY9Jk_#3@Ar$Ma`prNTJ+U#`J&IWPq>u5Vz6}h$A<+Yg78_;39H%UT`KDv62jxselY#Ejg>g6_TwKK0zvy~qB{M*Pk"
    b"^V>Fa_LjY~tUw?x=!aS1e>34*=YigO<Qw1a*0gn$L3JoOulmwgBeKjkzP4xo(3X4+SO0G^T-|1UjVk_4qlzu|*O<aj8&jCwf78^jdou;P%S4E`f-dYQ5$vETi$KL+5O&-@-8v1%Osy-`iTmhXD2(I%"
    b"+YQ_E0=}=3-aF)`w$esMnpXvJ47!pMaORlEams18CyATtz2CpdkIczISKLr_`XVQwz-MIP3uD~0z#LP=^<G~7?uGVA1$$fC8^J=nf1@AlLz@n#7%tVONNN4qZ`q_Qjvl=B4~#IG-!io)kuU-ozJK}W"
    b"`{m<Z<$a)BR2=7eL=hs<V;0^$S2SMUjHVO9&MFOhI>+PZ48G~*jd^D?)HSBW5uTxE>BV?fj*Ow+Q-|IT_XjZZm<qm|ieg#cyUEz_<_nB#WkcgMChQ!m0rdu!v~_ISvA?S80&d`2RnGl>_YKBIyEtVi"
    b";9Z(11LL7MO|O;vh_0OIHTOjMlNbw|P0P#I_3qWLKTFhVDeEXvkJSfl;;Gz?2F~IR^vU=3rv@I#gyr39Ki?A{M-y<AR$F05A5d&ZLS%4S^cAl;HQC`}@Up+!#)j_~8~N+^^^Kc+-oCzd@z2}Wx32zK"
    b"`})?kKWktAj+x9#yt;ShSKbnAebw53agOfthG_4+&=SNV;SMNdL;qRXCwS@_IOE;7+jE0?$)~p>Nf@A$`yA7HL%9_w{pj`Iu#*U6^ffG<8mr+SqIKsK<tjk?Oj&86UMz*WGA~Yx0n@y}xV0dOGYm$&"
    b"{`D+f+reF#ErS`$v!?GvghnxMRv>}oayH=8fC?;WAJ@U>pf8vIz8Cfn8Qyt93FYAOM*k#Ny0~O*O?)<J+Vgn{@m(jv?By8O%dZh3#J@=(r=4{c7qXZx2V;IV8ns^$&3w+s5=~k8PLtZPl*GDXB0(Jn"
    b"^mk)(fDy+I5W5rmnuWPh1Ry?nG+FOF7|X-4$hXe#sMe*F9*DHy9CD81KHylvGgi1t#HA)ME(2{~U3l6^FZAG_T28Y0r@hQV>5|s;D#CwYj0!&?I5UT<6L@!nxWBE~5riEeJ`r1ks6ARP1zZCl<S>3n"
    b"nD^$zwviS_DI<-rHi%o>R(;?Kin|t1sCjL8D-i?i?QE^$BsJvY-@(-{MCB?Q07ws<aRQRYpV$vZ$K?*>?N+(`b(MiAx{5eocxXB!>zi@xCwd*saGWfZ4Kqhr-~9=u6KBaxU)}X9Zw(s@$_b!+5#~PW"
    b"4d!YKD?!dK{rbAC;W@R?IChXI@fFJ|@MyvZ7LO=)3$yNJqKmUR15M>I*A69)Y}~qzXS-J~$DnlnvI{-3IESv`vwUvYPg*Si--6kans7mbfsJ*()QXN~lVdD!zvXY`5kb;(9KzK2r4L~INNNd<FG5|A"
    b"*(C-6Q_#u(m^c<!3mt&1dm#2t<EJ<DMkcs%XTM3f%z(*RAl~m<Fzw@XOVhL^Rrfu1$0#pbV_UWz`NaYs1sV7u(Yu;Me1_;@$%zo?q{SY!m0qT*NMNO&&X<Sp$>Enuk_*^N?tpDW59_r;n~17$TFJ6t"
    b"RftAiLFyTXs5De82lNQe%7<#8NAKaQuFWWIB9FNm3%1$d=-HfbIn%^ww=72j-K-Thz``={`5ZcOzoE&fu$@LpOBL+UfCVgUZ1f^P6ruypto#JIk3?1X5R1;Ryv47c@5Ziy0^z~}0P?k|8tJ8K@Ns}3"
    b"Ib7nveJzgjD#^?^V1-4Lg((4I^xNGtG9kivO8WpxfO8;Uv=U|b7+}n8LqIh2q%F;I3$n6^n+~~lVm=1K5!MGSh?uB}N9&GI^&66g8DY_Fk)tuqU5Av2Ld%Jt#8-)Dq*7K4Q@5nvy_69$D&`|{b^ohM"
    b")3|4hI3N@O%N8WyJB|Xh0QM4l&2nje<V+gi4H{FDmjbUQlgSG>?*ktB5o{bfr+mKi<l6w`JV>tM#zL=yq2)j?h0?0M-t>>m8XSjjR=A=BW@s1v;JH^*Kr%5`Go00i$Jo_Kgn5jGxfo<V!^4`69Pyq3"
    b"AU4qYqy0#$NF4;8xRmAVk!ZvUaEN$YRizOew=(ENamw17(8#XK`ySJI7Ffe<7XjoB&pk2%QKve0zr{1a(gNEAILNP{?HSX#e{6*f8wga^4%do3pdFCcBGVErJ*If(wPRtOv~3<dmwVRn#uoz1Du*w*"
    b"5<Bca($Tm8qzKni1m(K5KFB%IG(af|+3;#fl1d89^OVDjy#fwwt_E4<_VR!hP5SQnkk~DCrK``XACDEYRvuyaQ5REIH_jp*4H7ug_$EC4iY!%<8=^`!7vP!aDD#UEYHy&7CJr0M1^hQ(%?2nddA?{8"
    b"h~X?Blej^wz`LC?cXha>7?(2J$Rpy(;Rq7i{Q-337cWJHu6Q%3sK}|6%q5+P6DLcYcJlHdWPn(^WT<3=*!>5+5<uca-$Jg<;FVCGP&o^D9zdo1Tpj+iP}q}&!88>m1}8_tum{GxfRh28T{XvmX;Fiv"
    b"PCa3&Ag_>GaPC3Ix#M|8hGQw0AU7KhPyIqbu-~PFV+-;ZZgnxtF~{-N^Ik2Q7495WPLX2t%M&n*C{0kMoMY1LR(3n7h<q4iI)VtawnKBP!pJ{391)lcRMCgQr6q-*L1?nJPMh0e*TIw)tq(Ugqs9Vv"
    b"9F%kO_wK~MC6(7OvgPG9rW_`#jE4)#oBDP;kwjEWib_qgaw?CKFFoBV>jfq}qC*^hIV`~1VveYERV5C@2uRT~F>x`D9C&$VRf3Y7@L{BU2osW@Tiv3ZN$@N?@i@wLXpb<KZA)3&<f7DL1PI3qj&MNX"
    b"&FWLmGaw;`#u-s?A+D28=6hI~I97AnNG>I#Zot#Q?FwUA-_0{5usGB=P#s1Ke{akCTPyx5X4d@Byp$Lw#2x=r6y_}+yO>djX96nCFN+P#I!j;^ue&_L1Hea#U4tHNDN7H6N5vuO$Cmf!VgiBuE>Fos"
    b"K?2|9Us0+Vc{sHP@u8-3q;*k7s5X(PMKWX|)d^uaW=u|dQ=!+^&=z;!AsdMBtl8<AYw@(!CR9;WcmSuxP_U{O)~kIGDzX33Er<vPKb#ZY)m-YNsFQFxg%I0~q-ct>eT?|hJMFxx*toKVkx^Y1XQ7@J"
    b"?*Z5oB`$d9I6bsxY~{0;UF-r5zskIZJMBaOid?Q-<%)e50)@CJnDCVUglij~85{-EQl+z_zbG6NN;9jouq)UO+lD{5DR`6ug-zXIZ=|>4Hku+%H<CQTvIkb><16M-O6G8UP}qL>I+Ezn=nAbfyU*O^"
    b"Q5m?>FSSn@E<6e*hx$ghnzMY1xM4$8DmLk1bzgY`U+emAT+ui#M?RMLc2)ez+dN`IMMzE_+;}s}`J22^k@IROQ5C#}TYX5icP?P}YO9xh!^1h(U&$#!GIS3X#2E8tZMhdQIf7jr3^M{OXnTAHch1Np"
    b"FRt=~5~zjM{cNbs+q`6X+FqoVxmAl@>TLA;jA=W6P@dc3GUI@?9!{(pwBTtgTNMXkYukrSRGwfrFgKO>N9p!1iXYDZX!=0-APC#wRV5CPDn%a-&>v@!7qB8+JW+nTM%D+#211Os2(E&eS>TF0AV<-o"
    b"t5I@;S_@c8gC@m}eaM0cO$8GkYQ#mjGV63@S;WU!#UF(v<>BQ=`_bPNyd3Z!(VH3-JHUgCQwPb8t)RSm3x>h%nzj-SMo07xQd{V<@H#m(w-;#tq<{%=<BsM4S%t(I*F4Wd(C+CuN=f(}g0NO{76hf6"
    b";01zyfMbfX?1nx}d71Z4m~9B*{LjHgV5Js>`c!Sa*_mS`s~#L0$A#t&;EgR8>Gv`cZ!p~lZ#etCwQ;dow;dm#4u``TLrH}-uJ!fkxx&IJ<*QiioWNdU<(g0zE`dT*Q{q{I_Q;I#SPA6OMPkrd(Z(UW"
    b"C>kg?LW}4mqxyJoqCOPBi8&vs9oI;SQT1!a0dw_$D0<^TxR}|T_<>?nXTPz|aAo**b=i<wtjKJ2u4g|_nZUyLnTVrohdM+gJvFLizjLokJtjAOXmmyiK@QrXauC$-DMKgX#}ei~7#M-&=Q5_=bs~-r"
    b"$mj9p_xxtR=lBDwsS4-aT0+mEcqU4~$B!}WLBd4v)@nSv9sP<^l~t8Ct)Z?)(}az28W)OsbQ27-5bBauBv&IV>ySpD;1y*MB3N^IG-SJ4BeWR&>a$HWn1&R#aZ^Z(H$X*yT^gaaS?-O0cFU3IRN4k+"
    b"?;ebq<!D_9^CoQ0PUK&gOmi#M4r))D43^R=($@GrsG}bQ(6`W8|H!fo+krw_?8Rr20s6q=?|-a6YWKF59hNXcfg&W*p|RnQUL|gMYg1_tAF^Y%1_lQzkK*GMmb3c2MvE}o*AX%0TBjBfY#s>(DQPLp"
    b"rV}2Ug<yqhk~_nIgdVVsDY%JdDB(@@{4S$V#7;s;1`2VZE+v66m>_OY8bRk<o8X$!%Zf)~TDKNkTSue)SZR5tRl+oKPS@Tz#i%1Wuzh-H*@K!z&$%B>Pv}+B!7<~p=44AV@@hReqtec!vYjI@i~fxu"
    b"Nqm23i@r3{@6|{-6k{^N@KN@4FwaH^%V~?pPG$u!Xj_7_AX}MV*<Njha_%vfB}9X0x@MV6?U|gM9$vZuE8L6AL2Rcjvbn}ts?o~FPS#9n*^r#F!gu@bh*~VX5KZpz88tHr6jd{9Jw9Rok+&nmEME~J"
    b"!7<11>XBjR-GRia7ipW3WGVlBxhze}SxU?d0gfR6=33oK1SfN%xF{)2c=ivh_WD}w3V8PQK0C2Snoy1dF)-3NIU+sm6g7r(n)^5gVQ`L@)GC51?H~$m(xIroXN@(h3g$Mvoax4jw@GF$Vro6Jk9JMf"
    b"n<&5+H364Ni;^sAOiA7p;nAf9wq4nC*^6fRl}G~i&QrO;q@8v~BXzF#kH`BeB@c?!S%83D)u7Ar;bv{hl7uHlxn!ok=D{SPrR+wX=n$QAoBqV%&r<2a|1F3VO`kYPvD}DUkw4+(hUr%G8!StY^y^h3"
    b"Gd%pKG_5qI9xXj_9##iWoVTTE_JI`__V4ZXl=X{%Ab=DJJ|b<dxAdo^<%!@6Ni`ED70ftYxl7^*p5U>x=!CY3JrJ*LqcFU7#sOo0=#wh}p1x(Y6l}-`#A<o57mRAV=qiqQGh&^)gdwSMlbTo#B=EXA"
    b"&|bQ4WnM}AoU>-ziTt5Go;u_}lw=DV+sPKm_3h2w>8NZYr1a>46bY~RiDnH&c<H3?5zCdZPq|TZbt4fu>$CP(nG)ZM?lgscl{yW*RENWAkU$HPQS+cSt%1wUSS*reQ^k!Kz|;^Qjs54X2Q~|Kw+VA)"
    b"$L5+dl#}&UR!wP^RFk4ARf8|G!hf;g05UAR6v2h7uXTzs8$+d85e~u3&fp&gmsnvUJnJjR@^#86?VV?`l|-sVuI<$^-61DuW7h$C{U(pFO2UYK1_Ai9UZXrKiNAHgqS*Tq=sl)x*bS#4zJxeSNW6{p"
    b"y!LX{?FO0HBk5Xf$3|UQJso0soTW_{SuNb$bDbB`c$kZ@eaMhUBHNI2Jnco(i*U6&vD}}XIS~bbO@G(gU5>nFrT8-~Xe{kF*7$jDEkE-^nnx0sQZr=>BgLqhSr{FmPcz>)KgS9^ShY)27T-CG_G<fi"
    b"N=tdu9CAT-Z`&ytn6j`uf0IdA`Kfw@4bnh)-egWzPNVWV9gY07Rm}P*$-45>)&h}?8}c6kId4RJ=l!&PuT51~#x2L_cqj|S&RvF{;O~HOxYa0j=_R^jGEZj3kGbOKdN3O5^-wIs*}S%UuOxKVaTOG_"
    b"Smp?7M8X$)>Hb^l(y72n`O815EW%W%33IKQ3EI31R=!*g3lx9dPzB`Ya(<wB{$n)6jK}b9_V!u&IQaQ;)mv?yF`t`Gd;kVI7r}HT;sCU!@5qdV8>Jt8tk}hy#16X4iEbYg!0ZLb1_bTk|2>6ooJ9JZ"
    b"UtEnkS*1YH_}+7qvRX;yrnGTu#l6a>vME+#=`(N$yW@%zTsF|@b0p2`L2vIVOU6b=9h_K{Z{^fxA9tC?<F2%~T&0EdY>|~<o~&J4uu06^W|j+&s-w|pPnOG^9=V6LEx}SjTDazNb+t#n;;bC{l-M@!"
    b"Zzjb0>iNnZ>Fm}^tS|l^xjP})s^QjaY^FA;J0k~gp7NpaTd-a<@W-C1ASrukj=(b6aR?0+#Tfcp9)ZNBrwdKG!sXn9K*CVaQ}pE8Tp;v~`nR=luZ=QliUl3w5ZeAS2odT=Y6gLo;R|P58`|BY<m*BT"
    b"hVwewQ{`F@DRYKJDlFT?TU<Wkzs+AE<Uc)xoWDZI-yA~DFI&IAdOh`A)V;h_lVTMwHgsv{juwMSM5%5pC<Hn==FY3oou-BDX=KBCjTK=p);^sD%^FY&qY2;WiltQQ&Wv1Yi#3bh6f4bR*M(9VQh8q4"
    b"eg*%fUaT_Oc28H^&+Hcm5UJ+(!l9ujS;ct};3|%9?Z8qHJVzdX%qB}bR75B)U%F<mD!Q9DR<vWQdA}R2rJvD28B>MMCZ-X#YSQ!5XZ_F~oP)Z)djS2U^K#{3%y*mUZV(u*cb-O%vfez?8kAexjNn*w"
    b"t`JWO^6GBJZRR*wWi=tX=*poT>;o`}?KMHSx@tAJ>ojjAZk{^qXm`vtec|wCHKTmgI!B~$mLPWNxju`q1^#a-IBTuZjFVxaSm%a3gMC$>XTy^HsnIlRDjtU;Q`Xydf0<`@bQntuK)kY!Q#6K9iCL+Z"
    b"6=k13&@-?+-y6<r3ixya74Vt@HlMpwYBrS#nb*#z-Z~IOms!dDIdB>)+M1~dC=V+^0YEtV)tnh*#%42V3c5<(3xT7Pxva?1-zR*lAW~hN_E7;Yey&X=a>+DmtBSy;twc0`dvfE<vFV)4HocTJS58NR"
    b";N3_M(ooPMTHzRoq%>h@O~0yHC?7G7@{7rU(!_IT8x^{w(AH@%uMTt0Ai~)WyX?GxosJzn9nh5cAdDc{0SE~wS9`vCf>#A5V_A?EbU;o=Zb^KoxFC!^+uG8xiKvIxHgob_pN>g}vpVFdoY7saYCu(#"
    b"rK^WH@|tv5=UI7O00FK06b!C+maR~K&D{lyGta%lmqBpx_vwLUxZAC&8vf`zRV>e=^Xu?p=0HZ>DHS!mGt1>PV92<Xy`#TAB%1%)T%q90>cIqRA#U&hmxf4q#)D9rX5%Rga@6~mFs*flf;<zSHTQBG"
    b"jl7q>ejW{KvF2HxdrY7*dF_rM!AnOfX^U3vPEBlba-$9*k}BpB{%~i%5UFD$R>HW4Cq1`aytxXqH?9@|_KtjP4R}oXJUTo`>48?;`7S11Q*tGlmtC3JfEH2tB2T-IBCf5vHZ2itR8Q^R8h`Ofbo;IC"
    b"RNgx@`_a9mHGrdR#8myBSbsLt7$f$>c{SKif%WS8DngDabe;3DsyBDc(hS<i<<fJwh+Wyp7CkTdjy9-*4@x<%#SL~wklupHM2NNnDBE0|TfPBDd^CL&Psrfu$5vI*R|fE|$H8TJ1rxV9H$R)%uy4B_"
    b"Fx?7squ1j@Qui;N%A1&hUov+NxmMvsg&1_rk^)Ryq`nNQy7l_kgF!5RLO8}SO~QcU+jab_mg*R|bRv6DY~zpy43fmu(|JS`;FX`jhK$))moCSvP;cUONC6p4WzxnzCM@)w&yg0BIMXbgKgeF20VeOT"
    b"$c1LR<{l(NwA!)(nXr_!@?JWW!`@=bMpMtvumR7D%WNx36>+vXY|adT257)uq-t9o65WZYOni|92EruH1@7!i?Hv@cV)ibapCuklP%nFUM>1U<C6Bn@FbiUTw|toE4u)lb^9SO1T{~}rq7yW1Nae3d"
    b"bAV0=9X?NoJQl#MvZ#EBh^;A0!Ao`)fQX{JUju8ig;OV+3JHzq6Nuhz7SE}$!}~{6+N)jptWys|q)FDW6i)hPW=aQ3NuvmzG%Q@5HrLKU5Q;^nZ0|H#rT^(^56p#Y`Wn;a%Z9)-OBK8lMY5Pu^6>fQ"
    b"pXfa>1D3}T$$cP<H{vZ_($^7=UQ37BF1`1(Y09B<iVL9a>!HsbwYU$apQRq;)dY{J8{Ur(o6~<6#Zd~IO>XazIXR1=5p)Ta$J~(UV6LW#ke%bEccKC*_Xf11CFDbE{}oXE)_{t%uRm&X+de`Xk$l^J"
    b"HT1Ds7yU;OV3Rh#q{%o=Bnf!U8Zr>-zRPP)|LdRKo26Xz&0{UtI-hV5iMJ0D{^2p$uhGrCHV<L2q`d5o$7`=|0|T-)WY}~LqM_J3jP{wNB6e=VqUWnFzo{|WR-|LM!5q9`nLlVg=|aT8hud|0h}=)9"
    b"N?Jn5pG+KQKs$UEQb+Te1IgFo;2HHKGP_@SLsNx0jrt|l59E3<W|g&W2!0XX5?!w;2TLdG(if0_bqwkII*Ddn@uf{ZG8TAI**gm3)^WHOrcj0#Frm7xob;{CtBNdRe1kze9Xy-&HUg-q@Ij2kFz6)I"
    b"u-D)Kw@FK7iU;e|87(Iy+1c^}44&%1Rp3uF%+$H|S6lKD;x?r&>)&Wa14yf^D_RuJ)vn#|9J5}ZdkneV?_p5bjuR^kE(^_{Tl=`>iExI*`>s)wlM@IWtuZ2uHUwT8Oc$R-wR*4Ekb}A_9Vev5VX_x7"
    b"q#N#07?s#QJDSvyY{tr|e~s=kmgW#%_L!Qn#dXt$mWSLF0r?om;0?M>EQKF2N<<;JP+bq=IoA$$yNtQdZyxok1k`!nvy=;+Y0~*OcXM7!J#$m?ALtca&M%Im|G6ATw)ZP>{LfAtJAq$*&TsW|&KDYN"
    b"EcxpFmk#{BguntUN#eZ?08*5ld;jPRQtvH&j(s-;L^;!d_D2DG+GQD51*+B@l@O6G83<v1;6AXMVp1T&!!+tTP-1pxqg+q-(~@c~&>2mgo4i|k>=6{sEq-1*m>Ii~fScu6I>;Of@z@(mnss&$M!hVh"
    b"erJ~2F>MX|DWZy6GB#67MaMIpW@UR<NwWG<kEDQ(r1_q7X=*)I9b9XR*yWC+H^WMz?gJb0)e!u<kHGPQ2#h6{t1lc8;=MC6VHY%S@X?m7Ju}nligV*>eJ`h1gWWBX5X};^tW?a0zdCtrpC5v*;Z2{H"
    b")B=``I!%y|Mt90x%5#{<ty{RY^4j*gt`G|w7`fB-@E5b_?MrE<OI=@c6O6Y}X@)fJhN$Yd(Ln5A>tc3K?}MsId%<Y)0d0{PJle9OijFQ*pC89{MAcwfTED<;Z0{)V)D?~!16zWK;w+GLbPpi%P;~yl"
    b"#;jjQ;Wr<J^{W&0_jRH!UuE*&EZ@&pfcHN*z<a)q)9*e`Uri_f=BAV9dyC}&vyGwc+F-FZ`95ECQ9F%}m|EO?^fR#ITWN4q-g#(px>NZ@xPDTlNH}#)VjnrbD+pnn0}x;Jnx$U%;m*=gN14hgOhjd+"
    b"I#ato)P43cr(&nIGny?I4e_Um%g~}qTOBJs7cIA-Z8O$e)lv`c*@WW)C>tk~Gu&2Wv^i&srpQ*2rk*+wjkB6idCd9~H|}|Kt`2*HtfPCVw!gpHUuBrztYNN^vKycZ$61nIe=wl>dXFykQ+eUp<och^"
    b"KvniT%3-Y+{Vb{2SqMJlv9{n_!r*KoTKZdO{tZUWl|@yqGigN>Ae_?IK2p_i)RNURx>aj5gAJ2|GEkmKtW|W^@)co`JM8OL_Ju=R4m1OR`&^<KG=E3A3j~-5xQjm4c#IwP(fonkU~OTTnl$elTcGYP"
    b"eM^YkFbovW4N#x0$8Efg?qeP|{viGBgM9f?d0K6Xcx^_&b}wjU%7i`Ua0uGg)``Tj8e;H<;StpOFUvTBJ}f}<i^y!ZJ5u;}yE)|a<Goyy3E6EXF<YF&e76xrixce0d9~^^W+osXN#qD*f1yG<#Irjl"
    b"2&>60>eSop*j1Fbf;Y4hV!|V;BD#BXG&-zgp4%k@D{v}IO9!c$Menjld4Sz)(4|fr|AjYH-2YwH2NzSIxh1dmkBIIUyVn=H*Y9Tcy1vN0zR11)Y2;pCRh{4LHl1IA*}pq5JHIlizb}(|{&AM-e0z;O"
    b"Mqevug?H)JfQM5E5D?eBNr)s!$B<SXq~j`lPN}#dk-_M$65J~9Yq3WS6Zu>^R-_dhMpN~qE|$V47olB{x4xw47rh0wadwWMAXpZRGqoKwArFVG?Bw;;=4LrjFqsWAxS^W%YY}oWXT;`OruOk{K;+t|"
    b"0X(qFEG>tECzw=(OpZ=h?%bvM&cW!8uUXSO3hiV5fIj~!QT}Fqe!SY?s!Vk3m!O<kHhs%!JnzB=Kr#+USpa3@dL)INQr&yy!g}=ZAJL1*xh}-bawYKj5Bz)l8%_5wHVBcnF6~RTKMD%Nf?%Z)?->~f"
    b"@qBDF&sE*O;12~%Bf%2eO^0Bbldcphqa1a!VZk_1y>$>}7EI21FKS~2Aj!h)1#)WypH09!<exZ+@JR<|4(v-<Cb1i3(FK993%d4lbWMITk;bV5vHb|8!xs_GZx-|Ys~6=T)r+!!xsm^FH*$MT?Oxln"
    b"*wHN6>Q%m`P08ZaN8$}=X9C+21lO|!#z8;gw9o|9`=sb5ktRvLwgmWKfPt|nVQ!~2P`Zc&WG_l~z&D)<HIvcNrc_|3U|f1al=luiy?M3!DLYE@ZjTn-wY`l<@y@6HAZE`DBpU9-+oA#Ls5RUG6;g9e"
    b"(C@|vnBAbkSw5`n9=dY~V!WrPvs=!x)#|#DIvZp@@R~k<F2_d}{Y&xxUikV~UH*S?UH+?$>vy+teKorO(;MBtj>PXi5?`UkKPa?#ktJ3`NmY@zqmZ_fT~&#sFc$U>1kYw@xyH+2E*~oYybd5PmsIgh"
    b"5&%ypL?Hgdl8<i&lCg<vXZpr9ZertB+L1euHrq;>`50V{FH7TfOehq46RcxCv~yDDVIbaHCgbL=9U06WmtD&>S{yqE@Dr)?AW&IQmGK9PkuEav=}_yIkIHy|jE<H?DG|*BhL5}m#sc#sY|>H`=^|xY"
    b"atPHmq=&lB)xd>Mb+oS!Y)BKRV?*{<?amHOcMJ{GKoW1{MgD#koVt`n6KTpBoei27ZCxsZrB%D5ga2G+`gTCM%C;hV=*TgNYnA#-F?K6Jv+N5+7S4huY<=bIP!3lbmUyPZHZv+7O2d3TgTI9yXmFmb"
    b"jA-<7TR#8^*MexJvV{xB+9)xLP@nJ6(Scrm<j>XR*$$!PHKuA8cR8CFu%4aTxReiE*^EVs9V@ULS!o**wzZQOa(>F%+KfMz{oNcziP{{&+<%n=(`S-!<|C))OPT$nl-XDH;rCS^wioGBTf!uR&4{p="
    b"WxmYgO8TxHjec}i2_;|-IS5YkKMvk3k6o61Pi`XS(xCDrHdR6xDc148fYjwL;oejsz+^*v0|w!0S#*pUILbavB`>}@N&}su!8&4Dg4gM~!YtH^YWhYkE}WaQg*Y7vIw=n%0_$t`@O5{}sYH)Xv>Uho"
    b"hIJR+lF^r#DYUO3CdEjryQw6?;?Dgk4G;n;tu{CUjQq9VMrd?ArI|FWO?2e`ksbNMPyO@oQ(vPN{^3#JSGnUKWybffR{G!9O8-^S{x?*#k1t2{H#(|cbR++8`+I)*t^Y*7^{aF8_jOKQqrKn-Qo%BP"
    b"B5}qgDV4bM$u1KxG?ouS*SXymdoyECDW_po+DN}F)58d6kxbOw&H7NU&7F?dkd)|qvpiy0mv-EnV#HlFC^$zXOWRUK$B^jXFJ&0*zKZ2%gDVU>u;80Y=3Eo-j8}HxvU)}-bk3#Y;K0hdN#@zT1w|{0"
    b">ltYs7B`5nMce$ocivJJBnLG@Jf!2mt!-Y3Id~iXHuEzdsnBaQJNR^zg5tB2nZI>LQ(S0^y=lA1S1z?%Bx?1`cc>^(20VSzx~3dGgF)KkxRnfQjvQ^b4enkB!?3B_@IaMr7Fl^^XoOy8U@OeUm8FCj"
    b"ux@*&5%0#$VBa>I6e8<5`Wu}x*?Eh5ATzw$wn6ajPS31<Hbr@@?)v+J_Akt|owcYjh%vzT+(^MhUT~UunNZK+>pPJ&=ibQ3XS{En6=QZYOwwK^?yF8edD0j#N?H$;9Y+_fu|#=?cg>nwIt(~#hnX8P"
    b"iqm*>^eNxk?8VwF6o%6KGpi&;!l_uzel+TK5DZI!Be8orDaIHLZ_?y&YiCFVv-9_3@K$F-^LeyCaUJh6wU*)()J)FGT#ll>BA_P|h~~5-D5H<gk&`kNxeU%%jl2e$UAaOt0Dtw_i}peLXG|AQD^j^n"
    b"Strg;;fbn==CDHjT}@e)m=-(_z%Rjs5ob42NR^BmEoyYwH6dz8`i!2tIja^Sx4Q_He0mZ`wqT<@?4tWj6=@pWT(yLzk0>#_ch=q-Q@rTD^1wMd+eZZJ2i^%KyWy3PMi>bnGt0?(;w@3aHMN#ttd)~-"
    b"!?iJP{B~oIJK_iAY%@7%Z^iX8Yu8|B4NfPAHH#+9Fkg&wiD4X!ZlT*>Q)a%!-86n|ce=&u2!LsZt!(>LImpc{2)oL&S>DH0v>a6-=F2CPN!hLoTyDqGZ%H0ey?J$$s_Ti$R>v70$-{gl48?{FjUE=Z"
    b"&Ng(gIBZi%v-?uiUZNS{Z9nDOg(B_iND5Hz%LH6_xP2UA@FNAEr?ih%GH2W~#jLaQ?RfFJ{)~{JH7Qj}^hR8~Ko3^S86_{WI3Ze%VV^8|oDxs<bOxGsG<6{C{7VNNEk^ceJDYh+n%|6#TIYJx>oci_"
    b"ZF48nnR(E;@rM}LWP|eq&39i|x-Tr<KMhNF{eQ-po577acyZ0ORulkSlL&C>2%ycM5>sMr)yjbjSH(Jt@KoF&$`juKpX}DLZq-;@ap!y@AoS?_m?3_#34`Mwqm88;A0_WWBYX|cZq7>wz@Kwz-1nh?"
    b"h!)!?eZY7=9hR4EFsN&l;@iixtxie4A#LSCj}9?em(H#bGa5NZq0cHa<}V-3Ww0swghiLb|BSK&J2uB%##4fgmQ=Sf<biTHq!Rd-BUdvS8#eIBS*skB+On$_*F1~J;C-!wWI!Ff4S-%yMTi13JHCT9"
    b"9~|f+wA%y$oe6iFU*}GnH^5@!IM?#7X9qcKW=?3jdCCFZBG0U8aBkGU73giqG_k&D0|TX-STJ6J-y?2qmC1<GrR?iM8F{9SS5D9-?CAxQA00Hh2||pq>kK>rN*4C-=k%UGmVcRmshigfQ{l2<+7X7i"
    b"!z}bN_-FO=d0LIsHWKni=|G4uHka@|uizV}87z?&hT}Z6`^vMf#<Xdk<c{oRd*GCJf~a1R4lmtI*;_k}4WM0`gz?0_5ZNL?9S-4C9#x<Sme;G}AB{RNnQcNlZ?lY1(OO_o;mVlCZ9!7t+{e*rhC8}1"
    b"nn`b!^o`!nv)u<f@3VtCNuTgV<ARq!Oz=?Wx*ceatHUx;;jh~yiL&DD=U1|Pt=j2GVOXehqv<}fS6^iQpGoGw{2wi^&*-O#X3hH2JCnJP)3&`P42}sr@yj(Zm%Lz}wB0ovh#s0E!ud&FJt6gQ<q{nU"
    b"6J;gJ1u>b$_wMbxy(8M%gdy`W+Lhw3z4$gdOV`Er4%MB<Piax<c2i)~k~YI4gyc~=lib9lw<+J*-o14ry=FZ-E>T^YR&~L71UxzOGQUbkGsYI_ztN&NYb%=Bnz$<i<WY=<mg#7Jqc5_SO6c$0{{HjL"
    b"<LON3Hq3@yr#b<VvU$43ASeSy@4KGCGHvHwJF@4vk8!!*$k!xG(V3p^oKyAgU5Bf9b-~YOgyv3mb-`ogsN;4;^XACyS}C6~hDjg08{B>I1n@f6DX|ShM9!5kWs(tk=hojN>-qz+4lc$fMx;CMa=h2A"
    b"Ni_Q5HG0*`nmc8{<U7|r#{{GLzVRSNf}-QXG>Q&cnfs!<O<TO_m|*bjk+WQsr`GmgB;xC=-{}8IY+-)MOor~~{hR+Ozp+Nyloh%tUz$flUHpp(&umyq$?MNSK0n3<Eh;(U3B>n9vP$KnsA-u!@Ui~r"
    b"BmK{JA5NCtTrt)k+Yn3XmC*%~m7el4!}*x|BP1>Y&`I<C6azCt`#b~}k|>iqV^80??eU9tQmyT5Ms+Boi9>1}l5528kt&Paouf@S7FvHDHM_od$X=}l&Unn=F_{UR-FOXj-pq!QHjS%0w0_*8N#RG>"
    b"yIk*H^w+%p{>mrUD~Uyzl;-q`4h#}%ot2tBE4#P0&aRIX(>s^^PLn#GHHUoK;uA#JrWmoY?XHmc3snqrf7Z{Fht5y(R^U~WY|AK1Rv}zHHLG8~t7yJY8LwTD6OKGqD*bWfD@`uT>z(w9`O!wjUJc7`"
    b"zKnOzS;|FwF3{QFL1M<I|6+H(50maI*Ni>wM~F3_p4OTKSoFXc$He4Z14fh6uogC^X3}nU`)N4r(y7YlrAKRj-oNvx%iF-s*o>{}b1CMgr~9dK*@~;F!g*e4<d|@iuH<yeMl^_~=yV7dvq0`?zuvp^"
    b"{42zK{zYQ`eFEq~VaIVv=ydhrsxYMw2!+&B9(SY;;>S#K^^;1*yO$k9Er(CPu-2Wat?OberdoBo%i{6+(PeJ^H%|Mc)B2so{V}}Jg_pt)O!^W$#AA3(!r8_#^!9lrhIH&}r#<Tdw(AYs;|mjUBVh2m"
    b"O*^MXlf=7s|6$#>wHcDT!J12rL#e*mc`^p2N#W0f<Sh}xbo9ZbR@S|T4!M;rGET6TJP-Hoo&WTY=4>-0DJ_u$bB*Q!z0~m>V*7P>be#0i5|`xTZh?dbF>hlB?o+zkHW=|d33uMP_xBNAqp+5HN6|oA"
    b"94|Dcu7h0vRcyG9x;}f?_c`Ca<}Z=w9|M@k$8&h;%Vqa@6ha8x-W<_3LJO19i6zO8WAe^bzYi4hxK}-I7uD9!ZJ5^%#kQ1L)7)#1uht*NaPTayIs(H&-hQs}snJ}lh%rn|>G96JU*l!EQfduZe*?XJ"
    b"eb^#Vy7M_-+xcUA)uIX8#s$Tq_WtERUt4`2$nojB`(y0HaG0Hg!+Rdjc<HTTo&zymuftfk&KY@6xPOuR^yheh(WPe_IFtLxzcQ+B7ax7NptAe_Z*ga{WG4=T(HG)Y$u`FDaP#h?^9gQes?26ukVO{V"
    b"NsKYF{*Gi<bO1dMH$&Ekrdrcoo$`>mIv(8%$5WGj!o+@$@YP+h2g+Ordq#r4aug`?kLRQdQ{{URq>~hy5BZQzzD{G6^GVkd5fxVs8-i6MD5N6OLm=O|T<M8|m7}oL9`}XnAVxJU)=lB}XUA-EgQxDb"
    b"^uOjL)Vmq{h3J0#wc!3C?Yli9$6LDcxsLVHh%2w}-Wc)ys1aEd^QS=BdxSndTbfkeRfNmW2Ytv)Tm`LNqA8bdm{1?DKj_NmP*?78F7-@yxpTP;NqnI=Xg=^mVey)7fY(Q)>O25t$X!P3HE!Ys{zZhh"
    b"0sy&=y`A3kx*7FrZiJ6=JLWSX*rPV>DWBm9ukop=CX4KuOxZQhl`KRAJCRJ}UUkIHhZ&JKFtj<&KTz&w#P$vDhF*}e-WvH*szWeMn@pTiq8}YUtZP0MSyPZWA2<Eg^HuBBnOD?9Orb+nS2kq_Ct6T6"
    b">kdte9nlY$EtP>&A$vDyuJ`>w?lN7MuIVn}Q|75ZAV&`bvRk$kr8_%kC2kOpT^R_v5~##uH8+*8@GVvxO=|7PS4bReutqqVt8)3ZDSOssYX*hISXxPp-8}o7lEQN)IgNed@#BaGcQUD}*{He^dKZ)I"
    b"(poFaNy7+v5ao9L0f?sRG!Jmy4f8mQ_vBbJU0=78=d=<jC{>-9>?5nEq&24lxSYDh807wr7MiqFFk?joeJ=aAW1~!qx?XqY#~)A$5nLB804GRMf>Cm_ixb%ajd2llpGk<uHx#`=B<-=1t{bFIs|-w6"
    b"{{JXJTIaj;s>~=MUA~~Zl3#}q5bZSN(tOeOsJ~X}8Z&X*H11gI@%v<An^SWMVwd1ka9M?{VuAR&19p!KAr-R{S1L8gIvqkC(k}(Z-wuxmuj?DyoRafJe6KcXI;O26HnkR@C)6Ai6tR$TKFHa+W>j9V"
    b"_$w_wJzYW2uEXZqoQZGY7NAxTA(yc@e{h%JlVqk8H~_iip3Ma*?=4QK=qj@yO!j5G;Axu^@c1rttoR@G5=H?ABI=@w_(qO>!B?)N-u2##wi`VlTfck2pXN?6HQ8vN*ZJwCgsAM{3kEKg7fgB<zkH1<"
    b"hn-E#Yi@34=8rlx6I!<R!A$jibs$WWnNfA=zUZfVH6pe-%hviMBuzvP?TYd9$@?du^|Y+fFS$^7rZv+qIxNqB2`IRBcbgOIO~`l^2cusDiBhlU;(AcEgDsL0s0$X_BLTe<CJkFD(dgUVL;f&hEeIIS"
    b"<XF^T!Ykp$RwE~)$8P>Pd8jLo77byt&<psn->g>8S@d6H=QgL#EHQVKe8?KD%JFQhIF9-$TWdce>OzBzyU|kK@}kR4<CJjh)NP8m4Dw>Sa|NTV*kYfL^WW6%P@#cal_d&hWTqfgJmB<Ee9~?=P<yUE"
    b"#3Cro@E`V-jWvJFe?y)v-ZgAdM5sX7fLnNzQgJTHHIDmPLDM{mdw4oua8*G?ueVS8rUcO4T~9ie*b^U(s#&}Kbjgp_SvJk;Cbi*P^q7JhD_JDqvDoA7^WH(lZBB}lMALFa^CH4QSlz_CJ=ssV=>oNr"
    b"zwHXiJ;Y!s@KW(KZ$=9c9Iaw(XZ)?WGH1oWj2~1vlvc$a_tvJveethJmARj>(u+VYN0v@nY)IusbIJ!%Z+uRsT2E^xO^auU7vL)N?pa^;Ppt;diHqVAYszMkNVsIGJ<=_!3gbBRR|atfsk-v+cccFp"
    b"_k*U^MF|h&7VCCy5V`9NH{zf#Hr-j+*Gi<sxwERO!fO7Y)37VQMjeSOgR1qWz|VIIZzdS6J{yJK?QWzD0sA7_c8R@PxfcJ?jg0z~<=?pIaR|@NC>N4FD-0CwxUucr&2_qtjQr7oYxO8s2#t=w(p`<T"
    b"E-c3C;hoK&bOKnNrL4L`j#ynH1Xc+`p?P<dC{|NMCFQj5b~j++w!c{GZ@<cgR<-R99Gj*9A$l3{D7BOJ^N8Ce%J<sb<tRDMz!#!wQf~I`a^DFt7bS|%@+E?ikDA`<jaPW#)8Edi=9uo1qppu+;XION"
    b"m1si}NN1aZ&R@Rd_(?czyV4~~Buv(!Y=(#5QIPDPL+%JpL9?rPM6LW77S;1$^~zOR+NSvOvCwS17MbPfsx4Exww&$!y-P?ga-r~REUM~kH8NDE;?l9C2cMlp<ZP%M-T6H#Cnls9lZ&cbJ$op0S=yq;"
    b"cs_T#5x|_FXU()QYo-ib*CohB5?=ZyB|j0-R|>UMMo9k$Srl#b<7T)NM?6`xCz-!g-z8~Ed2)3Ix{-2ojn`Gd87<Ki?%U;~6MHDl*hiTU)V?qi#UGq7N}H83)X}}$wqKcP#ws=+D)ara)YOUXuzo5r"
    b"t#AWvz|K(&^e6?tlS_`h*oNH<l;z`Prg}29)tc?WBr5lwCJ~uo&6Xz=IR<|G6qHn%2bcLyZZ`TMdL%YJo%_M#H%gg8=Zgw8qMD^gehTwc>M?)NH!nalJ2*nB2F1vNhJnJ>+NJn?#HuWte9fq38T&$S"
    b"rH8$?Y@^*g=Ic|cdS2qatI;B=78*d$18ROBZK_>|?7IYzA1gYkZ8Oe|^nXePU7bJZCFgSdk>!r6L0xI0J68JX7^@+$D95k|WLIB{JJe_}eYs8b9OR48U{m2dxmfU~gE~QK2V<gF!{QPUuI)@0<hag9"
    b"`oFmudzXRPTMW$R3@oHaeA_p#OJ9^kd=;N76h&PCu6>EMtmoGhnW5mzUAg%~(%F~2$G$9wecAKu%idsL_6qy59QI||?8{Qwm*uc8OJZO44*RlK*_Yk0FD<f0-K2|z@^P_sd7aPTG&h@Mncg=Uw&-)y"
    b"sv+siasN{9ATLWrUY3KrEERcKF7mP$k(WJ+yzDLHWogLEa*&s$ATN6jd095{vQ*?{ImpXWk(cElFUv$;mV>-333*u#^0H*)WhuzZGLe_1BQHxqUiKF9vWJnEy@tFj1$kK}^0FM{WqHWUQjnJ=A}>op"
    b"UY3cxEE9QIF7mPz<Ymdo%Tkb+Wg;(2L0*=LyetcOSswDTMC4^@$jh>jm*pWZOGI9lh`cNtd08IvvNYsniO9?Hke8((FMA7l**nO~-a=mX7V@&!ke8()FUvq)|NILt{2cx"
)
# TEST CASES
MUTATIONS = (
    ("p ** (e % 6)", "p ** (e % 3)"),
    ("for j in range(5):", "for j in range(4):"),
    ("-r if p <= 23", "r if p <= 23"),
    ("three |= two & m", "three |= one & m"),
    ("range(z, 40, p)", "range(z, 40, p + 1)"),
    ("h += 1", "h += 2"),
    ("n //= p", "n = n // p + int(n == p)"),
    ("1 - 2 * (i % 2)", "1 + 2 * (i % 2)"),
    ("r[:i] + r[i + 1:]", "r[:i] + r[i:-1]"),
    ("h, m = split(abs(d), p)", "h, m = split(2 * abs(d), p)"),
    ("(p - 1) * (P // p)", "(p + 1) * (P // p)"),
    ("return e + h", "return e + h + 1"),
    ("all(sum(x * y for x, y in zip(a, row)) % M == 0 for row in b)", "True"),
    ("abs(determinant(b)) == M", "abs(determinant(b)) >= M"),
    ("for k in range(1, n + 1):", "for k in range(1, 2):"),
    ("must(area > (12 * B + 60) ** 2 * prev)", "must(area >= 0)"),
    ("max(hits) + 11", "min(hits) + 11"),
    ("(max(hits) + 11) // 12", "(max(hits) + 11) // 11"),
    ("x *= 3", "x *= 9"),
    ("y *= 5", "y *= 25"),
    ("(0, 3, 0)", "(0, 2, 0)"),
    ("(6, 6, 0)", "(6, 6, 6)"),
    ("for p in PAL[:8]", "for p in PAL[:7]"),
    ("7 * (sum(weights) + 2)", "5 * (sum(weights) + 2)"),
    ("(2 * c + 1) % ell == 0", "(2 * c + 1) % ell == 1"),
    ("V = y ** (4 * ell) -", "V = y ** (4 * ell) +"),
)


def fixture(env, rec):
    f = lambda n: env[n]
    ck = f("must")
    ck(f("split")(196, 7) == (2, 4))
    ck(f("masses")(725, 11) == (179292960000, 174636000, 238683793878794880000000))
    ck(f("determinant")([[2, 3], [5, 7]]) == -1)
    ck(f("shifts")(30 ** 7) == (810, 341718750, 468750))
    ck(f("local")(2 ** 64, 1968300000, -28, 23, rec) == 68)
    ck_err = env["CheckError"]
    k0 = "%d:%d:%d:%d" % (2 ** 64, 1968300000, -28, 23)
    e0, b0 = rec[k0]
    bad_cong = dict(rec)
    b_c = [[r[1], r[0]] + list(r[2:]) for r in b0]
    bad_cong[k0] = (e0, b_c)
    try:
        f("local")(2 ** 64, 1968300000, -28, 23, bad_cong)
    except ck_err:
        pass
    else:
        ck(False)
    bad_det = dict(rec)
    b_d = [list(r) for r in b0]
    b_d[0] = [2 * x for x in b_d[0]]
    bad_det[k0] = (e0, b_d)
    try:
        f("local")(2 ** 64, 1968300000, -28, 23, bad_det)
    except ck_err:
        pass
    else:
        ck(False)
    bad_gs = dict(rec)
    b_g = [list(r) for r in b0]
    b_g[0] = [x + (1 << 30) * y for x, y in zip(b0[0], b0[1])]
    bad_gs[k0] = (e0, b_g)
    try:
        f("local")(2 ** 64, 1968300000, -28, 23, bad_gs)
    except ck_err:
        pass
    else:
        ck(False)
    # Small synthetic rows use actual fixed forms and dyadic radius.
    rows = ((1, (2, 23, 41)), (11, (2, 3, 181)), (16, (17, 41, 97)))
    ck(f("reduce_box")(2 ** 64, 1968300000, rows, rec) == 73)
    keep = (1, 2, 3, 4, 5, 6, 8, 9, 10, 15, 16, 20, 24, 25, 27, 30)
    target = tuple((30 * w ** 12 - 29) % (30 * L) for w in keep)
    ck(f("low")(30, target, 5) == keep)
    ck(f("cyclo_height")(2 ** 100, rec) == 3226)
    ck(f("cyclo_low")(70, 5) == (6, ()))
    z = f("cells")(21870000000, A, 1)
    ck(hashlib.sha256(repr(z).encode("ascii")).hexdigest() == "fe38b832023814ab38ea82e038a15aca76dc959a5136a1d4516020b270d91b35")


def mutate(rec):
    before = Path(__file__).read_bytes().decode("utf-8").split("# TEST CASES")[0]
    for idx, (old, new) in enumerate(MUTATIONS):
        must(before.count(old) == 1)
        env = {}
        exec(compile(before.replace(old, new), "<negative>", "exec"), env)
        env["CheckError"] = CheckError
        try:
            fixture(env, rec)
        except CheckError:
            continue
        raise CheckError("mutation survived: %d" % idx)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    rec = json.loads(zlib.decompress(base64.b85decode(CERT)).decode("ascii"))
    fixture(globals(), rec)
    pcs = ((86400, 8064, 0, 16), (86400, 15360, 0, 16), (115200, 11904, 6368, 25))
    for k, (H, rs, J) in enumerate(PH):
        count, direct, miss, rows = cells(H, rs, 120)
        must((count, direct, miss, len(rows)) == pcs[k])
        B = 2 ** J
        chain = []
        while True:
            nb = reduce_box(B, H, rows, rec)
            chain.append(nb)
            if nb >= B:
                break
            B = nb
        must(tuple(chain) == ((77, 12, 10, 10), (90, 13, 10, 10), (121, 13, 10, 10))[k])
        must(not low(H, rs, B))
        print("phase", H, count, direct, miss, len(rows), "box", *chain, "low=0")
    serial = json.dumps(REFINED, separators=(",", ":")).encode("ascii")
    must(hashlib.sha256(serial).hexdigest() == "4978e903ced180fa6845142ea0ddd152201f28e4087af12d868c503d6a97d9db")
    must(all(all(p % k for k in range(2, p) if k * k <= p) for _, ss in REFINED for p in ss))
    B = 2 ** 100
    for expected in (121, 13, 10, 10):
        B = reduce_box(B, 30 ** 7, REFINED, rec)
        must(B == expected)
    must(not low(30 ** 7, A, B))
    print("refined: 74 supports 130 pairs B=10 low=0")
    B = 2 ** 100
    for expected in (3226, 515, 429, 429):
        B = cyclo_height(B, rec)
        must(B == expected)
    for ell, expected in ((5, 887), (7, 65)):
        must(cyclo_low(B, ell) == (expected, ()))
    print("cyclotomic: B=429 ell5=887 ell7=65 no exceptions")
    for y in range(2, 20):
        for n in range(1, 120):
            h, r, bound = masses(n, y)
            must(h <= bound and r <= bound)
    mutate(rec)
    print("primitive shift minima:", *(shifts(H) for H, _, _ in PH))
    print("source negatives:", len(MUTATIONS), "PASS")


if __name__ == "__main__":
    main()
