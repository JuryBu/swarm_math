# Two contour and moment realizations of the tilted Toeplitz tau

## Abstract

We distinguish the oblique compression of a Hankel product, its determinant, and the finite matrix that dresses an isomonodromic connection. A two-circle lift gives an explicit IIKS representation of the compression. A different, mixed-moment Riemann--Hilbert problem (in the mixed multiple-orthogonality framework of Daems--Kuijlaars, Bertola, and Bertola--Cafasso) gives a direct residue proof of the tau identity. Its size is twice the size of the minor and does not depend on the orders of the poles. The scalar normalization contains a bare diagonal tau and an infinity leading-coefficient correction, but no extra Gram determinant when the Fredholm tau already includes the Gram determinant. We give finite period equations for the full marked data and explicitly close all seven shifted-block families of Petrov's symmetric Laurent flows (separating the blocks requiring full-symbol moments from those reducing purely to one-sided Wiener--Hopf jets). The statements are local on strata of fixed pole orders, multiplicities and logarithmic exponents; off the solvability locus $D\ne0$, on any smooth connected ambient stratum component containing at least one solvable point, the scalar JMU tau extends holomorphically **locally (in each branch chart) or on a simply connected branch cover**—downstairs, pure braiding of marked nonintegral-exponent poles can multiply the scalar tau by a nonzero constant—while its effective Cartier zero divisor descends globally on the component and coincides with the divisor of $D$ with multiplicities. Varying monodromy exponents is not an ordinary JMU time.

## 1. Statement and conventions

Circles are counterclockwise; write $I(h)=\oint h(s)\,ds/(2\pi i)$, and $[z^k]$ for a Laurent coefficient on the specified annulus. Index rows and columns by $0\le i,j<N$. The symbol $\phi$ is analytic and nonzero on an annulus about the circle, of winding zero, with rational $\partial_z\log\phi$. Row profiles $\theta_i$ are rational, bounded and analytic outside the circle and regular at infinity; column profiles $\xi_j$ are rational, bounded and analytic inside. Polynomial profiles mean polynomials in the respective Hardy variables. Assume the chart $R=\Theta T(\phi_+), C=T(\phi_-)\Xi P_N$ has invertible $\Gamma=RC$. Write
$$
a_i=z^{-i-1}\theta_i,\quad b_j=z^j\xi_j,\quad W_{ij}=a_i b_j\phi,
\quad M=I(W),\quad M_1=I(z W),\quad D=\det M.
$$
Let $\phi=G\phi_-\phi_+$ be the normalized factorization and $L_k=[z^k]\log\phi$. Thus $G=\exp L_0$, $Z=\exp\sum_{k\ge1}kL_kL_{-k}$. Petrov's Fredholm tau is $\mathcal T=\det\Gamma\,\det(I-\Pi K|_{\ker R})$, not the second factor alone. Here $\Pi=1-C\Gamma^{-1}R$, $K=H(b)H(\widetilde c)$ with $b=\phi_-/\phi_+$ and $c=1/b$; unsubscripted $b$ denotes this ratio, not a column profile.

**Theorem.** On each local isomonodromic parameter leaf (a small branch chart with fixed logarithmic residues, fixed divisor multiplicities, and fixed local branch choices), on the open solvability chart where $D\ne0$, there is an explicitly framed rational $2N$-dimensional connection with
$$
\mathcal T=\tau_1\,\frac{\exp(\operatorname{tr}\Lambda c_\infty)}{\tau_0 G^N Z},
\qquad \Lambda=\operatorname{diag}(I_N,-I_N).
\tag{1}
$$
Here $c_\infty$ is the diagonal constant in the expansion at infinity specified below; $\tau_0$ is the explicit pair interaction (8). The time-independent multiplicative constant in $\tau_1$ has been chosen as in (1). The trace-class determinant itself has an equivalent two-contour IIKS realization of dimension $2+2N$. These are dimensions of the given realizations, not minimality assertions, and the two realizations (the two-circle IIKS operator lift and the constant-jump mixed-moment RHP) are identified at the determinant level rather than via a proved rational gauge equivalence of their jump problems. All finite coefficients of the moment connection are determined by an explicitly closed finite augmented period differential system (5) whose coefficients lie in the rational function field of the full marked data (pole positions, irregular principal-part coefficients, and varying leading amplitudes, or equivalently with leading-amplitude logarithmic differentials recorded separately); no elimination of the auxiliary period coordinates is claimed or needed. On the symmetric Laurent flows (where Petrov's list (5.11) is defined), this differential system can be enlarged to include every one of the seven shifted-block families in (5.11) (which use full-symbol moments together with one-sided Wiener--Hopf jets as tabulated in Section 4), whereas for general rational logarithmic derivatives the deformation variables are the residue/period coordinates of (3)--(5). This is a determinant-level realization of the oblique tau, not a claim that differentiating the bare compressed kernel alone already gives a constant-jump problem.

Local leaves allow motion of marked points, irregular coefficients, and rational profiles of fixed divisors' multiplicities, with leading amplitudes allowed to change. Pole positions, amplitudes, and principal-part coefficients may be taken as coordinates on a smooth ambient stratum; an arbitrary analytic parametrization pulls back the resulting equations on the open locus $D\ne0$. Combine coincident factors first on a persistent collision stratum. The theorem is not a confluence theorem identifying the tau constants across different strata. Off $D\ne0$, on any connected component of a smooth ambient stratum containing at least one solvable point ($D\ne0$), equation (1) extends $\tau_1$ holomorphically **locally on the component (in each branch chart), or globally as a single-valued holomorphic function on a simply connected branch cover**; downstairs on a non-simply-connected stratum, overlapping branch trivializations can differ by nonzero multiplicative constants (even under pure braiding of labeled nonintegral-exponent poles; see Section 6), whereas the **effective Cartier zero divisor** of $\tau_1$ is invariant under constant rescaling, descends globally to the ambient component, and coincides with the zero divisor of $D$ with multiplicities. Restricting to a smaller parameter subfamily contained entirely inside $\{D=0\}$ yields the identically zero holomorphic function rather than an intrinsic effective Cartier divisor on that subfamily (Section 6 gives an explicit example with $\Gamma\ne0$ and $D\equiv0$).

## 2. The actual Fredholm operator

Choose circles $|w|=s<1<r=|z|$ in the analytic annulus. The Fourier formula, with both contour measures normalized, gives
$$
K_{ij}=\iint b(z)c(w)z^{-i-1}w^j\frac{dz\,dw}{(2\pi i)^2(z-w)}.
$$
Indeed one sums $(w/z)^k$ over the shared nonnegative Hankel index. Define $U_i(z)=z^{-i-1}$ and $V_j(w)=w^j$. The Hardy bridge is $V(w)U(z)=1/(z-w)$. After projection its bridge is
$$
S(w,z)=V(w)\Pi U(z)=\frac1{z-w}-u(w)v(z),\quad
u(w)=V(w)C,\quad v(z)=\Gamma^{-1}R U(z).
$$
Both profile vectors here are rational in their arguments. For example $C e_j=P_+(\phi_- b_j)$: multiply the poles outside the disk by the analytic germ of $\phi_-$, retain their principal parts and the polynomial part at infinity, then project. More explicitly expand the rational $b_j$ in polynomials and $(1-\alpha z)^{-k}$: the backward shift preserves their finite-dimensional joint span (include all lower orders and polynomial prefixes). $T(\phi_-)$ is a convergent series in that shift on the span, so preserves it. Transpose the argument for $R$. This does not say the coefficients of the profiles are themselves polynomials in the times.

On the direct sum of the two circles use zero diagonal blocks and off-diagonal kernels $L(z,w)=b(z)c(w)/(z-w)$, $L(w,z)=S(w,z)$. The off-diagonal kernels are analytic on separated contours and are trace class (Fourier expansions converge absolutely in trace norm on slightly smaller annuli). The Schur determinant identity and cyclic interchange of bounded/trace-class factors give
$$
\det(I-L)=\det_H(I-\Pi K)=\det_{\ker R}(I-\Pi K|_{\ker R}).
$$
For the first identity one can factor $K=U L_{oi} V$, using the contour transforms $U$ and $V$; $L_{io}=V\Pi U$. For the second split $H=\ker R\oplus\operatorname{ran} C$ and observe the zero bottom row of $\Pi K$. There is no invertibility requirement on the head $R|_{P_NH}$; Petrov's separate graph representation on the *canonical tail* does require it.

Write $L(x,y)=f(x)^T g(y)/(x-y)$. In blocks of lengths $1,1,N,N$, use
$$
f_o=(b,0,0,0)^T,\quad g_o=(0,1,v,zv)^T,\qquad
f_i=(0,-1,-wu^T,u^T)^T,\quad g_i=(c,0,0,0)^T.
$$
These block lists are instructions for concatenating scalars and column vectors (the last two entries of $f_i$ are columns). This gives $(w-z)S=-1-wuv+zuv$ and $f^Tg=0$ on each component. With measure $dy/(2\pi i)$ the normalized IIKS problem has jump $I-fg^T$, normalization $I$ at infinity (equivalently absorb $1/(2\pi i)$ into $g$ for Lebesgue contour measure). The lift is valid without rationality of the log derivative. It is *not* legitimate to infer isomonodromy just from this factorization: although integrable kernels satisfying endpoint-deformation or standard IIKS hypotheses admit rational differential systems and Fredholm/JMU identifications (as in Palmer [Pa, (0.1)--(0.2), §2] and Borodin--Deift [BD, §6, Theorem 6.5]), integrability of a numerator alone does not establish an isomonodromic realization for an arbitrary oblique tilt. Likewise, the periodic-energy and generalized contour-integral determinants of Baik--Liao--Liu [BLL, Theorem 3.10, Proposition 4.3] and Liu--Tripathi [LT, v1 Propositions 1.1--1.2, Remark 1.3; v2 Theorem 1.2, Remark 1.4, §2] (where the homogeneous tilted interpretation and distinction from Petrov's Fredholm operator are explicit) yield finite-rank contour kernels, distinct from the present two-circle lift of the generally infinite-rank projected Hankel product $\Pi K$; similarly, Tierz's subsequent discussion [Ti, closing section and ref. 52] treats finite-band products and a finite-rank reduction for a special nonvanishing product symbol while explicitly distinguishing those constructions from the general rational-logarithmic-derivative closure problem. Finally, the rank of $\Pi K-K$ is at most $N$; the rank of a numerator representation is not the operator rank.

## 3. A moment dressing without an intermediate pivot

First deform the jump contour slightly inside the analyticity annulus of $W$ so that it avoids all zeros and poles of the rational profiles $\theta_i, \xi_j$ (no tilt can vanish identically under the nondegenerate chart hypothesis, and the contour integral $M=I(W)$ is unchanged by Cauchy's theorem). Set
$$
H(z)=I_s\!\left(\frac{W(s)}{s-z}\right),\quad
Y_0=\begin{pmatrix}I&H\\0&I\end{pmatrix},\quad
P(z)=\begin{pmatrix}zI-M_1 M^{-1}&M\\-M^{-1}&0\end{pmatrix},
\qquad Y_1=P Y_0 .
\tag{2}
$$
The interior boundary value minus the exterior value of $H$ equals $W$. Both matrices have jump $J=I+\left(\begin{smallmatrix}0&W\\0&0\end{smallmatrix}\right)$. The block $W$ has rank at most one everywhere and rank one identically on the chosen zero-avoiding contour. At infinity $H=-M/z-M_1/z^2+O(z^{-3})$, so $Y_0=I+O(z^{-1})$ and $Y_1=(I+O(z^{-1}))z^\Lambda$. The upper-right coefficient of $z^{-1}$ cancels and the lower-right leading term is $z^{-1}I$. In particular $\det P=1$ and $Y_1$ is the unique mixed-type normalized solution: the quotient of two solutions is entire and tends to the identity. Conversely, invertibility $D=\det M\ne0$ is **necessary** for the existence of *any* solution $\widetilde Y_1$ with jump $J$ and asymptotic normalization $\widetilde Y_1(z)=(I+O(z^{-1}))z^\Lambda$: the lower-left $N\times N$ block of $\widetilde Y_1$ has no jump across the contour and is $O(1)$ at infinity, so by Liouville's theorem it is a constant matrix $C$; subtracting $CH$ from the lower-right block removes its jump and leaves an entire matrix that is $O(z^{-1})$ at infinity, so by Liouville's theorem the lower-right block equals $CH$. Comparing the $z^{-1}$ coefficient of $CH=-CM/z+O(z^{-2})$ with $I/z$ forces $-CM=I$, so $D=0$ strictly excludes any normalized solution rather than merely spoiling the ansatz (2).

This $2N$-dimensional unit-multiindex problem specializes the mixed multiple-orthogonality Riemann--Hilbert framework of Daems--Kuijlaars [DK, §3.1, (3.1)--(3.3), Theorem 3.1] (with $p=q=N$ and all indices equal to $1$, here on a complex closed contour without their real-line positivity hypotheses), using the rational Darboux/Schlesinger dressing philosophy of Bertola [Be, §2.2, Theorem 7.1] and Bertola--Cafasso [BC, Theorems 2.1--2.2]. Unlike Bertola's Theorem 7.1—which treats one polynomial family against multiple measures with infinity powers $(n,-n_1,\ldots,-n_K)$—the present closed-contour construction treats two independent $N$-tuples of rational row and column tilts simultaneously via a single collective shift $P(z)$ requiring only $\det M\ne0$, without successive principal-minor pivot conditions.

Use $F=\operatorname{diag}(a_i,(b_j\phi)^{-1})$, and $\Psi_k=Y_k F$. Then $F^{-1}JF$ is constant, with an all-ones upper-right block. Possible branch cuts of $F$ have fixed diagonal connection matrices: the scalar monodromy of $\phi$ acts on the whole bottom block. Branches are continued from the annulus on either side, with cuts away from the chosen jump contour in each component (total boundary monodromy is trivial).

Write $l=\log F$, diagonally, and $h_{ij}=l_i-l_{N+j}=\log W_{ij}$ locally. With $\partial$ either $\partial_z$ or a time derivative $\delta$, let $q_{ij}=\partial\log W_{ij}$. Then
$$
A_0=\partial_z\Psi_0\Psi_0^{-1},\quad B_0=\delta\Psi_0\Psi_0^{-1},
\qquad
(A_0\text{ or }B_0)_{i,N+j}
=I_s\!\left(W_{ij}(s)\frac{q_{ij}(s)-q_{ij}(z)}{s-z}\right).
\tag{3}
$$
Other off-diagonal blocks are zero, and the diagonal is $\partial l$. For the spectral formula integrate by parts on the closed contour. For time derivatives differentiate under the integral. Constant exponents make the $q$ rational; this includes finite higher-order poles away from zero. The divided difference of a rational function is a finite sum of separated rational terms (expand partial fractions). Consequently (3) specifies *rational matrices* using finitely many ordinary periods, not unknown contour functions of $z$. The dressed pair is
$$
A_1=P'P^{-1}+P A_0 P^{-1},\qquad B_1=(\delta P)P^{-1}+P B_0 P^{-1}.
\tag{4}
$$
It obeys $\delta A_1-\partial_z B_1+[A_1,B_1]=0$ by commutation of derivatives; there is the analogous identity for two times. With logarithmic phases only, put $A_1=\sum_p A_p/(z-p)$ and $B_1=B_\infty-\sum_p(\delta p) A_p/(z-p)$, where $B_\infty=\delta c_\infty$ and $A_p=Y_1(p)\operatorname{res}_p(l')Y_1(p)^{-1}$. Taking simple-pole coefficients gives
$$
\delta A_p=[B_\infty,A_p]+\sum_{q\ne p}\frac{\delta q-\delta p}{p-q}[A_p,A_q].
$$
The infinity term is removed by a constant-in-$z$ gauge. For irregular phases (3)--(4) give the full rational pair, not this simple-pole equation. The analytic prefactors supplied by (2) frame the formal solutions even for repeated eigenvalues and integral exponent differences. No theorem requiring a simple leading spectrum is used.

## 4. Why the equations close

Let $S$ contain all finite poles in the rational data and all auxiliary evaluation points, including zero as needed. Set $E(r)=I(\phi r)$ and $d_\phi r=r'+(\phi'/\phi)r$. Then $E(d_\phi r)=0$. A finite spanning list modulo these exact terms is effective. At a pole $p$ of $\phi'/\phi$ of order $m\ge2$, $d_\phi (z-p)^{-k}$ has nonzero leading order $m+k$ for $k\ge1$. At order at most one, the coefficient at $(z-p)^{-k-1}$ is $\lambda_p-k$; keep the resonant power if $k=\lambda_p$ is a positive integer. Thus retain orders through $m$ at an irregular pole, and at least order one and any exceptional order $1+\lambda_p$ in the regular case. Reducing higher orders introduces terms at other finite poles only up to their original orders, and at infinity only bounded polynomial degrees. At infinity, if $\phi'/\phi$ has polynomial part of degree $d\ge0$, use $d_\phi z^k$ with leading degree $k+d$ to remove polynomial degrees above $d$. Otherwise $\phi'/\phi=\rho/z+O(z^{-2})$, and $d_\phi z^k$ has leading coefficient $k+\rho$ at degree $k-1$; keep constants and the exceptional nonnegative degree $-\rho-1$ if necessary. For a finite point with no pole of the connection take $\lambda_p=0$. These reductions terminate: finite reductions do not recreate excessive orders elsewhere, and polynomial reductions do not recreate excessive finite orders. A spanning list, not a basis, suffices.

For every retained weight $e$ the explicit evolution is
$$
\delta E(e)=E\!\left(\operatorname{red}\left[\delta e+e\,\delta\log\phi\right]\right).
\tag{5}
$$
This gives a closed finite augmented period **differential** system whose coefficient field is the rational function field of the full marked data (pole positions, irregular principal-part coefficients, and varying leading amplitudes, with leading-amplitude logarithmic differentials entering linearly if varied), even with redundant coordinates. It computes (3), $M,M_1$, and their derivatives and hence (4). Moments of higher pole order are Cauchy-transform jets (residue coordinates); polynomial and zero-pole moments are shifted Fourier coefficients. Normalized Wiener--Hopf factors have rational logarithmic derivatives too: decompose the *logarithmic derivative* $\partial_z\log\phi$ into partial fractions at poles inside versus outside the annulus (plus polynomial part at infinity), and integrate each group separately on the annulus to obtain $\log\phi_\pm$ up to normalization constants. Higher poles give exponentials of principal parts; simple poles give power factors. The absence of a net winding removes the net log around the contour. In particular $\exp(t/(z-a))$ at a finite nonzero point cannot be omitted from the semiclassical class.

For clarity we summarize the complete seven-block dictionary for Petrov's resolvent list (5.11), which is defined specifically on the symmetric finite Laurent flows (whereas for general rational logarithmic derivatives the deformation variables are the residue/period coordinates in (3)--(5)). Write $T_\pm=T(\phi_\pm)$, $P_n$ for a prefix (or its inclusion), $Q=(1-K)^{-1}$, $R_m=P_m T_+$ and $C_n=T_- P_n$. The Wiener--Hopf identity gives
$$
T_+ Q T_-=T(\phi/G),\quad
Q C_n=T_+^{-1} T(\phi/G)P_n,\quad
R_m Q=P_m T(\phi/G)T_-^{-1}.
\tag{6}
$$
For the apparently more difficult shifted column $h_a^{(r)}$ put $j=a-r<0$. Its $i$th entry is $\sum_{l\ge0} b_{i+l+1}c_{-j-l-1}$ because $\widetilde c=b$ here. Complete the sum over the full Laurent lattice using $bc=1$ and $i\ne j$. The result is $h_a^{(r)}=-T(b)P_+(c z^j)$. Since $1-K=T(b)T(c)$ and $T(c)^{-1}=T_+^{-1}T_-$, we obtain the boundary formula
$$
R_m Q h_a^{(r)}=-P_m P_+(\phi_+ z^{a-r}).
\tag{7}
$$
Here multiplication by $\phi_-$ cannot move a discarded negative Fourier mode into the nonnegative half. We separate the **full-symbol moments** (entries of $T(\phi/G)$, governed by the finite differential system (5)) from the **one-sided Taylor jets** of $\phi_+^{\pm1}$ and $\phi_-^{\pm1}$ (which obey elementary triangular prefix shift rules under the Laurent flows): rows 1, 2, 3, 4, and 6 below require full-symbol moments together with, where needed, one-sided jets, whereas rows 5 and 7 reduce purely to one-sided data. Thus all seven families close as explicit algebraic combinations of the finite differential system (5) and finite one-sided jets; this does **not** mean that the full-symbol moments themselves can be rationally reconstructed from finitely many one-sided jets alone (for instance, for $\phi=\exp[t(z+z^{-1})]$, every finite one-sided jet is polynomial in $t$, whereas the $(0,0)$ full-symbol moment $\sum_{n\ge0}t^{2n}/(n!)^2$ is entire and nonpolynomial):

| Petrov (5.11) block | Data type | Finite-dimensional realization on symmetric Laurent flows |
|---|---|---|
| $R_m Q C_n$ | Full-symbol moments | Top $m\times n$ Toeplitz rectangle $P_m T(\phi/G) P_n$ by (6). |
| $R_m (S^*)^r Q C_n$ | Full-symbol moments + one-sided jets | Take first $m+r$ rows of $T_+^{-1}T(\phi/G)P_n$, shift back by $r$, apply lower-triangular prefix $P_m T_+$. |
| $R_m Q S^r C_n$ | Full-symbol moments + one-sided jets | Bilinear transpose of $R_n (S^*)^r Q C_m$ (using $Q^T=Q$, $R_n=C_n^T$ on symmetric times). |
| $R_m Q e_a$ | Full-symbol moments + one-sided jets | Apply $P_m T(\phi/G)$ to the finite-support vector $T_-^{-1}e_a$ (indices $0,\ldots,a$). |
| $R_m Q h_a^{(r)}$ | One-sided jets only | Negative prefix $-P_m P_+(\phi_+ z^{a-r})$ by (7). |
| $e_a^T Q C_n$ | Full-symbol moments + one-sided jets | Bilinear transpose of $R_n Q e_a$. |
| $(h_a^{(r)})^T Q C_n$ | One-sided jets only | Bilinear transpose of $R_n Q h_a^{(r)}$. |

This checks the actual shifted blocks, not merely their contribution to a log derivative. If extra nonsymmetric probes of the same shifted column type are desired, use $c_{-j-l-1}$ instead of $b_{l+j+1}$; the same completion applies, with transposition interchanging the two symbols. The $12$ versus $15$ numerical rank observation in the original paper concerns a fixed list with constant coefficients, not (5).

## 5. Normalization of the isomonodromic form

Use the local factorizations $\Psi_k=G_{k,p}\exp T_{k,p}$ in the framed bases just constructed, with singular diagonal parts $T$ including logarithms and nonconstant principal parts, but no constant. At infinity the dressing adds $\Lambda\log z$. Put $c_\infty=\lim_{z\to\infty}(l-T_{0,\infty})$ in a local branch chart. Equivalently $Z=\exp I((\log\phi_-)\partial_z\log\phi_+)$, which gives the stated convergent Fourier normalization including finite rational poles. For ordinary shifted semiclassical Toeplitz determinants, Bertola and Gekhtman [BG, §10.1, (10-14)--(10-20), §11] already relate the determinant to a $2\times2$ JMU tau with an explicit scalar gauge/normalization correction; here we compute the analogous exact scalar normalization directly for our $2N$-dimensional two-tuple oblique moment dressing. In our sign convention
$$
\omega_k=-\sum_p\operatorname{res}_p\operatorname{tr}
   (G_{k,p}^{-1}\partial_zG_{k,p}\,\delta T_{k,p})\,dz
$$
the bare term is diagonal—following structurally the upper-triangular bare-tau reduction of Bertola [Be, §2.1, (2.9)--(2.10)], while fixing our explicit minus-sign convention (note that [Be, (2.4)] uses the opposite plus sign) and deriving the explicit primitive (8) directly—because $Y_0^{-1}Y_0'$ is strictly upper triangular. In particular the following gives $\tau_0$ locally without path integration. For each scalar log entry write
$$
l=c+R_\infty(z)+\sum_{p\ne\infty}\bigl(R_p(z)+\lambda_p\log(z-p)\bigr)
$$
where $R_\infty$ is polynomial with no constant and $R_p$ is a proper principal part. Empty terms are zero. Sum the following expression over diagonal entries in a fixed branch chart to obtain $\log\tau_0$:
$$
-\sum_{p<q}\operatorname{res}_{p} R_q'R_p\,dz
+\sum_{p\ne\infty}\lambda_p\sum_{q\ne p}R_q(p)
+\sum_{p<q<\infty}\lambda_p\lambda_q\log(p-q).
\tag{8}
$$
In the middle sum $q=\infty$ is allowed; infinity is ordered last in the first sum. On any fixed branch chart (or simply connected branch cover), changing the local branch choices shifts $\log\tau_0$ only by a constant, while global continuation around a pure braid loop of marked nonintegral-exponent poles can produce a nontrivial multiplicative monodromy (Section 6). To verify (8), use bilinearity of the bare form. For two rational parts, integration by parts and the sum of residues show that the derivative of the first interaction is $-\operatorname{res}_p R_q'\delta R_p-\operatorname{res}_q R_p'\delta R_q$. For a logarithm at $p$ and a rational part at another point $q$, the first pole contributes $\lambda_p R_q'(p)\delta p$; the other and infinity together contribute $\lambda_p(\delta R_q)(p)$ by residues. At infinity the subtraction of $\lambda_p/z$ from the regular log derivative contributes no residue against a polynomial with zero constant. Terms supported at the same finite point have no regular cross term there and none at infinity. For two logarithms the finite residues give $\lambda_p\lambda_q\delta\log(p-q)$. Single components contribute zero. This proves $d\log\tau_0=\omega_0$ locally, also for higher irregular order.

The change in the residue form can be computed directly (specializing the general Darboux-variation principle of Bertola--Cafasso [BC, Theorems 2.1--2.2] to the single collective shift $P(z)$ without invoking an abstract characteristic matrix). Set $U=M^{-1}$. Direct multiplication gives
$$
P^{-1}P'=\begin{pmatrix}0&0\\U&0\end{pmatrix},\quad
Y_0^{-1}P^{-1}P'Y_0=
\begin{pmatrix}-HU&-HUH\\U&UH\end{pmatrix}.
$$
Denote the diagonal of the latter by $v(z)$. At a finite point it is exactly the change in the diagonal logarithmic derivative of the formal prefactor: diagonal regular gauges do not alter the diagonal of the conjugate. At infinity it is $v-\Lambda/z$ because of $z^{-\Lambda}$ in the regular factor. The term $\Lambda\,\delta T_\infty/z$ has zero residue since $\delta T_\infty$ has no constant or varying log. We may replace $\delta T$ by $\delta l$ at finite points since $v$ is analytic there. At infinity $v=\Lambda/z+O(z^{-2})$ and $\delta l-\delta T=\delta c_\infty+O(1/z)$; restoring the constant changes the result by $-\operatorname{tr}(\Lambda\delta c_\infty)$. Summing the piecewise residues of $v\delta l$ gives its interior minus exterior trace integral. Since $H_{in}-H_{out}=W$, the negative of that integral is
$$
I\!\left(\sum_{ij} U_{ji} W_{ij}(\delta l_i-\delta l_{N+j})\right)
=\operatorname{tr}(M^{-1}\delta M).
$$
Consequently $\omega_1-\omega_0=d\log\det M-\operatorname{tr}(\Lambda\,dc_\infty)$, proving the local identity (1) by Petrov's determinant identity. For the *unweighted* compressed Fredholm determinant the right side of (1) must be divided by $\det\Gamma$. In general neither $\tau_0$ nor the infinity correction can be discarded.

## 6. Scope, examples and limitations

For $\phi=(1-u z)^{-1}(1-v/z)^{-1}$ with $|u|,|v|<1$, $K$ has only $K_{00}=uv$, $G=1$ and $Z=(1-uv)^{-1}$. With $\theta_i=1+d_i/z$, $\xi_j=1+e_j z$, varying $u$ moves $p=1/u$, with $p'=-1/u^2$; $\operatorname{tr}\Lambda\,\partial_u c_\infty=-N/u$. If $H_p^{(k)}=\sum_{q\ne p}\operatorname{tr}(A_p^{(k)}A_q^{(k)})/(p-q)$, the resulting derivative is $p'(H_p^{(1)}-H_p^{(0)})-N/u-v/(1-uv)$. For $\phi=e^{t(z+1/z)}$, $Z=e^{t^2}$. With fixed rational profiles, the change in the two irregular residue terms is $\operatorname{tr} M^{-1}(H_{in}(0)+M_1)$, since the two moving phases of the bottom block are $-t/z$ and $-tz$. These examples involve quite different one-forms.

In general $\phi=e^{P(z)+Q(1/z)}\prod(1-a_rz)^{-\alpha_r}\prod(1-b_s/z)^{-\beta_s}$ has both kinds of terms in (8), with residues fixed but not necessarily integral. Rational logarithmic derivatives even allow additional irregular parts at nonzero poles. No simplicity of zeros of profiles is needed: retain their multiplicities in $l$. At a persistent collision the local principal parts and exponents are added before constructing the connection. Formula (8) is not evaluated by substituting equal positions into a separated-pole logarithm.

**Behavior off $D\ne0$, pure-braid monodromy, and ambient continuation.** Invertibility of $\Gamma$ alone does not guarantee $D\ne0$. On any connected component of a smooth ambient fixed-monodromy stratum that contains at least one solvable point ($D\ne0$), equation (1) extends $\tau_1$ holomorphically across $\{D=0\}$ **locally in each branch chart, or globally as a single-valued holomorphic function on a simply connected branch cover** (while (2) itself ceases to admit any normalized RHP solution at $D=0$ by the Liouville converse of Section 3, so no regular logarithmic derivative is defined there). On a branch chart, the factor multiplying $D$ in $\tau_1=D\,\tau_0\exp[-\operatorname{tr}(\Lambda c_\infty)]$ is a holomorphic unit, so the zero divisor of $\tau_1$ agrees with the effective Cartier divisor of $D$ with multiplicities. Because overlapping branch trivializations differ only by nonzero constants, this effective Cartier zero divisor descends globally to the ambient component. By contrast, the **scalar** function $\tau_1$ itself need not descend to a globally single-valued holomorphic function on a non-simply-connected ambient stratum, even when all poles are labeled: take $N=1$, trivial profiles $\theta=\xi=1$, and $\phi(z)=(1-z/a)^{\alpha}(1-z/b)^{\beta}$ with $\alpha=1/2$, $\beta=1/3$, $|a|,|b|>2$, and the contour near the unit circle. Here $D=\Gamma=G=Z=1$. Holding $b$ fixed and carrying $a$ around a small positive circle about $b$ avoiding $0$ returns the labeled normalized symbol (including its germ on the disk) to itself and yields zero net change in $c_\infty$, whereas the $(a-b)^{\alpha\beta}$ factor in (8) multiplies $\tau_0$—and hence $\tau_1$—by $\exp(2\pi i/6)\ne1$, which no constant rescaling can remove.

Separately, a restricted analytic subfamily can lie *entirely* inside $\{D=0\}$ despite having an invertible Gram chart everywhere: for instance, take $N=1$, $\phi=g/[(1-uz)(1-v/z)]$ with $g\ne0$ free, $(u,v)=(1/3,1/4)$, and $\theta=1+d/z$, $\xi=1+ez$ with $(d,e)=(-27/20,1/2)$. Then $\Gamma=(1+du)(1+ev)+de=-9/160\ne0$, yet $D=g(1+de+du+ev)/(1-uv)\equiv0$ identically in $g$. On this restricted subfamily there is no intrinsic continued nonzero tau or effective Cartier zero divisor; only in the larger ambient family (for example allowing $d$ to vary, where $\partial_d D=g(e+u)/(1-uv)=10g/11\ne0$) is $\{D=0\}$ a genuine effective Cartier divisor, whose restriction as a holomorphic function to the subfamily vanishes identically.

If a parameter varies a nonintegral exponent, the local monodromy eigenvalue $e^{2\pi i\lambda}$ changes. Thus a purported ordinary isomonodromic identity *in that direction* cannot follow from the pointwise hypothesis on $z\partial_z\log\phi$. Even $(1-az)^{-t}$, $0<|a|<1$, demonstrates this for the associated phase connection. This is not a proof of nonexistence of every artificial realization of the same scalar determinant. Our two realizations (the two-circle IIKS operator lift of Section 2 and the constant-jump mixed-moment RHP of Section 3) are identified at the determinant level; we do not identify their Riemann--Hilbert solutions by a rational gauge, prove minimal dimension, or construct a universal coordinate chart through all collisions. The constructions give a local fixed-monodromy interpretation of the proposed closure, not a global assertion on every conceivable parameter family.

## References

- [P] L. Petrov, *A Borodin--Okounkov--Geronimo--Case identity for tilted Toeplitz minors*, [arXiv:2605.24976v1](https://arxiv.org/abs/2605.24976v1), 2026, in particular Theorem 4.4, Proposition 4.6, Definition 5.4, (5.11), Conjecture 5.12, and Remark 5.13.
- [BO] A. Borodin and A. Okounkov, [A Fredholm determinant formula for Toeplitz determinants](https://arxiv.org/abs/math/9907165).
- [IIKS] A. Its, A. Izergin, V. Korepin and N. Slavnov, [Differential equations for quantum correlation functions](https://doi.org/10.1142/S0217979290000504), Int. J. Mod. Phys. B **4** (1990), 1003--1037.
- [JMU] M. Jimbo, T. Miwa and K. Ueno, [Monodromy preserving deformation of linear ordinary differential equations with rational coefficients, I](https://doi.org/10.1016/0167-2789(81)90013-0), Physica D **2** (1981), 306--352.
- [DK] E. Daems and A. Kuijlaars, [Multiple orthogonal polynomials of mixed type and non-intersecting Brownian motions](https://arxiv.org/abs/math/0511470), §3.1, (3.1)--(3.3), and Theorem 3.1.
- [Be] M. Bertola, [Moment determinants as isomonodromic tau functions](https://arxiv.org/abs/0805.0446), especially §2.1 ((2.9)--(2.10)), §2.2, and Theorem 7.1.
- [BG] M. Bertola and M. Gekhtman, [Biorthogonal Laurent polynomials, Toeplitz determinants, minimal Toda orbits and isomonodromic tau functions](https://arxiv.org/abs/nlin/0503050), §10.1 ((10-14)--(10-20)) and §11.
- [BC] M. Bertola and M. Cafasso, [Darboux transformations and random point processes](https://arxiv.org/abs/1401.4752), Definition 2.1 and Theorems 2.1--2.2.
- [Pa] J. Palmer, [Deformation analysis of matrix models](https://arxiv.org/abs/hep-th/9403023), (0.1)--(0.2) and §2.
- [BD] A. Borodin and P. Deift, [Fredholm determinants, Jimbo--Miwa--Ueno tau-functions, and representation theory](https://arxiv.org/abs/math-ph/0111007), §6 and Theorem 6.5.
- [BLL] J. Baik, Y. Liao and Z. Liu, [Periodic KPZ fixed point with general initial conditions](https://arxiv.org/abs/2603.01964v1), Theorem 3.10 ((3.16)--(3.17)) and Proposition 4.3.
- [LT] Z. Liu and T. Tripathi, [A determinant identity for the sum of contour integral matrices](https://arxiv.org/abs/2604.24747v2), v1 Propositions 1.1--1.2, Remark 1.3; v2 Theorem 1.2, Remark 1.4, and §2 (2026).
- [Ti] M. Tierz, *Finite-size corrections and tilted Toeplitz determinants* ([arXiv:2610.29844v1](https://arxiv.org/abs/2610.29844v1), 2026), closing discussion and ref. 52.
- [AMV] M. Adler, P. van Moerbeke and P. Vanhaecke, [Moment matrices and multi-component KP, with applications to random matrix theory](https://arxiv.org/abs/math-ph/0612064), §§2, 5, and Theorem 5.1. A hierarchy tau is not by itself a JMU identification.
