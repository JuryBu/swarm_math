# A Two-Root Trace Obstruction at a Meridional Jordan Collision (Independent All-Rank Second Proof for $\mathrm{SL}_n$, $n \ge 4$)

**Result.** For every integer $m\ne0$ and every $n\ge4$, the **framed** representation scheme of the twist knot $J(2,-2m)$ at the abelian meridional representation specified below is not quadratic. Its tangent cone has dimension $n^2+1$; its quadratic cone has dimension $n^2+2$. The quadratic obstruction is **not** identically zero on the full tangent space. There is nevertheless a specific vector on its zero locus that lifts to order two, never to order three, and is not even the leading direction of a ramified arc. Neither the primary obstruction order nor this secondary obstruction order has a parity split. There is no conclusion here about the intrinsic local ring of the GIT character variety.

| Rank | Framed tangent $Z^1$ | Quadratic cone $Q$ | Tangent cone $C$ | Normalized two-root discrepancy |
|---:|---:|---:|---:|---:|
| 4 | 19 | 18 | 17 | 2 |
| 5 | 28 | 27 | 26 | $-1$ |
| 6 | 39 | 38 | 37 | 1 |
| 7 | 52 | 51 | 50 | $-1$ |

The proof uses a **single shared characteristic polynomial** of the meridian and a necessary two-root divisibility condition. The obstruction is its divided difference. It does not come from copying a list of coefficients of the knot relator, and provides a conceptually independent all-rank derivation of the $n=4$ non-quadraticity $\dim TC_{\rho_0} = 17 < 18 = \dim TQ_{\rho_0}$ alongside the matrix-jet proof in `paper.md`. The independent exact word evaluation in `verify_dir732_second_proof_sln.py` is a check on the proof, not the all-rank argument.

## 1. Conventions, trace coordinates, and the Fox operator

Put $k=n-2$. The presentation used throughout is
$$
 \Gamma_m=\langle a,b\mid w^{-m}a=bw^{-m}\rangle,\qquad w=ba^{-1}b^{-1}a .
$$
For the sign convention, see [A. T. Tran, §3, presentation for $J(k,2n)$](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/fibering-of-double-twist-knots-via-the-adjoint-hyperbolic-torsion-polynomial/76C49A86F5A9181845B8B45BFB501908). The two-meridian cyclic Alexander polynomial, up to units, is $\Delta_m(x)=m(x-1)^2-x$; it also follows from the scalar Fox computation below. In particular these twists include infinitely many distinct Alexander polynomials.

Let $\lambda_+,\lambda_-$ be the roots of $\Delta_m$. They are reciprocal, distinct and different from $1,-1$: the discriminant is $4m+1\ne0$. Set $U=U_+\oplus U_-$ (two lines) and $W=\mathbb C^k$. The base value of **both** meridians is
$$
 A_*={\rm diag}(\lambda_+,\lambda_-,I+N_k),\qquad (N_k)_{i,i+1}=1 .
$$
The outer two-by-two block has a rational form: over $\mathbb C$ it is conjugate to the companion with trace $2+1/m$, determinant 1; a regular unipotent $\exp N_k$ is likewise conjugate to $I+N_k$. We work with the framed scheme $R={\rm Hom}(\Gamma_m,{\rm SL}_n)$, not modulo conjugation. An order-$j$ lift is over $\mathbb C[t]/(t^{j+1})$.

Take coordinates $A=\rho(a)$, $I+X=\rho(b)A^{-1}$, $T={\rm Ad}(A)$. The one relation becomes
$$
 I+X=H T(H)^{-1},\qquad H=[(I+X)(I+T^{-1}X)^{-1}]^{-m}.
$$
This equation forces $\det(I+X)=1$, so one may solve for $X$ in all matrices, imposing only $\det A=1$ separately. The right side minus left has linear part in $X$
$$
 L_A X=\big[m(T+T^{-1}-2)-1\big]X .
$$
Every remaining term is a sum of products of length at least two in conjugates $T^jX$. This structural fact, not their coefficients, is what will matter.

In a complete local base the three relatively prime residual factors of $\det(yI-A)$ give a unique Hensel factorization and invariant summands. Choosing bases reducing to the prescribed ones makes $A={\rm diag}(A_+,A_-,B)$; the conjugating directions $B^1 = \operatorname{im} d^0$ are smooth coordinates and are included (not discarded) in framed dimension counts. The two scalars $A_i$ and the coefficients of
$$
 P(z)=\det((1+z)I-B)=z^k+\sum_{j=0}^{k-1}p_j z^j
$$
are formal meridian class functions. Explicitly $\mathbb C[{\rm SL}_n]^{\rm SL_n}\longrightarrow\widehat{\mathcal O}_{R,A_*}$ sends the power-sum traces to $\operatorname{tr}(A^j)$; Newton identities give the characteristic polynomial, and the labeled local factors give $P$. Alternatively $p_j$ follow from $\operatorname{tr}((B-I)^d)$. These trace identities are at the **classical** parameter; the framed arrow equations below are covariants, not trace generators of the knot's GIT local ring.

Writing $q_i=A_i/\lambda_i$, on an upper row $r_i:W\to U_i$ the Fox operator is right multiplication by
$$
 m(A_i B)^{-1}(B-q_i I)(B-\lambda_i^2q_i I).
$$
On a reverse column it is left multiplication by the same polynomial/rational function of $B$. All factors except $B-q_iI$ are units near the base. The scalar value of the removed factor at $B=I,q_i=1$ is $u_i=m(\lambda_i^{-1}-\lambda_i)\ne0$. On the even blocks $D={\rm End}(U)\oplus {\rm End}(W)$ the operator is invertible: its only possible arguments on the diagonal/generalized diagonal are $1,\lambda_+^2,\lambda_-^2$, and $L(1)=-1, L(\lambda_i^2)=3+1/m\ne0$. Thus the four arrow summands each have kernel and cokernel of dimension one. The row kernel is spanned by $e_k^t$, column kernel by $e_1$; cokernel functionals are first row-entry or last column-entry respectively. In particular $\dim Z^1 = n^2 + 3$ (with $\dim B^1 = n^2 - n$ and $\dim H^1 = n + 3$, noting that $B^1 = \operatorname{im} d^0$ is retained in the framed scheme).

## 2. The full quadratic cone

All four first-order $X$-coordinates are arrows; denote their coefficients $v_+,v_-,w_+,w_-$. Products of two arrows are even. Their quadratic contributions can always be solved away in the even blocks by invertibility, including all pairings between opposite orientations. There is no unexamined quadratic arrow-to-arrow relay.

For arbitrary first meridian velocity let $s=dp_0$. In a basis at the base this is $-dB_{k1}$: expand $\det(-N-dB)$ in degree one. Every $s$ occurs inside $\det A=1$ (an outer scalar may compensate the determinant). For an upper arrow the obstruction to solving $r_i(B-q_i I)=0$ to second order, projected to its cokernel, is $v_i dB_{k1}$. The $dq_i$ term disappears since $k\ge2$. Likewise for the reverse arrow it is $w_i dB_{k1}$; restoring the units multiplies each by $u_i$. Any pure $A$ perturbation integrates with $X=0$. Thus in normalized cokernel coordinates the entire quadratic map, up to a common sign convention, is
$$
 \Phi_2=s(v_+,v_-,w_+,w_-).
$$
In particular $Q=\{s=0\}\cup\{v_+=v_-=w_+=w_-=0\}$, of component dimensions $n^2+2,n^2-1$. This is the cone of vectors admitting a second-order lift; it is not just the restriction of equations to an imposed peripheral stratum. Equivalently one eliminates $\operatorname{im} d^1$ (the image of the linear Fox map in the relator target) by formal implicit functions; the four projected quadrics are the degree-two part of the resulting minimal equations. The full primary order is exactly two, for all ranks here. Global $\Phi_2\equiv0$ at this base would be false.

## 3. A two-root divided difference survives all choices of lift

First pick both outgoing arrows with coefficient 1 and both reverse arrows 0. Take meridian velocities $q_+=1+t, q_-=1$ to first order. Use a companion basis for $B-I$, with superdiagonal 1 and last row $(-p_0,-p_1,\ldots,-p_{k-1})$. Prescribe the illustrative meridian curve
$$
 p_0=0,\quad p_1=(-1)^k t/(1+t),\quad p_j=0\quad (2\le j<k).
$$
This meets the determinant equation identically because $\det B=(-1)^kP(-1)=(1+t)^{-1}$. It fixes only the **first** velocity for the obstruction proof.

Here is an explicit second-order lift. For $z_i=q_i-1$, form the polynomial row $h(z)$ with $h_k=1, h_{j}=z h_{j+1}+p_j$ for $j=k-1,\ldots,1$ (entries numbered from 1). Direct column multiplication gives
$$
 h(z)(B-(1+z)I)=(-P(z),0,\ldots,0).
$$
Use $r_i=t h(z_i)$ as the two rows of $X$, with all other entries zero. All products of two conjugates of this $X$ vanish. The exact relation therefore reduces to $L_A X=0$; it holds modulo $t^3$ since $P(z_i)=O(t^2)$. This is existence of a two-jet, not an assumption about the orientation or basis of a possible next lift.

**Why even ramification cannot restore this direction.** Suppose that an actual arc had this tangent-cone direction. After reparametrizing the leading coefficient, for some integer $e\ge1$ it has the specified velocity at $t^e$. Write $O(t^h)$ for entrywise order at least $h$. Block-normalize $A$ as in §1; for this direction its leading velocity is already block diagonal. Conjugation reducing to identity leaves the leading $X$-arrows unchanged. Relative to $U\oplus W$, the upper part of $X$ is $O(t^e)$, reverse is $O(t^{e+1})$. The even part is **necessarily** $O(t^{2e+1})$: in the even-projected equation the invertible linear term cannot be canceled before that order. Any nonlinear even product either contains an even factor and another positive-order factor, or uses at least one upper and one reverse arrow. This argument also covers both off-diagonal entries within ${\rm End}(U)$.

Consequently the nonlinear upper projection is $O(t^{3e+1})$: a product contains an upper and an even factor, or, without even factors, at least two uppers and one reverse. Conjugation by $A$ keeps the blocks and orders. It follows, for **both** rows, that
$$
 r_i(B-q_i I)=O(t^{3e+1}),\qquad P(q_i-1)=O(t^{2e+1}).
$$
The second implication multiplies by the adjugate, then uses that the last row-entry is $t^e$ times a unit. Neither division by a nonunit matrix nor diagonalization of the $k$-fold collision is involved. The identical argument over $\mathbb C[t]/t^4$ with $e=1$ applies to arbitrary putative third-order lifts.

Set $q_i-1=a_i t^e+O(t^{e+1})$ and $p_1=c t^e+O(t^{e+1})$, with $a_+=1,a_-=0,c=(-1)^k$. All other $p_j$ start at order $e$ or higher. Subtracting the two evaluations **cancels the entire unknown series $p_0$**. The coefficient at $t^{2e}$ of $P(q_+-1)-P(q_--1)$ is
$$
 (a_+-a_-)\big[c+{\bf1}_{k=2}(a_++a_-)\big]
 =(-1)^k+{\bf1}_{k=2}\ne0.
$$
Indeed every other $p_j z^j$ for $j\ge2$ has order at least $3e$; the leading monomial $z^k$ contributes only at $k=2$. This contradicts the two necessary evaluations above. Choosing the opposite root labeling merely changes coordinates. In particular the apparent sign alternation is not a parity dichotomy of orders.

**A control that actually integrates.** With only the minus arrow take $p_0=0$ as above: $P(0)=0$ identically. With only the plus arrow keep the same first meridian velocity and use
$$
 p_0=-\frac{t^k+(-1)^k t^2/(1+t)}{1+t},\qquad p_1=p_0+(-1)^k t/(1+t).
$$
Then $\det A=1$ and $P(t)=0$ identically. The companion-row construction gives an actual one-arrow representation in either case. Only the incompatibility of *both* roots forces the obstruction.

**Massey interpretation.** On this vector the primary cup obstruction is zero. The third-order Kuranishi value of a two-jet in the relator target is defined modulo the image of the polarized quadratic obstruction against arbitrary secondary tangent corrections and modulo $\operatorname{im} d^1$ already eliminated in the relator target (separately, the conjugation coboundaries $B^1 = \operatorname{im} d^0$ are included in the framed tangent space $Z^1$ and preserved in the framed dimension count). By §2, at this vector that polarized image in the two normalized upper coordinates is the diagonal line: the same second-order $p_0$ in both entries. The difference annihilates the entire image and evaluates to the displayed nonzero discrepancy, up to the common sign. Hence zero is not in the third-order obstruction set. We have not identified an arbitrary chosen minimal model's $\ell_3$ with an intrinsic global polynomial. The trace divided difference gives its required nonzero projection and settles its indeterminacy here. A single rigid two-jet failure would prove none of these claims.

**Upper bound.** Over $\mathbb C$ every nonzero direction in the support of the algebraic tangent cone is realized to leading order by a possibly ramified formal arc. For example, take the closure of the rescaling family giving the deformation to the tangent cone, cut a curve through the specified special point meeting the nonzero-parameter locus, and normalize; the parameter has positive order $e$. The preceding order argument excludes a point of the irreducible hyperplane $\{s=0\}$ from that closed support. Since the other component of $Q$ has dimension $n^2-1$, this proves $\dim C\le n^2+1$. This stronger step cannot be replaced by merely excluding a smooth unramified arc.

## 4. A matching family through the Jordan collision

For a simple Alexander root, the abelian diagonal ${\rm SL}_2$ representation with meridian eigenvalue ratio that root lies in the closure of an irreducible-character curve. This is the local simple-root theorem: [Heusener–Porti, AGT 5 (2005), Theorems 1.2 and 1.3 and the lift discussion following 1.3](https://msp.org/agt/2005/5-3/agt-v5-n3-p05-s.pdf). Here $H_1=\mathbb Z$, so the chosen diagonal character and nearby representations lift. This rank-two input, not a skein theorem or a computation of some sample local dimensions, is used for the lower bound.

Take the two normalized rank-two families for $\lambda_+,\lambda_-$, twist each by a scalar meridional character, and add $k-2$ one-dimensional meridional characters. There are $n-2$ scalar parameters subject to one determinant equation, and two independent irreducible-character parameters. At a generic point the constituents are pairwise inequivalent; their isomorphism types and the twists are recoverable from the direct sum up to permutation and the finitely many square-root choices for determinants. Thus the character parameters have dimension $n-1$. The stabilizer in ${\rm SL}_n$ has dimension $n-3$ by Schur's lemma, so the orbit has dimension $n^2-n+2$. The resulting framed locus has dimension $n^2+1$. When $n=4$ the scalar determinant torus can have two components; each has the counted dimension, and one uses the component containing the chosen collision.

It remains to show this locus really accumulates at **one Jordan block**, not just at its semisimplification. Choose distinct $b_1,\ldots,b_k\to1$ obeying $b_1^2 b_2^2\prod_{j\ge3}b_j=1$. For instance take $b_j=u^{d_j}$ with distinct integer exponents in the rational hyperplane $2d_1+2d_2+\sum_{j\ge3}d_j=0$, and $u\to1$. Such vectors exist: no pair-equality hyperplane contains this hyperplane; for $k=2$, take $d_1=-d_2\ne0$. At each generic $u$ the meridian eigenvalues can be arranged in pairs
$$
 (\lambda_+ b_1,b_1),\qquad(\lambda_- b_2,b_2),\qquad b_3,\ldots,b_k .
$$
These abelian representations are in the closure just constructed by the rank-two theorem and independent twisting. Conjugate their $k$ central eigenlines into companion form $I+{\rm Comp}(\prod_j(z-(b_j-1)))$; leave the two outer eigenlines fixed. For $u\ne1$ this is still in the same conjugation-stable closure, while at $u=1$ the companion becomes $I+N_k$. The closure is algebraic (one may take an irreducible component of the parameter torus containing this family). Its local dimension at the limit gives $\dim R\ge n^2+1$. The dimension of a local ring equals that of its associated graded ring. Together with §3 this proves the exact dimensions in the table and the all-rank formulas. A germ isomorphic to its homogeneous quadratic model would have equal cone dimensions, so the gap certifies non-quadraticity.

## 5. Prior-art positioning and limits

* **Ben Abdelghani (2010) and Ben Abdelghani–Heusener (2024–2026).** The phenomenon of a cubic obstruction in knot-group representation varieties is not itself new. [L. Ben Abdelghani, *Algebr. Geom. Topol.* 10 (2010), Thm. 1.1](https://msp.org/agt/2010/10-1/agt-v10-n1-p13-p.pdf) studies strict tangent-cone versus quadratic-cone containment and higher obstructions at a diagonal $\mathrm{SL}_2$ basepoint under multiple cyclic Alexander torsion (multiplicity $r \ge 2$). In higher rank, [L. Ben Abdelghani and M. Heusener, *Tunisian J. Math.* 8 (2026), No. 1, 1–40 / `arXiv:2404.09548v3`, Thms. 1.1–1.2](https://arxiv.org/abs/2404.09548) determine the quadratic and tangent cones of $R(\Gamma_K, \mathrm{SL}_n(\mathbb{C}))$ at a **regular diagonal** basepoint with pairwise distinct spectrum under an adjacent simple-root ratio hypothesis, where the primary quadratic obstruction suffices ($TC = TQ$). Here the basepoint is non-semisimple with a single defective central Jordan block $I+N_{n-2}$ colliding with two simple Alexander-root eigenlines; consequently neither the diagonal $\mathrm{SL}_2$ multiple-root theorem nor the regular-diagonal $\mathrm{SL}_n$ quadraticity theorem implies or refutes the present all-rank gap $\dim TC = n^2+1 < n^2+2 = \dim TQ$.
* **Relation to `paper.md` ($n=4$ matrix-jet proof).** At $n=4$, `paper.md` establishes $\dim TC_{\rho_0} = 17 < 18 = \dim TQ_{\rho_0}$ via explicit off-chart $I_2$-syzygies and Hensel-lifted $S(\mathrm{GL}_2 \times \mathrm{GL}_2)$ Riley–Jordan collisions (certified in Lean 4 at the 4-jet level by `F02TwistInfiniteLean4.tar.gz`). The present companion proof replaces explicit relator-row extraction by the divided difference of a single meridian characteristic polynomial and extends the exact cone-dimension gap uniformly to all ranks $n \ge 4$. Conjugacy, reversal of the twist indexing, and permutation of the two reciprocal roots do not change the framed conclusions.
* **Limitations & non-extensions.** Peripheral restrictions or preserved bilinear forms can forbid the $s$-direction or a coupling; here no such restriction is imposed. The proof does not extend verbatim to a repeated outer eigenvalue, to multiple central Jordan blocks, or to $\mathrm{Sp}/\mathrm{SO}$ targets without separately establishing all four kernel/cokernel directions and missing even resonances.
* **Closed-surface quantized algebras.** [Jun Peng, `arXiv:2612.37464v1`, §1.1, Theorems A–C](https://arxiv.org/html/2612.37464v1) concerns quantized character algebras of closed surfaces of genus at least two and generic root-of-unity localizations; our only link here is the ordinary classical meridian trace algebra, with no invocation of quantized flatness or skein isomorphisms.
* **GIT quotient.** The GIT quotient identifies this abelian Jordan point with its diagonal semisimplification, and on the upper-triangular test family traces of words ignore the upper arrows. We used arrow covariants to impose simultaneous conditions on trace coefficients; this does not transfer the cone gap or obstruction order to the quotient's intrinsic maximal-ideal filtration.

## 6. Exact reproduction

Place `verify_dir732_second_proof_sln.py` and `dir732_second_proof_witness.json` together and run:

```sh
python3 -B -S verify_dir732_second_proof_sln.py
python3 -B -S -O verify_dir732_second_proof_sln.py
python3 -B -S verify_dir732_second_proof_sln.py extra
```

The third invocation returns `2` and prints only `CLI_USAGE\n` to stderr. Sparse rational matrix entries in `dir732_second_proof_witness.json` give $A_*, [t]A, [t]X$ at $m=2$ (roots $2, 1/2$); $B$ denotes the central block of $A$, while the second meridian is $(I+X)A$. The verifier enforces a strict integer-only JSON boundary parser (`parse_float`, `parse_constant`, duplicate-key rejection, and `type(v) is int` checks defeating silent IEEE-754 rounding and boolean coercion), tests $m=6$ (roots $3/2, 2/3$) plus an exact $m=-1$ trefoil positive-exponent companion check over $\mathbb{Q}[L]/(L^2-L+1)$, evaluates the original group word over exact truncated rational matrices (including perturbations of the common second-order constant, nonzero reverse arrows at order two, and a separate nonzero quadratic probe), performs rational elimination on the full Fox map on all $n^2$ matrix units for ranks $4 \le n \le 7$, checks Newton traces, and runs `22/22` physical source mutations plus `3/3` tampered JSON negative controls in isolated child interpreters inheriting optimization flags (`0` environment flags, `0` floats, `0` `ast.Div`, `0` `assert`).

**Verified runtimes.** Independently verified on both Linux (CPython 3.12.16 and 3.13.5) and native Windows (CPython 3.12 and 3.9) in `-B -S` and `-B -S -O` modes: all runs exit `0`, empty stderr, byte-identical `341`-byte LF stdout (SHA-256 `d1374d64c2e5cd14563050bb0de1f9aec0b24af2f1e6fd8146f9d8cc529c5d78`), with `22/22` physical source mutations and `3/3` tampered JSON negative controls rejected per run; extra-argument invocations exit `2` with empty stdout and `10`-byte stderr `CLI_USAGE\n` (SHA-256 `8ead3432b06f1fb1dfe43dbf9c7ac1d7b48bbdb466961541c0df2f8b1d77c7df`).

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `verify_dir732_second_proof_sln.py` | 17,485 | `ca59eb7a514f068f39ad4148b82fb0ab3c6c44a1834aba1db292aca681ad6b74` |
| `dir732_second_proof_witness.json` | 4,572 | `d68eb7cf95a4bf098bac8de6f731c580ea3dfacaf6200d539319e8fd9714530b` |
| Successful stdout (`-B -S` & `-B -S -O`) | 341 | `d1374d64c2e5cd14563050bb0de1f9aec0b24af2f1e6fd8146f9d8cc529c5d78` |
| Extra-argument stderr (`CLI_USAGE\n`) | 10 | `8ead3432b06f1fb1dfe43dbf9c7ac1d7b48bbdb466961541c0df2f8b1d77c7df` |
