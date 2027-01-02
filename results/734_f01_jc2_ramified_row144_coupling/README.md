# The First Odd Omitted Row in the Ramified Zero-Block Coefficient System

**Summary.** We resolve the exact boundary of the dyadic obstruction for the extremal ramified half-integer residual layer ($c=-1$, $d=2q+1$, $v(P_d)=-5$, $v(X_q)=-7/2$) of the zero-low-block polynomial coefficient system $E_n = [t^n]\{3(W^2-W-t)-2P(1+(1+\Theta)P)\}$. First, we disprove the claim that the first omitted row $E_{2q+2}$ is universally obstructed: at $q=71$ over the minimal ramified quadratic extension $\mathbf{Q}(\sqrt{6})$ ($e=2$), we exhibit an exact rational witness satisfying $E_0=\cdots=E_{144}=0$, the terminal row $E_{286}=0$, all four Newton-face constraints, and both leading-square initial projections, with first nonzero original row at $n=145=2q+3$. Second, we prove a universal valuation theorem: for every odd $q>3$ and over **every** characteristic-zero dyadically valued field $K$ (without assuming discreteness, completeness, algebraic closure, or fixed residue field, and without assuming $E_{2q+2}=0$ or the terminal row), the original polynomial residual at the first odd omitted row satisfies **$v(E_{2q+3})=-4$** exactly. This unconditionally closes the specified extremal coefficient/face layer; it does not claim an exclusion of all branches of the two-dimensional Jacobian conjecture.

## 1. Coefficient System, Bridge to Valqui–Guccione–Guccione (2013/2014), and Exact Hypotheses

Let $K$ be a characteristic-zero dyadically valued field normalized by $v(2)=1$, $v(0)=+\infty$, and write $g(F)=\min_j v(F_j)$ for the minimum coefficient valuation of a polynomial $F\in K[t]$. Let $\Theta=t\,d/dt$, $d=2q+1$, and $q>3$ odd. Consider the polynomial residual rows
\[
  E_n = [t^n]\{3(W^2 - W - t) - 2 P D\}, \qquad D = 1 + (1 + \Theta) P,
\]
for polynomials $P, W \in K[t]$ of degree at most $d$.

**Relation to the Valqui–Guccione–Guccione (2013/2014) dicritical system.** In the dicritical reduction of Christian Valqui, Jorge Alberto Guccione, and Juan José Guccione (*arXiv:1310.8249v3*, §3.4, $\mu_1=\mu_3=0$, with $S=q_1^2/4+\mu_2 y/6$ and $\mu_0\mu_2\neq 0$), setting $a=-\mu_2$, $t=-\mu_0 y/a^2$, $P=A/(ay)$, $T=q_1^2/(4ay)$, and $W=T-P$ (so $y\partial_y=t\partial_t$) converts the differential relation for $3(A-S)^2$ (after dividing by $a^2y^2$) into the single polynomial relation $3(W^2-W-t)=2P(1+P+\Theta P)$, while the auxiliary square condition becomes $4tT=(\mu_0/\mu_2^3)q_1^2$ (absorbing the scalar $\mu_0/\mu_2^3$ into $Q_1$ may require adjoining its square root, whereas the relaxed single residual $E_n=0$ requires no field extension). In this paper we **relax** the auxiliary square constraint and work directly on the single polynomial residual system $E_n=0$ under the stated face inequalities. Consequently, our universal obstruction in Section 3 excludes the extremal layer already in this wider relaxed system (and hence a fortiori under the full square constraint), whereas the $q=71$ witness in Section 4 demonstrates the sharpness of the row-$2q+2$ vs. row-$2q+3$ boundary for the relaxed coefficient/face constraints rather than constructing a global square or Keller map.

On the zero-low-block branch $T=P+W\equiv 0\pmod{t^q}$ with constant branch $c=-1$ ($P_0=-1, W_0=1$), assume the prefix $E_0=\cdots=E_d=0$. The exact hypotheses required for the universal obstruction (for odd $q>3$) are:
\[
  v(P_d)=-5,\quad v(P_j)>-5\ (j<d),\quad g(D)\ge -2,\quad
  g(P_{\mathrm{even}})\ge -1,\quad v(X_q)=-7/2,
\]
where $X = P - A$ denotes the formal displacement from the unique integral zero-block base series $A\in \mathbf{Z}_{(2)}[[t]]$ defined by $A_0=-1$ and $(1-\Theta)A^2 + A - 3t = 0$, i.e.,
\[
  (2n-1)A_n = (n-1)\sum_{i=1}^{n-1} A_i A_{n-i} + 3[n=1] \qquad (n\ge 1),
\]
with $(A_0,A_1,A_2,A_3)=(-1,3,3,36/5)$. Because $A$ is $2$-integral, $v(X_q)=v(P_q)=-7/2$ is independent of the choice of integral base lift. Note that we do **not** assume $E_{2q+2}=0$, the terminal equation $E_{2d}=0$, or $g(W)\ge -3$ for the main theorem ($q>3$).

*Small-degree remark ($q=1,3$).* At $q=1$ the derivative condition $g(D)\ge -2$ fails immediately. At $q=3$ the cubic jet terms begin at $3q=9=2q+3$, so the $q>3$ quadratic-jet proof does not directly apply; however, **if the depth budget $g(W)\ge -3$ is additionally retained**, row $2q=6<3q$ already produces an isolated diagonal center of valuation $1+v_2(4)-7=-4$ while every linear term has valuation $>-3$, yielding an immediate contradiction.

## 2. Exact Quadratic Transfer Jet and Original-Row Carry

Set $P=A+X$ as a formal series with $X_{<q}=0$ and $X_j=-A_j$ for all $j>d$ (truncation of $P$ at degree $d$ is mandatory; setting $X_{>d}=0$ yields wrong high rows). Put $H=(-2A-1)^{-1}\in 1+2t\mathbf{Z}_{(2)}[[t]]$ with $(H_1,H_2,H_3)=(6,42,1512/5)$, and let $\widehat{W}\in 1+tK[[t]]$ be the unique formal solution of $3(\widehat{W}^2-\widehat{W}-t)=2PD$ (determined purely by coefficient recursion with leading multiplier $3$). Writing $h_n=[t^n]\widehat{W}$, for every $n<3q$ we have the exact quadratic jet
\[
  h_n = -A_n + \sum_{j\le n} L_{j,n-j} X_j + \sum_{i+j\le n} B_{ij,n-i-j} X_i X_j \qquad (i,j\ge q),
\]
where the quadratic sum is ordered and
\[
  L_j = \tfrac{2}{3} H\bigl(1+(j+2+\Theta)A\bigr), \qquad
  B_{ij} = \tfrac{2}{3}(j+1)H - H L_i L_j.
\]
Since the prefix forces $W=\mathrm{trunc}_d(\widehat{W})$, subtracting the truncated and formal quadratic identities yields the exact original residuals (including the carry from $h_{d+1}$):
\[
  E_{d+1} = -3 h_{d+1}, \qquad
  E_{d+2} = -3\bigl(h_{d+2} + 2 W_1 h_{d+1}\bigr), \qquad W_1=-3.
\]

### Coefficient Valuation Table

Write $B^*_{ij}=B_{ii}$ if $i=j$ and $B^*_{ij}=B_{ij}+B_{ji}$ if $i<j$. In general $v(L_{j,k})\ge 1$, and when $j,k$ are both odd, modulo $2$ the only potential contribution $(j+2+k)A_k$ to $\tfrac{3}{2}L_{j,k}$ vanishes, forcing $v(L_{j,k})\ge 2$. Direct expansion gives
\[
  L_{j,0} = -\frac{2(j+1)}{3}, \qquad
  L_{j,1} = 2(1-j), \qquad
  L_{j,2} = 2(8-7j),
\]
so in particular $v(L_{d,2})=1$ for every odd $d=2q+1$.

Set $m=v_2(q+1)$. Under the extremal hypotheses, $v(D_q)=m-7/2\ge -2$ (and independently $v(D_d)=v_2(2q+2)-5=m-4\ge -2$) forces $m\ge 2$, hence $q\equiv 3\pmod{4}$, $v_2(q+3)=1$, and $v(X_{q+2})\ge -3$ via $D_{q+2}=(q+3)P_{q+2}$. Writing indices relative to $q$, every ordered-merged quadratic coefficient $v([t^k]B^*_{q+i,q+j})$ satisfies:

| Row | $(i,j;k)$ lower bounds for $v([t^k]B^*_{q+i,q+j})$ ($m\ge 2$) |
|---|---|
| $2q+2$ | $(0,0;2):\ge 4$; $(0,1;1):\ge 2$; $(0,2;0):=2$ (exact); $(1,1;0):\ge 1$ |
| $2q+3$ | $(0,0;3):\ge 4$; $(0,1;2):\ge 2$; $(0,2;1):\ge 3$; $(0,3;0):\ge 1$; $(1,1;1):\ge 2$; $(1,2;0):\ge 1$ |

For mixed pairs $B^*_{q+i,q+j}=\tfrac{2}{3}(2q+i+j+2)H - 2HL_{q+i}L_{q+j}$, the second term has valuation $\ge 3$. For $(0,0)$, $v(L_{q,0})=1+m\ge 3$, $v(L_{q,1})=2$, $v(L_{q,2})=1$, so in $[t^2]HL_q^2$ the unique minimum term $L_{q,1}^2$ has valuation $4$, and in $[t^3]HL_q^2$ the unique minimum term $2L_{q,1}L_{q,2}$ has valuation $4$; meanwhile $v(\tfrac{2}{3}(q+1)H_k)\ge m+2$, making both diagonal entries exact ($=4$) whenever $m\ge 3$ (and at $k=3$ even for $m=2$ since $v(H_3)=3$).

## 3. Universal Obstruction Theorem at Row $2q+3$

**Theorem 1 (Universal valuation $-4$ at $E_{2q+3}$).** *Let $K$ be any characteristic-zero dyadically valued field and $q>3$ odd. Under the hypotheses of Section 1, the original polynomial residual satisfies $v(E_{2q+3})=-4$ identically, regardless of whether $E_{2q+2}=0$ or $E_{2d}=0$.*

*Proof.* Since $q>3$, $2q+3 < 3q$, so the exact quadratic jet applies at both $d+1=2q+2$ and $d+2=2q+3$. At $n=d+2$, the linear term $j=d$ contributes $L_{d,2}X_d$ of exact valuation $1+(-5)=-4$. Every other linear term has valuation strictly greater than $-4$ by singleton minimality $v(P_j)>-5$ ($j<d$), $v(L_{j,k})\ge 1$, and integrality of $A$. Using $u=v(X_q)=-7/2$, $s=v(X_{q+1})\ge -1$, $y=v(X_{q+2})\ge -3$, and $z=v(X_{q+3})\ge -1$, the six quadratic contributions in row $2q+3$ have valuations bounded below respectively by
\[
  -3,\quad -5/2,\quad -7/2,\quad -7/2,\quad 0,\quad -3,
\]
all strictly exceeding $-4$; the base term $-A_{d+2}$ is integral. Hence $v(h_{d+2})=-4$.

At $n=d+1$, even indices $j$ satisfy $v(X_j)\ge -1$ ($v(L_{j,k})\ge 1$), while odd indices $j$ have odd shift $d+1-j$ and hence $v(L_{j,k})\ge 2$ with $v(X_j)\ge -5$, so every linear term is $\ge -3$. The four quadratic contributions in row $2q+2$ are bounded below by $-3,-5/2,-9/2,-1$, yielding $v(h_{d+1})\ge -9/2$. Therefore the carry $2W_1 h_{d+1}$ has valuation at least $1 + (-9/2) = -7/2 > -4$. Consequently $v(E_{d+2}) = v(-3(h_{d+2}+2W_1 h_{d+1})) = -4$. $\square$

## 4. Exact Sharpness Witness at $q=71$ Over $\mathbf{Q}(\sqrt{6})$

Work in $K=\mathbf{Q}(\rho)/(\rho^2-6)$ with the unique dyadic extension valuation $v(\rho)=1/2$ ($x^2-6$ is $2$-Eisenstein, so $[K:\mathbf{Q}]=2$ and at the unique dyadic place $v$ the completion satisfies $[K_v:\mathbf{Q}_2]=2$ with ramification index $e=2$, both minimal since $v(X_{71})=-7/2$). For $q=71, d=143$, initialize
\[
  X_{71}=\rho/16,\quad X_{72}=1+\rho/2,\quad
  X_{139}=1/16,\quad X_{140}=1/2,\quad X_{141}=1/8,
\]
with all other $X_j$ ($j<d, j\ne 73$) zero. Enforce the terminal branch $W_d = \lambda P_d$ with $\lambda=4\rho$ ($\lambda^2 = 96 = 2(d+1)/3$, which is exact $E_{286}=0$) by solving
\[
  X_d = (\lambda A_d - w^0_d)/(L_{d,0}-\lambda),
\]
where $w^0_d$ is the jet value at $X_d=0$. Because $71+73>143$ and $2\cdot 73>144$, the map $G(\xi)=h_{144}(X_{73}=\xi)$ is strictly affine in $\xi$. Comparing the unrepaired witness $\xi=0$ against the repaired witness $\xi_*=-G(0)/(G(1)-G(0))$ (with $v(\xi_*)=-1$) by full direct convolution of all 287 original rows $E_0,\dots,E_{286}$ yields:

| Quantity | Unrepaired ($\xi=0$) | Repaired ($\xi=\xi_*$) |
|---|---:|---:|
| $v(G(0)),\ v(G(1)-G(0))$ | $-5/2,\ -3/2$ | same affine law |
| $v(X_{73})$ | $+\infty$ | $-1$ |
| $v(P_{143}),\ v(W_{143}),\ v(D_{143})$ | $-5,\ -5/2,\ -1$ | same |
| First nonzero original row & valuation | $E_{144},\ -5/2$ | **$E_{145},\ -4$** |
| Terminal row $E_{286}$ | $0$ (exact) | $0$ (exact) |

Both witnesses preserve all four exact minimal faces ($P:\{143\}@-5$, $P_{\mathrm{even}}:\{140\}@-1$, $D:\{139,141\}@-2$, $W:\{141,142\}@-3$) and both leading initial projections ($v(E_n)>-6$ for all $n$ and $v(E_n)>-5$ for all odd $n$). Thus row $2q+2$ is **not** universally obstructed, and row $2q+3$ is the true first universal barrier.

## 5. Non-Extremal Even Face Classification ($u=v(X_q)$, $a=g(P_{\mathrm{even}})\ge -1$)

Retain $v(P_d)=-5$ (singleton), $g(D)\ge -2$, $g(W)\ge -3$, $c=-1$, and $a=g(P_{\mathrm{even}})\ge -1$. Note first two immediate low-row exclusions before entering the high rows:
1. **$m=1$ is immediately empty** under $v(P_d)=-5$ and $g(D)\ge -2$ alone, because $v(D_d)=v_2(2q+2)-5=m-4\ge -2$ unconditionally forces $m\ge 2$.
2. **$u < -4$ is immediately empty under $g(W)\ge -3$** already at the low row $n=q+2<2q$: since $h_{q+2} \equiv L_{q,2}X_q + L_{q+1,1}X_{q+1} + L_{q+2,0}X_{q+2} \pmod{\mathcal{O}}$, whose three terms have valuations $u+1$, $\ge 0$, and $\ge -1$, we immediately get $v(W_{q+2})=u+1<-3$, contradicting $g(W)\ge -3$. (If $g(W)\ge -3$ is dropped, $g(D)\ge -2$ forces $m\ge 3$, and the high row $2q+3$ still gives $v(E_{2q+3})=2u+4<-4$.)

For the remaining admissible cases with $m\ge 2$:
- **$u > -4$** (including $X_q=0$): all six quadratic terms at $2q+3$ and the carry from $2q+2$ strictly exceed $-4$, so $v(E_{2q+3})=-4$ still holds unconditionally.
- **$u = -4$**: the prefix row $W_{2q}$ forces $m\ge 4$ (so $m=2,3$ are closed); at $d+1$ vanishing forces $y=-2$ and initial cancellation between $B_{qq,2}X_q^2$ and $B^*_{q,q+2,0}X_q X_{q+2}$, followed at $d+2$ (for $a>-1$) by the necessary grade-$-4$ congruence $\operatorname{in}(L_{d,2}X_d)+\operatorname{in}(B_{qq,3}X_q^2)=0$.

## 6. Reproducible Verification, Exact Witness JSON, and Negative Controls

Place `verify_f01_ramified_row144_coupling.py` and `witness_f01_row144_coupling.json` in the same directory and run:

```sh
python -B -S verify_f01_ramified_row144_coupling.py
python -B -S -O verify_f01_ramified_row144_coupling.py
python -B -S verify_f01_ramified_row144_coupling.py unexpected
```

- **Script**: `verify_f01_ramified_row144_coupling.py` (15244 bytes, SHA-256 `d2cdeed5f6bba2f8f4ba13ad2d40f5792c46ed794a9907fe375787bf0b0f19e4`). Zero third-party imports, zero float literals, zero `ast.Div` nodes, zero `assert` gates, pure LF, Python 3.9+ and 3.12+ compatible. In addition to direct prefix/transfer checks, it verifies the exact carried identity $E_{d+2}=-3(h_{d+2}+2W_1 h_{d+1})$ on both witnesses (confirming nonzero carry on the unrepaired witness) and cross-checks all 287 residual rows $E_0,\dots,E_{286}$ against an independent cleared-denominator integer convolution.
- **External Witness JSON**: `witness_f01_row144_coupling.json` (17288 bytes, SHA-256 `42b376ed2e5a53d17494d81868fbe60e059e831a3c5d2d78e57c58b66497d854`). Strictly parsed with float/constant/duplicate-key rejection (`parse_float`/`parse_constant`/`object_pairs_hook`), verified key-for-key and value-for-value, and pinning the full 287-row residual vector SHA-256 digests (`unrepaired`: `4b58e892a146578f… (full 64-hex in witness JSON)`; `repaired`: `a35312b322c9a555… (full 64-hex in witness JSON)`).
- **Deterministic 4-way output**: Under CPython 3.12 and CPython 3.9, both `-B -S` and `-B -S -O` exit with `rc=0`, empty `stderr`, and identical **161-byte** UTF-8 LF `stdout` (SHA-256 `b41d09c5ee79e9065a28a2f6864cc44f5cbfccca449217ce52b3e66bd2e915dd`). Passing any extra argument exits with `rc=2`, empty `stdout`, and `BadCLI\n` on `stderr`.
- **24 physical source-mutation negative controls**: Every execution rewrites 24 single-line physical mutants (including `carry-deletion` removing the $2W_1 E_{d+1}$ carry at $n=d+2$ and `high-row-shift` perturbing a high residual row) into isolated temporary files and runs each in a fresh subprocess inheriting `-O`; all 24/24 must exit with `rc=1`, exact expected failure tag on `stdout`, and empty `stderr`.
- **Lean 4.34.1 pure-`Init` formalization (`PARTIAL_LEAN4_CORE` — exact scope boundary)**:
  - **Source archive**: `F01RamifiedRow144Lean4_54r3a.tar.gz` (`48562` bytes, SHA-256 `dd26b2cefe86aab73a8a93b12ee9b2e50db7ca81b1244998d8ef3e3d0594398a`, 0 CRLF, zero `.lake/`, top-level `lakefile.toml` `moreLeanArgs = ["-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true", "-j1"]`, Lean+Lake source tree SHA-256 `bfac46d9edc7b0e189be1528f6c9a901c6fe26a0ca6859b5b81c0130ca481e47`).
  - **What Lean 4 formally proves vs. excludes**: The Lean 4 archive formalizes (1) the universal odd-row valuation obstruction `F01RamifiedRow144Lean4_54r3.Challenge.p0_1d_pure_polynomial_blocking` (and displacement-and-carry export `p0_1d_universal_blocking_theorem`) for every odd $q>3$ over any characteristic-zero dyadically valued field whose ordered value group carries an order-preserving additive embedding $\mathbf{Q}\hookrightarrow\Gamma$ (any arbitrary ordered value group maps into this interface via its ordered divisible hull $\Gamma\otimes_{\mathbf{Z}}\mathbf{Q}$), and (2) an explicit non-vacuity end-to-end concrete instance over $\mathbf{Q}(\sqrt{6})$ at **$q=7, d=15$** (`p0_2_q6_end_to_end_witness`, witnessing $v(E_{16})=-3/2\neq+\infty$ and $v(E_{17})=-4$). It does **not** formalize the $q=71$ repaired sharpness packet ($E_0=\cdots=E_{144}=0$, $E_{286}=0$), which is certified exclusively by the exact zero-float Python verifier and pinned 287-row residual digests above.
  - **Off-repo machine receipts (verified externally against this archive and recorded in `CERT.json`; omitted from the public git tree to keep the repository free of host-specific build paths and CRLF line endings)**:
    1. Native Windows build & checker receipt `verify_receipt_F01RamifiedRow144Lean4_54r3a.json` (`11109` bytes, SHA-256 `a65766ae4b2316573661ed2d05ef12e538ef602d47b65adb74dce40f7141cfca`, archived off-repo and verified via `publish_gate.py --lean-build-receipt`): records `LEAN4_NATIVE_PASS` (`rc=0`, `0` errors, `0` warnings, `0` `sorry`/`axiom`/`native_decide`/`unsafe`), clean `lake build`, `Challenge.lean` check, `leanchecker -v` replay of library and `Challenge`, and `11/11` exported declarations using only `[Classical.choice, Quot.sound, propext]`.
    2. Separate `importModules` & cross-OS `.olean` audit receipt `olean_audit_F01RamifiedRow144Lean4_54r3a.json` (`7909` bytes, SHA-256 `f77efc5785237f8734d4a5a93e47e650e6d30498d84911dfa962437ee6ab8eea`, archived off-repo): records `1496` project declarations, `5186` transitive dependencies (`0` unsafe/bad dependencies), the per-file Linux↔Windows `core_olean_comparison` recording `6/6` paired core `.olean` files byte-identical (`delta_bytes=0`), and `7` Windows `.olean` inventory entries (including `Challenge.olean`, `277840` bytes).
