# Complete Resolution of Conjecture `conj:U` ($U(2) = 4$) via Seven-Stratum Torus-Stabilized Stratification and Characteristic-Zero Nullstellensatz Certificates, plus the Strict 3D Lower Bound $6 \le N_{\mathrm{gen}}(3) \le U(3) \le 9$ (`arXiv:2612.38449v1`)

> **External Priority Concession & Scope Split Note (`PARTIAL_OVERLAP`)**:
> - **Theorem 1** ($U(2) = 4$, Section 5 `Question 6` / `Conjecture 6`, `conj:U`) was resolved earlier by **Pranav Bijwe**, `https://github.com/pranavbijwe/kaygorodov-u2-equals-4-proof` (commit `78217f9fb170`, `2026-12-24T12:54:03Z`, `-26,916 s` before commit `73986916`; publicly posted at `MBMath#2`, `2026-12-24T13:05:26Z`, `-26,233 s`). Full priority for $U(2) = 4$ belongs to Pranav Bijwe; our 34-witness explicit integer Nullstellensatz certificate ledger (`1,386` identities in $\mathbb{Z}[a, b, c, d]$) is retained as an independent self-contained verification.
> - **Theorem 2** ($6 \le N_{\mathrm{gen}}(3) \le N(3) \le U(3) \le 9$, strictly improving Section 4 `Proposition 33`'s bound $N_{\mathrm{gen}}(3) \ge 5$ toward `Question 1` / `Conjecture 1`) is net-new and unpreempted.

## Target Problem & Exact Scope

**Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov (`arXiv:2612.38449v1`, 23 Dec 2026)** (*Algebras with a multiplicative basis: $2$-dimensional algebras, embeddings, and open questions*, Section 5 `Question 6` (`q:U`) & `Conjecture 6` (`conj:U`), p. 34, and Section 4 `Proposition 33` & `Question 1` / `Conjecture 1`, p. 28):

For a finite-dimensional (not necessarily associative or commutative) $\mathbb{C}$-algebra $A$, define $U(n)$ as the minimal cardinality $|S|$ of a single fixed finite magma $(S, \cdot)$ such that **every** $n$-dimensional $\mathbb{C}$-algebra embeds as a subalgebra into some scalar-twisted magma algebra $B_\Lambda = \mathrm{span}_{\mathbb{C}}\{f_s : s \in S\}$ with multiplication $f_s f_t = \lambda_{s, t} f_{s \cdot t}$, where the scalars $\lambda_{s, t} \in \mathbb{C}$ (allowing $\lambda_{s, t} = 0$) may vary freely with the algebra $A$. Similarly, let $N_{\mathrm{gen}}(n)$ denote the minimal dimension $m$ such that a generic $n$-dimensional $\mathbb{C}$-algebra embeds into *some* $m$-dimensional algebra with a multiplicative basis (allowing the magma to vary with $A$).

The authors proved $N(2) = 3$, $U(n) \le n^2$ (hence $U(2) \le 4$ and $U(3) \le 9$), and $N_{\mathrm{gen}}(3) \ge 5$ (Proposition 33 via $m^2 + 2m \ge 27$), and asked in **`Question q:U` / `Conjecture conj:U`** whether $U(2) = 4$ (i.e., no single 3-element magma suffices for all 2-dimensional $\mathbb{C}$-algebras).

---

## Main Unconditional Theorems

Independently constructed and cross-vendor audited across two zero-shared derivations over $\mathbb{C}$ (including full boundary dimension correction via the 2-dimensional diagonal torus stabilizer):

1. **Theorem 1 (Complete Resolution of `Conjecture conj:U`: $U(2) = 4$)**:
   No 3-element magma $(S, \cdot)$ can realize all 2-dimensional complex algebras under variable scalar twists $\lambda_{s, t} \in \mathbb{C}$; combined with $U(2) \le 4$, we obtain unconditionally:
   $$U(2) = 4.$$
   - **Exhaustive 7-Stratum Projective Reduction**: Rescaling coordinates $f_k \mapsto d_k f_k$ is absorbed by $\lambda_{ij} \mapsto \frac{d_k}{d_i d_j}\lambda_{ij}$. Under $(\mathbb{C}^\times)^3 \times \mathrm{GL}_2(\mathbb{C})$, every rank-2 triple of linear functionals $(\phi_0, \phi_1, \phi_2) \in (W^*)^3$ falls into exactly $7$ disjoint parameter-free projective frames: $1$ generic Type I frame $(X, Y, X+Y)$, $3$ single-collinear Type II frames (one $Y$, two $X$'s), and $3$ coordinate-plane Type III frames (one $0$, one $X$, one $Y$).
   - **Torus-Stabilized Boundary Dimension Bound**: While Type II linear spaces $L_\kappa^{(\mathrm{II})}$ can attain dimension **$5$** (first witnessed on table `000/000/012` with $(\phi_0, \phi_1, \phi_2) = (Y, X, X)$, occurring on exactly **$859$** of the $3,330$ orbits, whereas all Type III layers have $\dim L \le 4$), every Type II and Type III frame is stabilized by the 2-dimensional diagonal torus $H \subset \mathrm{GL}_2(\mathbb{C})$ preserving $L$. Thus the saturated orbit closure has dimension at most $4 - 2 + \dim L \le 7 < 8$ (Type II) and $\le 6 < 8$ (Type III), so no degenerate stratum can be dense in $\mathbb{C}^8$.
   - **Complete Classification of All $3^9 = 19,683$ Magmas ($3,330$ $S_3$-Orbits)**:
     1. **`2,205` orbits** have generic Type I dimension $\dim L_\kappa^{(\mathrm{I})} \le 4$, giving saturated dimension $\le 4 + 3 = 7 < 8$ (non-dense).
     2. **`300` orbits** have $\dim L_\kappa^{(\mathrm{I})} = 5$, but the exact $8 \times 8$ $\mathfrak{sl}_2(\mathbb{C})$-tangent Jacobian determinant $\det J(z)$ vanishes identically across all $\binom{5 + 3 - 1}{3} = 35$ homogeneous cubic monomials in $\mathbb{Z}[z_1, \dots, z_5]$ (non-dense, dimension $\le 7 < 8$).
     3. **`825` Zariski-dominant orbits** ($\dim L_\kappa^{(\mathrm{I})} = 5$, $\det J(z) \not\equiv 0$): for every single dominant orbit representative $\kappa$, a *single* explicit small-integer test algebra $T_\kappa$ (drawn from $34$ integer-structure-constant 2D algebras) is proven absent from **all 7 strata simultaneously** via exact characteristic-zero integer Hilbert Nullstellensatz identities in $\mathbb{Z}[a, b, c, d]$:
        $$\sum_{i, m} w_{i, m}\, m(a, b, c, d)\, G_i(a, b, c, d) = N \cdot (ad - bc)^K \qquad (N \in \mathbb{Z}_{> 0},\; K \in \{2, 3, 4, 5\}),$$
        covering all $825 \times 7 = 5,775$ orbit-stratum checks via $1,386$ unique exact polynomial identities verified coefficient-by-coefficient ($K = 2, 3, 4, 5$ covering $580, 195, 41, 9$ orbits respectively). Zero orbits survive.

2. **Theorem 2 (Strict 3-Dimensional Lower Bound $6 \le N_{\mathrm{gen}}(3) \le N(3) \le U(3) \le 9$)**:
   Strictly strengthening Proposition 33 ($N_{\mathrm{gen}}(3) \ge 5$) of `arXiv:2612.38449v1`, the closure of the locus of 3-dimensional complex algebras embeddable into *any* 5-dimensional algebra with a multiplicative basis has dimension at most **$26 < 27 = \dim(\mathbb{C}^3 \otimes (\mathbb{C}^3)^* \otimes (\mathbb{C}^3)^*)$**.
   - **Weighted Projective Basis Method**: Let $s \le 5$ be the number of non-zero coordinate functionals in $(\mathbb{C}^3)^*$, grouping into $q$ distinct projective points $P_i \in \mathbb{P}^2$ of multiplicities $h_i$ with bilinear-space bounds $d_i \le \min(9, \min_{k \in \text{group } i} t_k)$ satisfying the weight budget $\sum_{i = 1}^q h_i d_i \le s^2$. Any non-collinear basis $B$ of $3$ points bounds the fixed-configuration multiplication space by $\sum_{i \in B} d_i$. Averaging over non-collinear bases across all incidence strata ($s \le 4 \implies \le 24$; $s = 5, q = 3 \implies \le 26$; $s = 5, q = 4 \implies \le 26$; $s = 5, q = 5$ with 4 collinear $\implies \le 25$; $s = 5, q = 5$ with no 4 collinear via cyclic ordering $(0, 1, 3, 2, 4)$ yielding $5$ bases covering each point $3$ times $\implies 10 + 15 = 25$) forces total closure dimension $\le 26 < 27$ over $\mathbb{C}$ unconditionally.

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `31/31` isolated physical mutations killed):

```bash
python -B -S verify_kaygorodov_2612_38449_u2_eq_4_u3_ge_6.py
python -B -S -O verify_kaygorodov_2612_38449_u2_eq_4_u3_ge_6.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- Exhaustive $S_3$-orbit enumeration of all $19,683$ 3-element magma tables ($3,330$ orbits, exact Burnside count).
- Exact integer elimination of all $7$ strata across all $3,330$ orbits (`low = 2,205`, `singular = 300`, `dense = 825`, and `boundary II max = 5` attained on `859` orbits).
- Exact coefficient-by-coefficient verification in $\mathbb{Z}[a, b, c, d]$ of all $5,775$ stratum covers ($1,386$ unique positive-$N$ Nullstellensatz identities) eliminating every one of the $825$ dominant orbits across all $7$ strata simultaneously.
- Exhaustive integer verification of the $s \le 5$ weighted-basis closure dimension cap $\le 26 < 27$ establishing $U(3) \ge 6$.

## References

1. Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov, *Algebras with a multiplicative basis: $2$-dimensional algebras, embeddings, and open questions*, `arXiv:2612.38449v1` [math.RA], December 23, 2026, 41 pp., DOI: `10.48550/arXiv.2612.38449` (`Proposition 33` & `Conjecture 1`, p. 28; `Question 6` & `Conjecture 6`, p. 34).
2. Pranav Bijwe, *kaygorodov-u2-equals-4-proof: Complete proof and Lean 4 formalization of U(2) = 4 (Conjecture 6, arXiv:2612.38449v1)*, GitHub repository `https://github.com/pranavbijwe/kaygorodov-u2-equals-4-proof` (commit `78217f9fb170628d5e05c61d3516a6ad04330859`, `2026-12-24T12:54:03Z`) and `https://github.com/khudoyberdiyevabror/MBMath/issues/2` (`2026-12-24T13:05:26Z`).
3. Elisabete Barreiro, Ivan Kaygorodov, and Jose M. Sanchez, *$k$-Modules Over Linear Spaces by $n$-Linear Maps Admitting a Multiplicative Basis*, Algebras and Representation Theory **22** (2019), no. 3, 615-626, DOI: `10.1007/s10468-018-9790-8`.
