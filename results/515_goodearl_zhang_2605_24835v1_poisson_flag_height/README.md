# Flag-Height Jumps and Rigidity for Rational Poisson Surfaces (Goodearl--Zhang Q0.7 & Q0.9)

## Target Problems

- **Source**: K. R. Goodearl and J. J. Zhang, *Poisson fields of two variables*, [arXiv:2605.24835v1](https://arxiv.org/abs/2605.24835v1) (`poisson-partA-20260523.tex`, Definitions 0.2 and 0.6, **Questions 0.7 and 0.9**, Propositions 4.10 and 4.12):
  - **Question 0.7**: Are rational Poisson fields of transcendence degree two height hereditary or height cohereditary? In particular, is every full-dimensional rational Poisson subfield of the Weyl field $K_1$ or a log-torus field $K_{qxy}$ ($q \ne 0$) of the same type / bounded height?
  - **Question 0.9**: Which rational Poisson fields of transcendence degree two satisfy the Poisson Dixmier property (every Poisson endomorphism is an automorphism)?

## Result Summary

Over any algebraically closed field $k$ of characteristic zero, we settle **Question 0.7** completely (proving unbounded upward jumps already at index two while establishing full arbitrary-subfield heredity for both Weyl and log-torus fields) and establish a general intrinsic geometric rigidity criterion plus an explicit non-Dixmier family toward **Question 0.9** (`proof.md`):

- **Exact Index-Two Flag-Height Jumps (Theorem 1)**: For every integer $m \ge 3$ and every square-free binary form $B(X,Y)$ of degree $2m$, the simultaneous negation $\sigma(x,y) = (-x,-y)$ on $K = K_{1+B(x,y)}$ yields an index-two Poisson subfield $K^\sigma \subset K$ with exact flag heights
  $$\operatorname{fht}(K) = 2m, \qquad \operatorname{fht}(K^\sigma) = 3m - 1.$$
  In particular, $K$ is not height hereditary, $K^\sigma$ is not height cohereditary, and the upward height jump $m - 1$ is unbounded already at extension degree $2$. The lower bound quantifies over *all* polynomial flag coordinate systems $(s,t)$ of $K^\sigma$ by proving that $U=x^2, V=xy, W=y^2$ have no affine divisorial poles in any polynomial chart and bounding $\deg G \ge (m-1)D + 2 \ge 3m - 1$; the matching upper bound is realized explicitly after moving a root of $B$ to $X=0$ (e.g., $f = 1 + x^6 - y^6$ gives $(6, 8)$).
- **Non-Group Descent of Zero-Free Models & Arbitrary-Subfield Heredity (Lemma 2 & Theorem 3)**: For any finite extension $L \subset K$ of rational surface fields (with no Galois or group-quotient assumption), if the pullback of a nonzero rational two-form $\eta$ admits a zero-free smooth projective model, then $\eta$ itself admits a zero-free smooth projective model (via target blowups displaying all contracted curve restrictions followed by negative-definite $(-1)$-curve contraction). Combined with Diller--Lin's zero-free classification (transferred to any algebraically closed characteristic-zero field via spreading out and the Nullstellensatz) and Goodearl--Zhang Prop. 4.10, every full-dimensional rational Poisson subfield of $K_1$ is Poisson-isomorphic to $K_1$, and every such subfield of $K_{qxy}$ ($q \ne 0$) is Poisson-isomorphic to $K_{pxy}$ for some nonzero $p \in \mathbb{Z}q$ (with every $p = nq$ realized by $(x,y)\mapsto(x,y^n)$). This extends earlier finite-group invariant theorems of Baudry (2009), Dumas, and Fryer (2015) to arbitrary non-Galois subfields.
- **Intrinsic Marked-Valuation Rigidity Criterion & Low-Height Synthesis (Theorem 4)**: A rational Poisson field with form $\eta$ has the Dixmier property whenever either (1) some divisorial valuation of nonzero order for $\eta$ has residue curve of geometric genus $\ge 2$, or (2) some simple polar valuation has positive-genus residue curve or a rational residue curve whose residual one-form divisor has $\ge 3$ distinct support points. This gives an algebraic characteristic-zero proof simultaneously covering poles, zeros (yielding rigid fields of infinite flag height such as $K_{1/(1+x^d+y^d)}$ for $d \ge 4$), and smooth cubics (recovering Diller--Lin Prop. 6.17). Combined with the low-height stratification of Dumas and Goodearl--Zhang, fields of flag height $\le 3$ are Dixmier precisely at height $3$.
- **Degree-Four Self-Embeddings for Powers of Binary-Variable Flags (Section 5)**: For $P(x)=x^3-x$ and every $a \in \mathbb{Z}$, the Lattes duplication map $R(x)=(x^2+1)^2/(4x(x^2-1))$ lifted via Cantat's constant-Jacobian construction $\Phi(x,z)=(R(x), cz/R'(x))$ with $c^{2a-1}=4^a$ defines a degree-$4$ proper Poisson self-embedding of $K_{(z^2 P(x))^a}$ with exact multiplier $1$.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against arXiv:2605.24835v1, Diller--Lin (`arXiv:1308.2567`), and classical/recent literature, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 2 P1 (major credit/calibration), and 3 P2 (minor precision)** findings, and verifying all theorems with zero counterexamples. Every P1 and P2 revision has been incorporated into `proof.md`:

1. **P1.1 (Direct finite-group predecessors for Theorem 3, Section 3 & References)**: Added an explicit paragraph crediting Baudry (2009 PhD thesis; also in Dumas Montevideo notes §3.2, p. 47) for finite linear subgroups of $\mathrm{SL}_2(\mathbb{C})$ in the Weyl field, Dumas (Montevideo notes, pp. 55, 57) and Fryer (`arXiv:1503.03780`, Thm. 4.2.1 & Lem. 4.2.2) for finite monomial subgroups of $\mathrm{SL}_2(\mathbb{Z})$ in the log-torus field, and Schwarz (*J. Algebra* 606, 2022) for symplectic reflection groups, clearly distinguishing those group-quotient results from our non-group descent theorem for arbitrary rational subfields.
2. **P1.2 (Novelty calibration of low-height Dixmier equivalence, Abstract, Section 4 & Closing)**: Explicitly cited Goodearl--Zhang's passage following Definition 0.2 (crediting Dumas §1.2.1 p. 12 for height two and noting their in-preparation companion on small height, not consulted) together with Diller--Lin Prop. 6.17, framing the height-$\le 3$ Dixmier equivalence as a synthesis/corollary while highlighting Theorem 1, Lemma 2 / Theorem 3, and the general marked-valuation Theorem 4 as the leading contributions.
3. **P2.1 (Precision of surface shortcuts, Sections 1 & 4)**: Stated the general blowup order $1 + \operatorname{mult}_P(\operatorname{div}\eta)$ alongside the normal-crossing special case $a + b + 1$ (noting the triple-crossing contrast $dx\wedge dy/[xy(x-y)]$), and specified "smooth proper model" in Theorem 4.
4. **P2.2 (Subfield isomorphism format & converse realization, Section 3)**: Phrased Theorem 3 as "Poisson-isomorphic to $K_{pxy}$", added the explicit realization $(x,y)\mapsto(x,y^n)$ for $p=nq$, and noted $K_{pxy}\cong K_{-pxy}$ without claiming conjugacy classification or $|p/q|=[K:L]$.
5. **P2.3 (Lattes map attribution & Weyl endpoints, Section 5)**: Named $R(x)$ as the degree-$4$ Lattes map from elliptic duplication (citing Milnor `arXiv:math/0402147`, §§1--2, 6), retained Cantat's credit, emphasized exact multiplier-$1$ matching for all integer powers, and noted that $a=0,1$ are Weyl fields.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) verify the algebraic identities, height realizations, blowup/residue formulas, low-height charts, and Lattes-Cantat self-embeddings, with **59/59** physical single-site mutations killed across both `-B -S` and `-B -S -O` (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_goodearl_2605_24835v1_poisson.py
python -B -S -O verify_goodearl_2605_24835v1_poisson.py
python -B -S verify_goodearl_2605_24835v1_referee.py
python -B -S -O verify_goodearl_2605_24835v1_referee.py
```

- `verify_goodearl_2605_24835v1_poisson.py`: Author exact-arithmetic certificate covering $m=3,4,5$ realizations, Jacobian identities, blowup/residue rules, non-Galois cubic cover, and Lattes-Cantat powers (`29/29` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
- `verify_goodearl_2605_24835v1_referee.py`: Independent blind-referee certificate (`975` exact algebraic identities, height pairs $(6,8), (8,11), (10,14), (12,17)$, all $8$ singular cubic charts + smooth elliptic boundary, generic fiber degree $4$, and `30/30` single-site mutations caught in both `-B -S` and `-B -S -O`).
