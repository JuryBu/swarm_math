# Additivity of Generalized Values Without Common Pole Vectors and Proof of Luger–Reiffenstein Conjecture 4.16

## Target Problem

- **Source**: A. Luger and J. Reiffenstein, *On eigenvalues of self-adjoint extensions for defect larger than one*, [arXiv:2606.04611v2](https://arxiv.org/abs/2606.04611v2), Section 4, Conjecture 4.16 (`LugerReiffenstein_arXiv.tex`, lines 1975–1983, p. 32).
- **Question**: Under the hypotheses of Theorem 4.1 (`O55`, simple closed symmetric operator $S$ of arbitrary equal defect $(n, n)$ in a Pontryagin space $\Pi$, $Q$-function $m$, parameter $\tau \in \mathcal{N}(\mathcal{G})$ with $m + \tau$ regular, and $\Pi$-minimal self-adjoint extension $\widetilde{A}$), does $\alpha \in \sigma_p(\widetilde{A})$ hold if and only if either there exists $y_0 \ne 0$ with $(0; y_0) \in m(\alpha) \cap \tau(\alpha)$ or there exists $x_0 \ne 0$ with $(x_0; 0) \in (m + \tau)(\alpha)$?

## Result Summary

We prove a stronger general operator-theoretic additivity theorem (`proof.md`, Theorem 1) that settles the missing necessity in Conjecture 4.16 for arbitrary (finite or infinite) Hilbert boundary spaces $\mathcal{G}$, arbitrary indefinite generalized Nevanlinna functions $Q_1, Q_2 \in \mathcal{N}(\mathcal{G})$, and arbitrary real points $a \in \mathbb{R}$ (including embedded continuous spectrum and non-rational singularities):

- **Main Theorem (Exact Algebraic Additivity Without Closure)**: Whenever $\operatorname{mul} Q_1(a) \cap \operatorname{mul} Q_2(a) = \{0\}$, the generalized values satisfy the exact algebraic relation equality
  \[(Q_1 + Q_2)(a) = Q_1(a) + Q_2(a),\]
  preserving the exact input vector $x$ without taking closures or requiring a shared directional function.
- **Operator-Theoretic Mechanism (Sections 2–4)**: Forming the orthogonal direct sum $K = K_1 [+] K_2$ of minimal Pontryagin realizations at a common reference point $s$, let $L$ be the closed span of all defect-field ranges over both half-planes, $M = L^{[\perp]}$ the unobservable subspace, and $D = L \cap M$ the finite-dimensional isotropic radical. Absence of a common nonzero pole vector at $a$ is equivalent to $\ker B \cap M = \{0\}$ (Lemma 2), which makes $B|_D$ and $B^+|_D$ bijective, induces an injective operator $B$ on the complete Pontryagin quotient $M/D$, gives $\overline{B^+ M} = M$ by Pontryagin duality without requiring closed range, and forces $B^{-1}(L) = L$ (Lemma 3). Exact lifting across $D$ then proves both inclusions between $(Q_1 + Q_2)(a)$ on the minimal cyclic quotient $L/D$ and $Q_1(a) + Q_2(a)$ on $K$.
- **Independent Finite-Dimensional Proof (Section 6)**: For finite-dimensional matrices admitting genuine two-sided meromorphic continuations across a complex neighborhood of $a$ with Schwarz symmetry $Q_i(\bar z) = Q_i(z)^*$, Grassmannian graph-limit transversality gives a self-contained second proof without indefinite state spaces.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against the official arXiv v2 source (`LugerReiffenstein_arXiv.tex`, 147,643 bytes, SHA-256 `156477144dd4d36f11de2fd98357a61ce15cd3dcf874188281d098cd629c11b9`; v3 confirmed HTTP 404) and public literature indexes, reporting **0 P0 (fatal), 1 P1 (attribution/prior-frontier framing), and 2 P2 (minor clarifications)** (priority classification: `OVERLAP_SUBSTANTIAL` in prior definite special cases, cyclic-quotient machinery, and known sufficiency, with no prior proof found of the full indefinite arbitrary-defect pointwise additivity theorem). All three items are incorporated in `proof.md`:

1. **P1 (Prior-frontier attribution, Section 1)**: Explicitly credited Luger–Reiffenstein Lemma 4.10 (ordinary Nevanlinna sums), Proposition 5.13 (locally ordinary Nevanlinna sums without zero-intersection), Lemma 3.24(i) (constant self-adjoint summands), the known sufficiency following Conjecture 4.16, Behrndt–Luger Theorem 4.1(ii) (scalar defect), and Borogovac Theorem 3.2 (cyclic quotient), illustrated by the indefinite diagonal separation example $\operatorname{diag}(1/z, 0)$ and $\operatorname{diag}(0, 1/z)$ showing why locally definite additivity does not imply Theorem 1.
2. **P2.1 (Lemma 2 citation)**: Clarified that the defect-field eigenvector identity used in Lemma 2 is the unnumbered display following equation (2).
3. **P2.2 (Section 6 Schwarz continuation)**: Explicitly retained genuine two-sided meromorphic continuation across a complex neighborhood of $a$ with Schwarz symmetry $Q_i(\bar z) = Q_i(z)^*$ to ensure real-axis Hermitian restriction and isotropy of limiting planes.

## Exact Independent Verification

Two independently authored pure Python 3.9 standard-library exact-arithmetic scripts (zero shared code, zero floating point, zero assertions, zero true division, exact integer/Fraction arithmetic and physical single-line source mutation killing) accompany the proof:

| Script | Size (bytes) | SHA-256 | Independent checks & physical mutants killed |
|---|---:|---|---|
| `verify_luger_reiffenstein_2606_04611v2_relation_sum.py` | 9,628 | `77606da3678f353475010cd714f5555d3e1fc57598deb8ae9d7cb4c19719e2eb` | 36 coupled higher-order indefinite Laurent jets ($d=2,3,4$, $(p,q)\in\{(2,3),(3,4),(4,2)\}$, 18 with nontrivial roots, 24 total root dimensions), 3 shared-pole controls reproducing Examples 4.7, 4.11, 4.13; **`--self-test` kills 33/33** physical single-line mathematical mutants in both modes |
| `verify_luger_reiffenstein_2606_04611v2_referee.py` | 14,772 | `374d5b8fd8a4764924f589cf99c4f7f1be2df23b9b701e6585bb7867bc7a1dce` | 8 explicit Pontryagin state-space direct-sum systems with nontrivial radical $D = L \cap M$ and nonzero $M/D$ (4 independent relation oracles), 12 paired moving-direction Laurent jets up to pole order 5, 36 Grassmannian Plücker graph limits; **`--mutations` kills 27/27** physical single-line mathematical mutants in both modes |

Both scripts exit with code `0`, empty `stderr`, and byte-identical `stdout` across normal and optimized CPython 3.9 runs (`60/60` combined physical one-line mathematical mutants killed across both modes):

```bash
python -B -S verify_luger_reiffenstein_2606_04611v2_relation_sum.py
python -B -S -O verify_luger_reiffenstein_2606_04611v2_relation_sum.py
python -B -S verify_luger_reiffenstein_2606_04611v2_relation_sum.py --self-test
python -B -S -O verify_luger_reiffenstein_2606_04611v2_relation_sum.py --self-test
python -B -S verify_luger_reiffenstein_2606_04611v2_referee.py
python -B -S -O verify_luger_reiffenstein_2606_04611v2_referee.py
python -B -S verify_luger_reiffenstein_2606_04611v2_referee.py --mutations
python -B -S -O verify_luger_reiffenstein_2606_04611v2_referee.py --mutations
```
