# All-Rank Resolution of Panyushev's Minimal Frobenius Parabolic Complement Conjecture (Conjecture 7.5) and Refutation of Universal Containment in Conjecture 7.1(i)

## Target Problems

- **Source**: D. I. Panyushev, *The index of subalgebras and strange coadjoint orbits*, [arXiv:2605.28796v1](https://arxiv.org/abs/2605.28796v1), Section 7.1 (`triples-arx.tex`, lines 1310--1338 & 1356--1386, PDF pp. 20--21):
  - **Conjecture 7.5 (`\label{conj:min-frob}`)**: For every $n \ge 3$, let $\mathcal{O}(\boldsymbol{\lambda}) \subset \mathfrak{sl}_n$ be the unique non-spherical nilpotent orbit with $\dim \mathcal{O}(\boldsymbol{\lambda}) = \dim \mathfrak{b} + \operatorname{ind}\mathfrak{b}$, $\lambda_1 = 3$, and $\lambda_2 < 3$, namely $\boldsymbol{\lambda} = (3, 2^{k-2}, 1)$ for $n = 2k$ and $\boldsymbol{\lambda} = (3, 2^{k-1})$ for $n = 2k+1$ (previously verified by Panyushev for $3 \le n \le 7$). Is $\mathcal{O}(\boldsymbol{\lambda})$ strange with a minimal-dimensional Frobenius parabolic complementary subalgebra?
  - **Conjecture 7.1(i) (universal containment clause)**: Is every Frobenius subalgebra of a simple Lie algebra contained in a Frobenius parabolic subalgebra?

## Result Summary

Over any algebraically closed field $K$ of characteristic zero (with the explicit splitting already defined over $\mathbb{Q}$, and algebraic transversality holding over every field with $\operatorname{char} \ne 2$ and $\operatorname{char} \nmid n$), we prove **Conjecture 7.5 unconditionally for every $n \ge 3$** and refute the universal containment clause of **Conjecture 7.1(i)** (`proof.md`):

- **Uniform All-$n$ Integral Construction & Bipartite-Tree Proof (Theorem 1, Sections 1--3)**: Taking Panyushev's explicit index set $A$ ($A = \{2, 4, \dots, 2k\}$ for $n=2k+1$; even indices $< k$ together with odd indices $> k$ for $n=2k$; in particular $A=\{2\}$ at $n=3$ and $A=\{3\}$ at $n=4$), we construct explicit integral nilpotent matrices
  $$e_{\text{even}} = \begin{pmatrix} 0 & 0 \\ R & uv \end{pmatrix} \quad (n=2k), \qquad e_{\text{odd}} = \begin{pmatrix} 0 & 0 & 0 \\ aR & 0 & 0 \\ R & u & 0 \end{pmatrix} \quad (n=2k+1)$$
  with $R = R_k$ the reversal permutation, $u=(1,\dots,1)^t$, $vu=0$ (all entries nonzero), and alternating $a$ with last entry $1$ ($au \in \{1, 2\}$). Reversing the first-block flag pattern against the last-block parabolic pattern reduces the common stabilizer block to a matrix space $T_k$ whose permitted entries form a **bipartite tree** on $2k$ vertices and $2k-1$ edges (Lemma 2). Leaf elimination on $Yu_0 = 0, v_0 Y = 0$ kills every non-scalar entry in both parities (with the single seam coefficient in odd dimension killed by sandwiching $F+ha = D'+ub'$ between $a$ and $u$), proving $\mathfrak{sl}_n^e \cap \mathfrak{p}_A = \{0\}$, $\mathfrak{sl}_n = \mathfrak{sl}_n^e \oplus \mathfrak{p}_A$, and the explicit Frobenius functional $f(X) = \operatorname{tr}(eX)$ on the minimal-dimensional Frobenius parabolic $\mathfrak{p}_A$ for **every $n \ge 3$**.
- **Immediate Family Consequences (Section 4)**: Via Panyushev Theorem 4.1, every orbit in the sheet of $\mathcal{O}(\boldsymbol{\lambda})$ forms a strange pair with $\mathfrak{p}_A$; the rescaled 2-splitting pencil $wB_0 + B_\infty$ ($w = 1/z$) gives explicit compatible Lie--Poisson brackets; and every element $de + te^2$ of the center of $\mathfrak{sl}_n^e$ lies in a strange orbit (resolving Conjectures 7.3--7.4 on this family).
- **Refutation of Universal Containment in Conjecture 7.1(i) (Proposition 4)**: Embedding the six-dimensional non-solvable $(1,2)$ Frobenius parabolic $\mathfrak{h} \subset \mathfrak{sl}_3$ into $\mathfrak{sp}_6$ via $D \mapsto \operatorname{diag}(D, -D^t)$ yields a non-solvable Frobenius subalgebra of a simple Lie algebra whose unique Frobenius parabolics are solvable Borels (by Tauvel--Yu--Joseph / Panyushev--Yakimova Thm. 5.1). We explicitly credit the distinct ten-dimensional non-solvable Frobenius symplectic seaweed $\mathfrak{q}_3^C((1)\mid(3)) \subset \mathfrak{sp}_6$ already implied by Panyushev--Yakimova (`arXiv:1601.00305`) and Coll--Hyatt--Magnant (`arXiv:1602.01146`), and note that the weaker extremal-dimension clause of 7.1(i) and Conjecture 7.1(ii) remain unaffected.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against arXiv:2605.28796v1 and classical/recent Frobenius parabolic literature, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 3 P1 (credit/authorship), and 2 P2 (minor precision)** findings. Every P1 and P2 revision has been incorporated into `proof.md`:

1. **P1.1 (Separation of all-$n$ proof from Panyushev's prior work, Sections 1--3)**: Explicitly credited Panyushev's verification of Conjecture 7.5 for $3 \le n \le 7$, his odd-rank non-parabolic strangeness (Thm. 5.2 & Rem. 7.6), and his §7.1 dimension/uniqueness/minimality bounds, isolating the uniform all-$n$ integral construction and proof for his explicit $A$ as our contribution.
2. **P1.2 (Type-C seaweed precedents for Proposition 4, Abstract, Section 4 & References)**: Credited Panyushev--Yakimova (`arXiv:1601.00305`, §§4--5) and Coll--Hyatt--Magnant (`arXiv:1602.01146`, Cor. 5.1) for the distinct ten-dimensional non-solvable Frobenius seaweed $\mathfrak{q}_3^C((1)\mid(3)) \subset \mathfrak{sp}_6$ (and noted the $A_2 \subset G_2$ remark from Panyushev Ex. 7.2(b)), framing Proposition 4 as a distinct six-dimensional witness refuting the containment clause of Conjecture 7.1(i).
3. **P1.3 (Authorship correction for `arXiv:0808.2423`, Section 1 & References)**: Corrected the citation key and authors of `arXiv:0808.2423` from `[CGG]` to `[GG]` (M. Gerstenhaber and A. Giaquinto).
4. **P2.1 (Field-of-definition and splitting wording, Sections 1 & 3)**: Clarified that $e_{\mathbb{Z}} \in \mathfrak{sl}_n(\mathbb{Z})$ gives the partition over $K$ and the vector-space splitting by Lie subalgebras is defined over $\mathbb{Q}$ (neither claiming $\mathrm{SL}_n(\mathbb{Q})$-conjugacy classification nor a Lie direct product).
5. **P2.2 (Projective endpoint of the compatible pencil, Section 4)**: Explicitly wrote the rescaled pencil $wB_0 + B_\infty$ ($w=1/z$) and the $z^2$-coefficient of the Jacobi identity at infinity.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) verify the bipartite-tree patterns, Jordan partitions, rational & modular commutator transversality, Kirillov forms, Dergachev--Kirillov meanders, and the $\mathfrak{sp}_6$ embedding and $C_3$ parabolic index table, with **57/57** physical single-line mutations killed across both `-B -S` and `-B -S -O` (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_panyushev_2605_28796v1_frobenius.py
python -B -S -O verify_panyushev_2605_28796v1_frobenius.py
python -B -S verify_panyushev_2605_28796v1_referee.py
python -B -S -O verify_panyushev_2605_28796v1_referee.py
```

- `verify_panyushev_2605_28796v1_frobenius.py`: Author exact-arithmetic certificate ($n = 3..16$ fraction-free $\mathbb{Q}$ RREF, $n = 3..24$ over $\mathbb{F}_{101}$, direct Kirillov ranks $n=3..12$, bad-prime $p \mid n$ checks, `27/27` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
- `verify_panyushev_2605_28796v1_referee.py`: Independent blind-referee certificate ($T_k$ tree & weighted ranks $n=3..24$, meanders $n=3..30$, $\mathbb{Q}$ transversality $n=3..14$, $\mathbb{F}_{101}/\mathbb{F}_{1009}$ $n=3..24$, Kirillov $\mathbb{Q}$ $n=3..10$, full $\mathfrak{sp}_6$ symplectic embedding + perfect $\mathfrak{sl}_2$ + Frobenius rank $6$ + all eight $C_3$ parabolic indices, `30/30` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
