# Complete Proof of Tringali--Wen Conjecture 5.1 on Automorphisms of the Large Power Monoids of the Integers

## Target Problem

- **Source**: S. Tringali and K. Wen, *On the Automorphisms of the Power Semigroups of a Numerical Semigroup*, *Trans. London Math. Soc.* **13** (2026), e70030 (`doi:10.1112/tlm3.70030`; preprint [arXiv:2604.26901v1](https://arxiv.org/abs/2604.26901v1)), **Conjecture 5.1** (and comparative analysis of the arXiv v1 vs. published formulations of Conjecture 5.2):
  - Determine the full automorphism groups $\operatorname{Aut}(P(\mathbb{Z}))$ and $\operatorname{Aut}(P_0(\mathbb{Z}))$ of the large (all nonempty subsets, including arbitrary two-sided infinite subsets) full and reduced additive power monoids of $\mathbb{Z}$.

## Result Summary

We **completely prove Tringali--Wen Conjecture 5.1** for both $P(\mathbb{Z})$ and $P_0(\mathbb{Z})$, without assuming preservation of infinite unions or set complementation (`proof.md`):

- **Complete Rigidity of Both Large Integer Power Monoids (Theorem A, §§2--4)**:
  $$\operatorname{Aut}(P(\mathbb{Z})) = \operatorname{Aut}(P_0(\mathbb{Z})) = \{\mathrm{id},\; X \mapsto -X\}.$$
  - Intrinsic idempotent/coatom lattice identifies the two rays $\mathbb{N}, -\mathbb{N}$ as the unique pair of distinct coatoms meeting in $\{0\}$; applying Tringali--Wen Thm. 3.3 fixes both rays pointwise after normalizing by negation.
  - Five structured lemmas recover every subset $X$:
    1. **Lemma 1**: Every one-sided bounded subset is fixed (via translations in $P(\mathbb{Z})$, and half-line equalizers $H_n = \{0\} \cup [n,\infty)$ in $P_0(\mathbb{Z})$).
    2. **Lemma 2**: Every periodic subset with finitely many deletions (including all co-singletons $K_k = \mathbb{Z}\setminus\{k\}$) is fixed by an explicit two-factor one-sided diagonal factorization.
    3. **Lemma 3 (Missing-Sum Probe)**: Any $X$ with at least one non-eventually-periodic tail is fixed via $E = k - X$, $C = \mathbb{Z} \setminus E$, $W_t = (E+t) \setminus E$, and singleton filling.
    4. **Lemma 4 (One-Sided Periods)**: Any $X$ satisfying $X + s \subseteq X$ ($s \neq 0$) factors as $Y + p\mathbb{N}$ with $Y$ bounded above, fixed by Lemma 1 (and Lemma 3).
    5. **Lemma 5 (Both-Ends Periodic Without One-Sided Period)**: Sparse deletions without consecutive deletions (for distinct tail masks $P \neq Q$, using the open strip $(t+M,-M)$ of length $>2p$) and common exceptional-hole reservation (for equal tail masks $P = Q$) construct fixed irregular-tail probes $0 \in B \subset C$ hitting every $W_t$ ($t \neq 0$), forcing $f(X) \subseteq X$ universally and hence $f(X) = X$ by applying the same inclusion to $f^{-1}$.
- **Group Stabilizer Characterization and Precise Scope of Conjecture 5.2 (Theorem B & Corollary, §5)**:
  - For every group $G$ (finite or infinite, abelian or nonabelian), the setwise stabilizer of $P_1(G)$ in $\operatorname{Aut}(P(G))$ equals the group of augmentations; for a cancellative monoid $H$, $f \in \operatorname{Aut}(P(H))$ stabilizes $P_1(H)$ iff $f(X) \cap U(H) = \gamma[X \cap U(H)]$ for all $X \in P(H)$.
  - For finite abelian groups, every automorphism of $P(G)$ stabilizes $P_0(G)$ iff $G \not\cong C_3, C_4, C_5, C_2 \times C_2$ (reformulating the classical finite-complex classifications of Byrd--Lloyd--Pedersen--Stepp [9, 10, 12]).
  - **Explicit Distinction Between arXiv v1 and Published Conjecture 5.2**: The classical $C_3$ outer automorphism (also recorded in Damele--Loi `arXiv:2611.27457v1` Ex. 2.7) refutes only the unrestricted arXiv v1 formulation of Conjecture 5.2; it is **not** a counterexample to the published *Trans. LMS* 2026 formulation, which adds the trivial-unit-group hypothesis $U(H)=\{1\}$ and follows affirmatively directly from Damele--Loi `arXiv:2611.27457v1` §2.1 & Lemma 2.5 (and independently via Li--Tringali `arXiv:2510.00772v1` Cor. 5.3). No independent resolution of published Conjecture 5.2 is claimed.

## Two-Round Independent Blind Audit & Revisions Incorporated

Two consecutive independent zero-code blind referees audited the anonymous manuscript directly against `arXiv:2604.26901v1`, the published *Trans. LMS* 13 (2026) §5 HTML, Damele--Loi (`arXiv:2611.27457v1`), Li--Tringali (`arXiv:2510.00772v1`), Byrd--Lloyd--Pedersen--Stepp (1977, 1978 Göttingen scans, 1979, 1984 IMPAN scans), Wong et al., Peng--Deng, Rago, Bhowmik--Tringali, OpenAlex / Semantic Scholar / DataCite / zbMATH / arXiv records, and independent clean-room verifiers:

- **Round-1 Blind Audit (`MAJOR_REVISION`, `1 P0 / 1 P1 / 3 P2`)**: Confirmed Theorem A and Theorem B mathematically, while catching a fatal scope conflation (`P0-1`: *Trans. LMS* published Conjecture 5.2 adds $U(H)=\{1\}$, so $C_3$ refutes only arXiv v1), `P1-1` (uncited Damele--Loi `arXiv:2611.27457v1` overlap), and three bibliographic/historical points (`P2-1..3`, including 1984 Thm. 9 vs. Thm. 2). All five findings were fully resolved in a revised anonymous manuscript.
- **Round-2 Independent Blind Re-Audit (`MINOR_REVISION`, `0 P0 / 0 P1 / 4 P2`)**: Independently verified the revised manuscript from scratch (0 P0, 0 P1) and requested four final documentary/wording refinements, all four of which have been incorporated into `proof.md`:
  1. **P2-1 (Exact author & titles for [13], [14])**: Corrected [13] to **M. Damele and A. Loi**, *The Tamura--Shafer Problem for Monoids* (`arXiv:2611.27457v1`), and [14] to **L. Li and S. Tringali**, *On global isomorphisms and a closure property of semigroups* (`arXiv:2510.00772v1`).
  2. **P2-2 (Exact titles for [12], [6])**: Corrected [12] 1978 title ending to *"of locally finite groups"* and distinguished the published *J. Algebra* title of [6] (*On automorphism groups of numerical power semigroups*) from its v2 preprint title.
  3. **P2-3 (Shortest source route for published Conjecture 5.2, §1 & §5)**: Credited Damele--Loi [13, §2.1, Lemma 2.5] directly as sufficient for published Conjecture 5.2, noting Li--Tringali [14, Cor. 5.3] as an independent conditional route and [14, Remark 5.5] as a conjectural remark rather than a proof.
  4. **P2-4 (Wording precision, §1 & §5)**: Replaced "tautological" with "a restatement of the desired preservation, not a proof of it" and separated the explicit attributions among [9, §3], [13, Ex. 2.7], and Theorem B.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) exhaustively enumerate finite group/monoid power-monoid automorphisms ($C_1..C_7, V_4, S_3, D_4$ and all labelled monoid laws of orders $1,2,3$) and cross-verify Lemmas 1--5 witness constructions across all tail-mask branches, killing **64/64** physical single-line mathematical mutations (**128/128** dual-mode child executions across `-B -S` and `-B -S -O`, byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_tringali_wen_2604_26901v1_power_monoid.py
python -B -S -O verify_tringali_wen_2604_26901v1_power_monoid.py
python -B -S verify_tringali_wen_2604_26901v1_referee.py
python -B -S -O verify_tringali_wen_2604_26901v1_referee.py
python -B -S verify_tringali_wen_2604_26901v1_referee.py --audit
python -B -S -O verify_tringali_wen_2604_26901v1_referee.py --audit
```

- `verify_tringali_wen_2604_26901v1_power_monoid.py`: Author exact-arithmetic certificate (`34/34` physical single-line mutations killed across `-B -S` and `-B -S -O` = `68/68` semantic rejections).
- `verify_tringali_wen_2604_26901v1_referee.py`: Independent Round-2 blind-referee certificate (`2,032` endpoint tests, `2,100` diagonal stages, `720` irregular probes, `270` one-sided models, exhaustive Lemma 5 tail dossiers for periods 1--3, full automorphism/stabilizer enumeration for $C_1..C_7, V_4, S_3, D_4$ and all orders $1..3$ monoid laws, `30/30` physical single-line mutations killed across `-B -S` and `-B -S -O` = `60/60` semantic rejections via `--audit`).
