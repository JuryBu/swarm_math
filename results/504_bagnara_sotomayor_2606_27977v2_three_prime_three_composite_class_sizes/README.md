# Bagnara–Sotomayor (arXiv:2606.27977v2, Question 3.7): No Finite Group Has Exactly Three Prime and Three Composite Conjugacy Class Sizes

## Problem Statement

In Vittorio Bagnara and Víctor Sotomayor, *The number of composite class sizes in finite groups* (`arXiv:2606.27977v2`, Question 3.7 & Proposition 3.8; published online in *Mathematische Nachrichten*, `DOI:10.1002/mana.70317`), for a finite group $G$ let $cs(G)$ be its set of distinct conjugacy class sizes, partitioned into $\{1\}$, the prime class sizes $cs_p(G)$, and the composite class sizes $cs_c(G)$. Having proved $|cs_p(G)| \le |cs_c(G)|$ whenever $|cs_c(G)| \ge 3$ (and strict inequality for $|cs_c(G)| \ge 5$), and having excluded the single squarefree spectrum $cs(G) = \{1, p, q, r, pq, pr, qr\}$ via Casolo–Tombari [2], the authors posed Question 3.7: *does there exist a finite group $G$ with $|cs_p(G)| = 3 = |cs_c(G)|$?*

## Main Result (`proof.md`)

We answer Question 3.7 **negatively and unconditionally** for **all** finite groups (no solubility hypothesis):

- **Lemma 1 (Absorption & Affine Quotient)**: For conjugacy classes $A, B$ of distinct prime sizes $p < q$, $|AB| \in \{q, pq\}$; whenever $pq$ is missing, $N = \langle A^{-1} A \rangle = \langle B^{-1} B \rangle \lhd G$ has order $q$, $B = bN$, $[G : C_G(N)] = p$, and conjugation on $B$ induces the full nonabelian affine group $D = G/K \cong C_q \rtimes C_p$ of order $pq$.
- **Exact Single Missing Product**: Combining the cited squarefree exclusion [1, Prop. 3.8] with Lemma 1 forces *exactly one* missing pair product $pq$ ($p < q$), pinning $cs(G) = \{1, p, q, r, pr, qr, m\}$ for a single composite $m \notin \{pq, pr, qr\}$.
- **Case 1 ($b \notin H = C_G(N)$)**: Setting $L = \langle b, N \rangle$ gives $N \cap K = 1$, $G = KL$, $[K, L] = 1$, and $L' = N$. Because $L' \cap K = 1$, commutator cancellation is prevented both before and after quotienting, yielding the exact multiplicative spectrum $cs(G) = cs(K) \cdot \{1, p, q\}$, which forces $|cs_c(G)| \in \{2\} \cup [4, \infty)$.
- **Case 2 ($b \in H$)**: Setting $V = \langle b, N \rangle = \langle B \rangle \le K$ yields $q^2 \mid c(g)$ for all $g \notin H$ and $pq \mid c(g)$ for all $g \in H \setminus K$ (via the commutator homomorphism $V \to N$). Among the seven allowed class sizes, only $m$ can accommodate $q^2$ or $pq$, forcing every element of $G \setminus K$ to have the same class size $m$.
- **Lemma 2 (Prime Orbit vs. Uniform Exterior)**: If $K \lhd G$ with $D = G/K$ nonabelian and all elements of $G \setminus K$ share one class size in $G$, then every prime $r \in cs(G)$ must divide $|D|$ (proved via a Sylow $r$-subgroup $R \le K$, the Frattini surjection $N_G(R) \twoheadrightarrow D$, an $s$-element $h \in \ker(N_G(R) \to \mathrm{Aut}(\rho(R))) \setminus K$ fixing $X$ pointwise and fixing a lift $u \in R$ of the $r$-cycle, and $C_G(hu) = C_G(h) \cap C_G(u)$). Applying Lemma 2 to $r \nmid pq = |D|$ yields the contradiction.

## Provenance and Literature Attribution

- Bagnara–Sotomayor (`arXiv:2606.27977v2`, Prop. 3.8; *Math. Nachr.* `10.1002/mana.70317`) and Casolo–Tombari (*Bull. Aust. Math. Soc.* 85 (2012), Thm. 1.2, `10.1017/S0004972711002735`) supply the squarefree seven-size exclusion (note that Casolo–Tombari's route via Thm. 3.4 / Lemma 2.5(i) / Dolfi–Lucido relies indirectly on CFSG, while our subsequent Lemmas 1–2 and Cases 1–2 are elementary).
- Camina–Camina (*Asian-Eur. J. Math.* 2 (2009), §2 & Lemma 1, `10.1142/S1793557109000157`) supply the left-translation stabilizer and common-smaller-endpoint exclusion; Isaacs (*Duke Math. J.* 37 (1970), `10.1215/S0012-7094-70-03763-4`) gives the quotient-exponent restriction under uniform exterior (already satisfied by $C_q \rtimes C_p$); Monetta–Sotomayor (*Monatsh. Math.* 210 (2026), `10.1007/s00605-026-02175-5`) treats $|cs_c(G)| = 2$.
- The new contribution here is the complete affine-quotient absorption dichotomy, the $K \cap L' = 1$ central-product vs. uniform-exterior split, and Lemma 2 resolving Question 3.7 unconditionally.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code audit returned **`0 P0`, `0 P1`, and `3 P2`** (`MINOR_REVISION`), all three P2 items fully absorbed in `proof.md`:
- **P2.1**: Included the *Mathematische Nachrichten* published DOI (`10.1002/mana.70317`) for [1], cleanly formatted the citation to Casolo–Tombari [2, Thm. 1.2], and explicitly documented the indirect CFSG dependency along that cited route.
- **P2.2**: Explicitly credited Camina–Camina [4, §2 & Lemma 1] for the translation-stabilizer and common-smaller-endpoint ingredients while distinguishing the new affine-quotient and mixed/larger-endpoint steps.
- **P2.3**: Unpacked the Case 1 central-product deduction into two explicit sentences showing $G = KL$ and clarifying that $L' \cap K = N \cap K = 1$ (stronger than mere centrality) prevents commutator cancellation both before and after quotienting.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_bagnara_2606_27977v2_class_sizes.py` | 37,063 | `82b98380cdf8b1f07881048487129b41a095561c82755fa070d1b84c71c4f18e` | Complete census of all 4,549 SmallGrp groups of order $\le 600$ with $\ge 3$ prime divisors (`0` hits for `(3,3)`), 214,727 pair-product spectra, 553 metacyclic models, Heisenberg/affine fixtures, $S_n/A_n$ ($n=3..18$), $\mathrm{SL}_2/\mathrm{PSL}_2$ + **`32/32`** physical single-line mathematical mutants killed (`633 B`, SHA-256 `92a572e1419060e8...`) |
| `verify_bagnara_2606_27977v2_referee.py` | 13,881 | `c893190b30d3b24dcadc757fce3a0c524ad96b6dbb94244772be99953c150d29` | Clean-room enumeration of all 156 subgroups of $S_5$, non-direct central product $(Q_8 \times (C_3:C_4))/C_2$, sharp Case II order-54 fixture $\mathrm{UT}_3(\mathbb{F}_3):C_2$, class-3 BCH uniform-exterior positive control over $\mathbb{F}_5$, Sylow-fiber lifting controls, 8,280 arithmetic checks (`383 B`, SHA-256 `fb28f0c43b8c4c5d...`) + **`21/21`** physical single-line mutants killed (`--mutate`, `41 B`, SHA-256 `e0ec5ba4f7e63f03...`) |

Total independent dual-mode physical single-line mathematical mutations killed across both verifiers: **`53 / 53`** (`0` survivors).

```sh
python -B -S verify_bagnara_2606_27977v2_class_sizes.py
python -B -S -O verify_bagnara_2606_27977v2_class_sizes.py
python -B -S verify_bagnara_2606_27977v2_referee.py
python -B -S -O verify_bagnara_2606_27977v2_referee.py
python -B -S verify_bagnara_2606_27977v2_referee.py --mutate
python -B -S -O verify_bagnara_2606_27977v2_referee.py --mutate
```
