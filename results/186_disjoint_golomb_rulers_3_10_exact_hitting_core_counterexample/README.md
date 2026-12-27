# Independent Reproduction of the $(3, 10)$ Disjoint Golomb Rulers Counterexample ($H(3, 10) = 61 < 62 \le Y(3, 10)$, Preempted by Shao--Ahangar--Rao 2026) and Complete 4-Element Hitting Core Certificate

> **PRIORITY & EXTERNAL PREEMPTION NOTICE (`PREEMPTED` by `-268,882 s` / `-74.69 h`)**: Prior to our commit (`dc2e21ac862ea3e125c8d30f75ad58e92244630d`, `2026-12-25T03:28:38Z`), **Zehui Shao, H. Abdollahzadeh Ahangar, and Yongsheng Rao** (*Data and code for The regularity threshold for disjoint Golomb rulers*, Release 1.0 dated 17 Dec 2026, Zenodo DOI [`10.5281/zenodo.25508474`](https://doi.org/10.5281/zenodo.25508474), published `2026-12-22T00:47:15.971Z`, `-74.69 h`) publicly released `DGR_Zenodo.zip` (`verify_gaps.txt`, lines 11--23) certifying the `98` rooted 10-mark shapes in `[62]`, the `[61]` packing counts `(54, 47, 2)`, the same explicit witness triple `{R_1, R_2, R_3}`, the punctured-interval obstruction `[62] \ {2}` (`(81, 94, 0)`), and **`Verified H(3,10)=61, Y(3,10)>=62`** (together with further counterexamples at `(1,12)`, `(2,12)`, `(3,12)`, `(2,13)`). Full priority for the $(3, 10)$ refutation belongs to **Shao, Ahangar, and Rao (2026)**. This directory is retained strictly as an independent zero-dependency Python bitmask verification together with the supplementary census of $H(2, 10) = 59$ (`359` disjoint pairs in `[62]`) and the complete 4-element common hitting core $\{2, 3, 60, 61\}$ across all `10` disjoint triples in `[62]`.

## Target Problem & Exact Scope

Let $H(I, J)$ denote the smallest integer $N$ such that $\{1, \dots, N\}$ contains $I$ pairwise disjoint $J$-mark Golomb rulers (each ruler having all $\binom{J}{2}$ positive pairwise differences distinct), and let $Y(I, J)$ denote the smallest $N$ such that **every** $N$-element set of positive integers contains $I$ pairwise disjoint $J$-mark Golomb rulers. **Baoxin Xiu, Changjun Fan, and Meilian Liang** (`arXiv:1405.4535v1`, 2014) and **Xiaodong Xu, Baoxin Xiu, Changjun Fan, and Meilian Liang** (`arXiv:2409.14409v1`, 2024, Section 2.3, p. 4, where $Y(I, J)$ is formally defined) conjectured $Y(I, J) = H(I, J)$ for all $I, J \ge 1$.

Following earlier refutations at $(I, J) = (2, 9)$ (Phal, 2026-12-02) and $(I, J) = (1, 10)$ (Hughes, `PALOMAR-2026-12-12-000069-v2`, 2026-12-20) and the prior $(3, 10)$ refutation by Shao, Ahangar, and Rao (`10.5281/zenodo.25508474`, 2026-12-22), this note gives a self-contained standard-library bitmask reproduction of $H(3, 10) = 61 < 62 \le Y(3, 10)$ together with $H(2, 10) = 59$ and the complete 4-element hitting core $\{2, 3, 60, 61\}$ (without claiming $Y(3, 10) = 62$):

- **Exact Exhaustive Census**:
  1. All optimal lower ruler spans $s_2, \dots, s_9 = 1, 3, 6, 11, 17, 25, 34, 44$ are independently derived from scratch without hardcoding unverified tables.
  2. There are exactly **$98$** rooted $10$-mark Golomb rulers starting at $0$ with length $\le 61$, distributed by length as $\{55: 2, 58: 2, 59: 4, 60: 28, 61: 62\}$ (note the zero-ruler spectrum gap at lengths $56$ and $57$).
  3. Translating into $\{1, \dots, 62\}$ yields exactly **$152$** distinct $10$-mark rulers, forming **$359$** disjoint pairs (earliest max element $59$, establishing $H(2, 10) = 59$) and exactly **$10$** pairwise disjoint unordered triples (earliest max element $61$ with $2$ triples, plus $8$ triples reaching $62$, establishing **$H(3, 10) = 61$**).
  4. **Explicit $H(3, 10) = 61$ witness triple**:
     $$R_1 = \{1, 3, 15, 22, 30, 33, 46, 50, 55, 56\},\quad R_2 = \{2, 4, 17, 23, 24, 34, 48, 52, 57, 60\},\quad R_3 = \{6, 7, 12, 16, 29, 32, 40, 47, 59, 61\}.$$
  5. **Common Hitting Core & Strict Refutation**: The intersection of the unions of all $10$ disjoint triples inside $\{1, \dots, 62\}$ is non-empty and equals
     $$\bigcap_{t=1}^{10} (R_{t,1} \cup R_{t,2} \cup R_{t,3}) = \{2, 3, 60, 61\}.$$
     Removing any single element $x \in \{2, 3, 60, 61\}$ yields a $61$-element set $A_x = \{1, \dots, 62\} \setminus \{x\}$ containing **no** three pairwise disjoint $10$-mark Golomb rulers, proving **$Y(3, 10) \ge 62 > 61 = H(3, 10)$**.

## Verification

Run `python -B -S verify_disjoint_golomb_3_10_counterexample.py` and `python -B -S -O verify_disjoint_golomb_3_10_counterexample.py` (standard library only, exact bitmask enumeration from scratch, 15 physical source-level mutations verified and rejected in both normal and `-O` modes).

## References

1. Baoxin Xiu, Changjun Fan, and Meilian Liang, *On Disjoint Golomb Rulers*, `arXiv:1405.4535v1` [cs.IT], 18 May 2014 (12 pp.), DOI: [`10.48550/arXiv.1405.4535`](https://doi.org/10.48550/arxiv.1405.4535) (Conjecture 1, pp. 1--3).
2. Xiaodong Xu, Baoxin Xiu, Changjun Fan, and Meilian Liang, *Some constructive results on Disjoint Golomb Rulers*, `arXiv:2409.14409v1` [math.CO], 22 Sep 2024 (13 pp.), DOI: [`10.48550/arXiv.2409.14409`](https://doi.org/10.48550/arxiv.2409.14409) (Section 2.3, p. 4, defining $Y(I, J)$; Theorem 1, p. 5).
3. Zehui Shao, H. Abdollahzadeh Ahangar, and Yongsheng Rao, *Data and code for The regularity threshold for disjoint Golomb rulers* (Release 1.0, 17 Dec 2026), Zenodo, published 22 Dec 2026 (`2026-12-22T00:47:15.971Z`), DOI: [`10.5281/zenodo.25508474`](https://doi.org/10.5281/zenodo.25508474) (`DGR_Zenodo.zip` / `verify_gaps.txt`, lines 11--23: `Verified H(3,10)=61, Y(3,10)>=62`).
4. Shubham Milind Phal, *Disproof of the Disjoint Golomb Rulers Conjecture -- Lean 4 Formalization*, GitHub repository [`shubhamphal/disjoint-golomb-rulers`](https://github.com/shubhamphal/disjoint-golomb-rulers) (commit `9815a6773a`, `2026-12-02T08:45:52Z`) and `google-deepmind/formal-conjectures` PR `#9022` (`(I, J) = (2, 9)`).
5. Tyler B. Hughes, *Refutation of the Disjoint Golomb Rulers Conjecture*, Zenodo v3 DOI: [`10.5281/zenodo.25045843`](https://doi.org/10.5281/zenodo.25045843) (10 Dec 2026), v4 DOI: [`10.5281/zenodo.25105989`](https://doi.org/10.5281/zenodo.25105989) (11 Dec 2026); Palomar Registry [`PALOMAR-2026-12-12-000069`](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-12-000069) v1 (12 Dec 2026) and v2 (`2026-12-20T13:39:00Z`) (`(I, J) = (1, 10)` and `(2, 9)`).
6. J. B. Shearer, *Some new disjoint Golomb rulers*, IEEE Transactions on Information Theory **44** (1998), no. 7, 3151--3153, DOI: [`10.1109/18.737546`](https://doi.org/10.1109/18.737546).
7. T. Klove, *Bounds and constructions of disjoint sets of distinct difference sets*, IEEE Transactions on Information Theory **36** (1990), no. 1, 184--190, DOI: [`10.1109/18.50389`](https://doi.org/10.1109/18.50389).
8. J. Komlos, M. Sulyok, and E. Szemeredi, *Linear problems in combinatorial number theory*, Acta Mathematica Academiae Scientiarum Hungaricae **26** (1975), no. 1--2, 113--121, DOI: [`10.1007/bf01895954`](https://doi.org/10.1007/bf01895954).
