# Strong Lubell Bound and Complete Extremal Classification for Yuan Si (arXiv:2612.37543v1) Conjecture 1.5 (Pure-Init Lean 4.34.1)

- **Target Problem**: Yuan Si, *Lubell Bounds and the Poset Ramsey Number of $(A \subsetneq B) \parallel C$*, `arXiv:2612.37543v1` (December 22, 2026), Definition 1.2, Definition 1.4, and Conjecture 1.5 (maximum Lubell value of legal families $\mathcal{F} \subseteq 2^{[n]} \setminus \{\emptyset, [n]\}$ avoiding an induced copy of $(A \subsetneq B) \parallel C$, plus complete characterization of all extremal families).
- **Classification**: Open Problem (Complete All-$n$ Resolution for Every Integer $n \ge 4$, Exact Extremal Classification & Exact Enumeration -- Two Independent Proofs + Independent Clean-Room Audit + End-to-End Pure-Init Lean 4.34.1 Machine Verification).
- **Formal Verification**: Self-contained pure-Init Lean 4.34.1 archive (`packages: []`, 14 math modules, 532 declarations including 230 private declarations, `forbidden = 0`, using at most `propext` and `Quot.sound`, ZERO `Classical.choice`, ZERO `sorry`, ZERO `._unsafe_rec`, 14/14 `leanchecker` kernel replay, 26/26 physical Lean source mutations rejected at their intended declarations, 2/2 private-axiom canaries rejected, external read-only consumer passed for generic $n \ge 4$ and $n = 4, 5$, fake-contract negative control `rc = 1`, native Windows bare CP936 verified `33.652s rc=0 stderr=""`, sentinel `YUAN_SI_LUBELL_CONJ15_VERIFIED`).

> **External Priority & Convergent Confirmation Note**: Commit `06e588d4a715` (`2026-12-23T17:47:30Z`) precedes all external solutions to Yuan Si's Conjecture 1.5 (`arXiv:2612.37543v1`), including Lluis Eriksson's same-day AIRR working papers `ARR-2026-47JFPZWEJ586RB8D` (earliest server timestamp `2026-12-23T17:54:56Z`, `+446 s`; deposit recorded `2026-12-23T18:00:13Z`, `+763 s`, which also classifies all super-LYM legal families `lambda_n(F) > 1`) and `ARR-2026-7KK1CA6YAZ98YTH4` (`2026-12-25T11:22:53Z`, `+149,723 s`). Open tracker entry: IsItSolved `posed-6988` (`Conjecture 1.5`, status `open`, `0` claims).

## Main Theorems Certified in Pure-Init Lean 4.34.1

For every integer $n \ge 4$, let $\mathcal{F} \subseteq 2^{[n]}$ be a duplicate-free family containing neither $\emptyset$ nor $[n]$ and containing no triple $A, B, C \in \mathcal{F}$ with $A \subsetneq B$, $A \parallel C$, and $B \parallel C$, and let
$$\lambda_n(\mathcal{F}) = \sum_{X \in \mathcal{F}} \binom{n}{|X|}^{-1}.$$

1. **Sharp Upper Bound (`BooleanLubell.conjecture_1_5`)**: For all $n \ge 4$ and every legal family $\mathcal{F}$,
   $$\lambda_n(\mathcal{F}) \le 1 + \frac{1}{\binom{n}{2}},$$
   proven directly in both exact rational arithmetic (`lubellQ`) and the equivalent cleared-factorial form (`BooleanLubell.cleared_inequality_iff`: $\sum_{X \in \mathcal{F}} |X|!(n-|X|)! \le n! + 2(n-2)!$).
2. **Exact Attainment (`Attainment.lean`)**: For every $n \ge 4$ and every center subset $S \subseteq [n]$ with $|S| = 2$ or $|S| = n - 2$, the canonical family
   $$\mathcal{E}_S = \{\{i\} : i \in S\} \cup \{S\} \cup \{[n] \setminus \{i\} : i \notin S\}$$
   is legal and achieves $\lambda_n(\mathcal{E}_S) = 1 + \binom{n}{2}^{-1}$.
3. **Complete Extremal Classification (`Global.lean`)**: For every $n \ge 4$ and every legal family $\mathcal{F}$, equality $\lambda_n(\mathcal{F}) = 1 + \binom{n}{2}^{-1}$ holds **if and only if** $\mathcal{F}$ has the exact member set of $\mathcal{E}_S$ for some $S \subseteq [n]$ with $|S| \in \{2, n - 2\}$.
4. **Exact Extremal Count & Weak-Bound Corollary (`Counting.lean`)**: Distinct centers produce distinct member sets, yielding exactly `6` extremal families for $n = 4$ and exactly $2\binom{n}{2}$ extremal families for every $n \ge 5$, together with the immediate corollary $\lambda_n(\mathcal{F}) \le 1 + \frac{1}{n+2}$ (recovering Theorem 1.7 of `arXiv:2612.37543v1`).

## Proof Overview (Verified Independently via Two Elementary Routes)

- **Ordinal-Sum Decomposition (`Blocks.lean`, `IntervalAPI.lean`)**: In any non-antichain legal family, incomparability-or-equality is an equivalence relation partitioning $\mathcal{F}$ into a totally ordered chain of antichain blocks. Taking the union $A$ of all non-top blocks yields a cut comparable to every member of $\mathcal{F}$, with all members strictly above $A$ forming a single antichain.
- **Constructive Interval LYM (`Permutations.lean`)**: Enumerating all $d!$ permutations of free coordinates inside any open interval $(A, S)$ ($d = |S| - |A|$) and swapping the member-permutation incidence double sum proves $\sum_{X \in \mathcal{G}} \binom{d}{|X|-|A|}^{-1} \le 1$ without floating-point arithmetic or choice.
- **Interior Layer-Weight Bound & One-Sided Rigidity (`Estimates.lean`, `Sides.lean`, `Global.lean`)**: Step-by-step coordinate insertion (independently cross-checked by discrete convexity $\Delta_r^2 \binom{r}{t} = \binom{r}{t-2} \ge 0$) proves $n H_n(a, b) < b - a$ (and $\le b - a - 1$ for $a \ge 2$), locking the unique one-sided extremal families (all singletons inside $S$ / all $(n-1)$-sets containing $S$) and classifying all global extremizers.

## Included Files

- `YuanSiLubellConj15_Lean4.tar.gz` (32,909 B, SHA-256 `7244f98d448e7ca4c76d150b463df601612b36f5ead67446d4e003b5ca329341`) -- Self-contained pure-Init Lean 4.34.1 verification archive (`tar -xzf YuanSiLubellConj15_Lean4.tar.gz` then `python -B -S tools/Accept.py`).
- `verify_yuan_si_lubell_conj15_lean4.py` (6,748 B, SHA-256 `2b9bc5d341313f9011988336b57e5afdd7b6771723949598f96dfa65856f3efc`) -- Zero-float deterministic Python 3.9+ standalone verifier (exhaustive $n = 4$ over all `16,384` families / `374` legal / `6` extremizers, exact DP for $4 \le n \le 32$, 4 production functions with `8/8` `CheckError`-killed source mutations; `python -B -S verify_yuan_si_lubell_conj15_lean4.py`).

## Native Windows Verification Receipt

- `python -B -S tools/Accept.py` (`PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`, Windows Python 3.9): `33.652s rc=0 stderr=""`, `PRE/POST SHA256SUMS 22/22 bad=0`, `14/14` kernel replay, `532` declarations `forbidden=0`, `2/2` canaries, `26/26` physical Lean mutations rejected, fake contract `rc=1`, external read-only consumer passed, sentinel `YUAN_SI_LUBELL_CONJ15_VERIFIED`.
- `verify_yuan_si_lubell_conj15_lean4.py` (`-B -S` / `-B -S -O` dual mode): byte-identical `292 B` stdout (SHA-256 `25a0a249123802f744756c4aa2861c9bd2c7317cd1a6b3c3ad93c1bf162b3cfd`), `rc=0`, `stderr=""`.

## References

1. Yuan Si, *Lubell Bounds and the Poset Ramsey Number of (A subsetneq B) || C*, arXiv:2612.37543v1 [math.CO], 22 December 2026. https://arxiv.org/abs/2612.37543
2. David Lubell, *A short proof of Sperner's lemma*, Journal of Combinatorial Theory 1(2) (1966), 299. https://doi.org/10.1016/S0021-9800(66)80035-2
3. Koichi Yamamoto, *Logarithmic order of free distributive lattice*, Journal of the Mathematical Society of Japan 6(3-4) (1954), 343-353. https://doi.org/10.2969/jmsj/00630343
4. L. D. Meshalkin, *Generalization of Sperner's Theorem on the Number of Subsets of a Finite Set*, Theory of Probability and Its Applications 8(2) (1963), 203-204. https://doi.org/10.1137/1108023
5. Bela Bollobas, *On generalized graphs*, Acta Mathematica Academiae Scientiarum Hungaricae 16(3-4) (1965), 447-452. https://doi.org/10.1007/BF01904851
6. Christian Bey, *Polynomial LYM inequalities*, Combinatorica 25(1) (2005), 19-38. https://doi.org/10.1007/s00493-005-0002-x
7. Maria Axenovich and Stefan Walzer, *Boolean lattices: Ramsey properties and embeddings*, Order 34(2) (2017), 287-298. https://doi.org/10.1007/s11083-016-9399-7
8. Hong-Bin Chen, Wei-Han Chen, Yu-Jie Cheng, Wei-Tian Li, and Chia-An Liu, *Ramsey properties for V-shaped posets in the Boolean lattice*, Discrete Mathematics 347(7) (2024), 114045. https://doi.org/10.1016/j.disc.2024.114045
9. Ao Tan, Gang Yang, and Ya-ping Mao, *Multicolor Boolean Ramsey Numbers*, Acta Mathematicae Applicatae Sinica, English Series (2026). https://doi.org/10.1007/s10255-026-0096-z
10. Lluis Eriksson, *Exact Super-LYM Classification, Proof of the Strong Conjecture, and Disjoint-Family Bounds for (A subsetneq B) || C-Free Boolean Families*, AIRR Working Paper `ARR-2026-47JFPZWEJ586RB8D` (deposit recorded 23 December 2026, 18:00:13 UTC, `+763 s` post-commit). https://airr.science/papers/ARR-2026-47JFPZWEJ586RB8D/
