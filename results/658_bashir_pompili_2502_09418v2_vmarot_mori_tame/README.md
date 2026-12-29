# Local Tameness at a Unique Regular Divisorial Prime (Bashir–Pompili, *Comm. Algebra* 54 (2026), Problem 5.7)

## Target Problem
- **Source**: A. Bashir and M. Pompili, *On transfer homomorphisms in commutative rings with zero-divisors*, *Communications in Algebra* **54** (2026), no. 2, 776–789 (online 2025), `doi:10.1080/00927872.2025.2539432`, `arXiv:2502.09418v2`, **Problem 5.7** (PDF p. 12).
- **Question**: Let $R$ be a commutative $v$-Marot Mori ring with $|v\text{-}\mathrm{spec}_r(R)| = 1$. Is the monoid of regular elements $R^\bullet$ locally tame?

## Main Results (`paper.md`)
1. **Affirmative Solution to Problem 5.7 (Without Locality or Domain Assumptions)**: Every commutative $v$-Marot Mori ring $R$ with a unique regular prime divisorial ideal $P$ has locally tame regular monoid $H = R^\bullet$ (under both the Geroldinger–Roitman cardinality convention and the Bashir–Pompili prefix-index convention).
2. **Double Colon-Ideal Regular Selection & Lifting Lemma**: Replaces the zero-divisor-sensitive domain step in Geroldinger–Roitman (2020) by two sequential $v$-Marot selections from divisorial colon ideals $D_J(t) = (R : \{1\} \cup t(R:J))$, lifting any cleared singular factorization $AB = sh$ ($c,h \in H$, $s \notin P$, $A,B \notin cR$) to an associated regular product $ab = dh$ ($a,b \in H \setminus cH$, $d \in R^\times$) without ever cancelling zero-divisors or inverting $s$.
3. **Conductor Distinction**: Using Bashir–Pompili's own Example 5.8 ($R = L[[t]][\epsilon]/(\epsilon^2)$), proves $(R:\widehat{R}) = \epsilon U \neq 0$ while $(H:\widehat{H}) = \varnothing$, demonstrating that the nonzero-ring-conductor to nonempty-monoid-conductor inference in Proposition 5.6 (and Theorem 5.13(2)) requires a regular conductor; our proof bypasses that step completely.
4. **Sharpness Counterexample for Unique Maximal Divisorial Ideal**: Constructs the local Noetherian domain $D = \mathbb{Q} + \mathfrak{m}^2$ inside $S = (\mathbb{Q}[xs,xt,ys,yt])_{\mathfrak{m}_0}$, proving that $\mathfrak{n} = \mathfrak{m}^2$ is its unique maximal divisorial ideal while $t(D^\bullet, (xs)^2) = \infty$ (with explicit smaller nonzero prime divisorial ideal $D \cap (x)B_{\mathfrak{m}_0}$), confirming that *prime* cannot be weakened to *maximal*.

## Independent Offline Verification
Two independent, zero-shared, pure Python 3.9+ standard-library exact-arithmetic scripts verify non-local product-ring lifting with genuine zero-divisors, double-colon membership, nilpotent conductor separation, and the Segre-type domain divisor lattice:

```bash
python -B -S verify_vmarot_mori_tame.py
python -B -S -O verify_vmarot_mori_tame.py --mutate
python -B -S independent_verify_vmarot_mori_tame.py
python -B -S -O independent_verify_vmarot_mori_tame.py --mutate
```

- `verify_vmarot_mori_tame.py`: `14/14` single-line physical mutations killed in both normal and `-O` modes (`stdout` SHA-256 `0953ef5ebd2418d74ee20d54293f2149ce60366f6056d9e5cb4232df02c984cb`).
- `independent_verify_vmarot_mori_tame.py`: `15/15` single-line physical mutations killed in both normal and `-O` modes (`stdout` SHA-256 `f55be6516afd28fc04756cc63f64ec33006576bacc42c9fb1d1820fa99e1c3ce`).
