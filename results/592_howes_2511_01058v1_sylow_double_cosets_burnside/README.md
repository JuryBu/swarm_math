# Disproof of Conjugacy-Type Lumpability and Uniform Maximal-Orbit Asymptotics for the Sylow–Burnside Process

## Problem Statement

In Section 7 of *Limit profiles and cutoff for the Burnside process on Sylow double cosets* (*J. Theoret. Probab.* **39** (2026), article 29, [doi:10.1007/s10959-026-01488-3](https://doi.org/10.1007/s10959-026-01488-3); [arXiv:2511.01058v1](https://arxiv.org/abs/2511.01058v1)), M. Howes poses two main open conjectures governing the non-abelian Sylow–Burnside Markov chain $P$ on Sylow $p$-double cosets $H \backslash S_n / H$ ($|H| = p^m$):

- **Conjecture 7.2:** Let $T(x)$ record the $S_n$-conjugacy type of $H \cap x^{-1} H x$. Does $P$ always strongly lump under $T$?
- **Conjecture 7.3:** Let $Z = |H \backslash S_n / H|$ and let $Z_0$ be the number of maximal double cosets of size $p^{2m}$. Does $Z_0 / Z \to 1$ as $p, n \to \infty$?

## Main Results

We **completely resolve both conjectures** ([proof.md](proof.md)):

1. **Complete disproof of Conjecture 7.2 + exact lumpability characterization (Theorem 1 & Section 2):** Strong lumpability under the $S_n$-conjugacy type of $H \cap x^{-1} H x$ fails for **every odd prime $p$ already at $n = p^2$** and for every odd $p$ in all sufficiently large $n$, as well as for **$p = 2$ in every degree $n \ge 16$** (with exact one-step probability gaps $2/27$ at $S_9$, $2/9{,}375$ at $S_{25}$, $1/3{,}742{,}200$ at $S_{16}$, and an even smaller $S_7$ example $23/1260 \ne 11/315$). In all infinite families, the two starting permutations share the **exact same right intersection subgroup** $K_x = K_y$, yet differ in their one-step probability of hitting $N_{S_n}(H)$. Conversely, a weighted incidence inner-product criterion characterizes strong lumpability exactly and shows that the two-sided stabilizer graph ($H \times H$-conjugacy) and double-normalizer orbits always lump.
2. **Complete proof of Conjecture 7.3 with uniform odd-prime first-order asymptotics (Theorem 2):** Simultaneously across all odd primes $3 \le p \le n$,
   $$
   1 - \frac{Z_0}{Z} = \frac{p^2(p-1)\lfloor n/p \rfloor^2}{(n)_p} \bigl(1 + O(1/n)\bigr)
   $$
   with an absolute implied constant (yielding $(p-1) n^{2-p}(1 + O_p(1/n))$ for fixed odd $p$, and settling Conjecture 7.3 unconditionally).
3. **Exact binary orbit-sampling law (Theorem 3):** For fixed $p = 2$, combining Eberhard's first-moment bound outside the cherry base with a summable factorial-moment tilt of $2^W$ yields $Z_0 / Z = e^{-1} + O(1/n)$ under uniform orbit sampling, cleanly distinguished from the uniform-permutation proportion $e^{-1/2} + O(1/n)$.

## Independent Exact Verification

Two independent, zero-shared, 100% offline pure Python 3.9 standard-library exact integer/rational verifiers compute full double-coset censuses ($S_4..S_8$ at $p=2$, $S_9$ at $p=3$), cycle-index class sums ($S_{16}, S_{18}, S_{24}, S_{25}, S_{26}, S_{27}, S_{40}$), exact normalizer-column transition gaps ($S_7, S_9, S_{16}, S_{25}$), odd-prime $p \le n < 2p$ exact grids, binary matching factorial-moment tilts, and kill all single-line physical mathematical mutations:

| Script | SHA-256 | `-B -S` & `-B -S -O` stdout (byte-identical) | `--mutate` physical kills |
|---|---|---|---|
| [verify_howes_sylow_double_cosets.py](verify_howes_sylow_double_cosets.py) | `8734c1c4e8992b03...` | `638 B`, SHA-256 `743a60f036ec200f...` | `31/31` (`-B -S` / `-O` byte-identical, `0 B` stderr) |
| [verify_independent_howes_sylow.py](verify_independent_howes_sylow.py) | `2136bbe1103edbb8...` | `1237 B`, SHA-256 `807e84aa48346594...` | `29/29` (`-B -S` / `-O` byte-identical, `0 B` stderr) |

```bash
python -B -S verify_howes_sylow_double_cosets.py --mutate
python -B -S verify_independent_howes_sylow.py --mutate
```
