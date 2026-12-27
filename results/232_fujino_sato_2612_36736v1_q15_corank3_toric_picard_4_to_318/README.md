# Elementary Contractions for All Corank-3 Complete Simplicial Toric Varieties ($4 \le \rho_{\min} \le 318$) and Strictly Convex Post-Flip Height Certificate (Fujino-Sato `arXiv:2612.36736v1`, Question 1.5)

## Target Problem & Exact Scope

**Osamu Fujino and Hiroshi Sato (`arXiv:2612.36736v1`, §1, Question 1.5 on p. 3 & §2, Proposition 2.2 on p. 4)** and **Miguel Azaola and Francisco Santos (*Discrete Comput. Geom.* **23**(4), 2000, pp. 489–536, Corollary 3.10, DOI: `10.1007/s004540010013`)**:

Question 1.5 of `arXiv:2612.36736v1` asks for the minimal Picard number $\rho_{\min}$ of a complete $\mathbb{Q}$-factorial (equivalently simplicial) toric variety admitting **no** elementary (relative Picard number $1$) contraction, given their explicit example with $\rho = 318$ (and $\rho \le 2$ being projective by `arXiv:2603.24965`, Remark 1.6).

*(Exact scope & boundary: We prove unconditionally that every complete simplicial toric variety of Picard number $\rho = 3$ (corank $3$, $n + 3$ rays) admits an elementary contraction, yielding $4 \le \rho_{\min} \le 318$. This does not determine whether $\rho_{\min} = 4$ or rule out intermediate values $4 \dots 317$. We also exhibit an explicit 6-ray, 8-cone non-projective 3D fan where a single flip produces a projective fan and supply a verified strictly convex support height `(4, 3, 3, 4, 3, 3)`—contrasted against the non-convex indicator test vector `(1, 0, 0, 1, 0, 0)` whose outer-ray margins range from `-3` to `+15`; note that neither this 6-ray witness fan nor `(1, 0, 0, 1, 0, 0)` appears in `arXiv:2612.36736v1`.)*

## Main Theorem

Every complete simplicial toric variety $X(\Sigma)$ of Picard number $\rho(X) = 3$ admits an elementary contraction of relative Picard number $1$. Combined with the $\rho = 318$ example of `arXiv:2612.36736v1`,
$$4 \le \rho_{\min} \le 318.$$

## Proof Summary

1. **Existence of a Bistellar Flip via Flip-Graph Connectivity**: A complete simplicial fan $\Sigma$ with $\rho = 3$ has $n + 3$ rays positively spanning $\mathbb{R}^n$ (corank $3$). If $\Sigma$ is projective, any extremal ray of the Kleiman-Mori cone gives an elementary contraction. If $\Sigma$ is non-projective, it corresponds to a non-regular triangulation of the ray configuration. Slightly perturbing unit ray vectors radially yields a simplicial polytope containing the origin whose boundary fan is a regular triangulation (without losing any ray), so the flip graph contains at least two vertices. By Miguel Azaola and Francisco Santos (*Discrete Comput. Geom.* **23**(4), 2000, Corollary 3.10), the flip graph of every corank-$3$ vector configuration is connected, so $\Sigma$ admits at least one valid bistellar flip to another triangulation on the same support.
2. **Pseudomanifold Link Equality & FS Proposition 2.2**: Let the flip replace $T^+$ by $T^-$ along circuit $(P, M)$ (positive part $P$, negative part $M$). Both sides are nonempty (since the support is fixed) and $|P| \ge 2$ (else a used ray $p \in P$ lies in the relative interior of $\operatorname{cone}(M)$). The old maximal cones $M \cup (P \setminus \{p\})$ share a common link $L$ inside $\operatorname{lk}_\Sigma(M)$. Since $\partial \Delta(P) * L$ is a closed sphere of the exact same dimension $n - |M| - 1$ inside the sphere $\operatorname{lk}_\Sigma(M)$, connectedness of facet adjacency forces $\operatorname{lk}_\Sigma(M) = \partial \Delta(P) * L$. Hence every face disjoint from $P \cup M$ extending $M$ lies in $L$, satisfying Fujino-Sato Proposition 2.2(ii) and yielding an elementary contraction of relative Picard number $1$.
3. **Explicit 6-Ray Non-Projective Witness & Strictly Convex Height Repair**: For the 6-ray, 8-cone 3D fan with volumes `[9, 9, 6, 6, 6, 6, 6, 6]`, three cyclic wall inequalities contradict projectivity. Flipping coplanar wall `(1, 4)` to `(2, 6)` makes the fan projective: testing all 24 outer-ray margins $s(T, j) = |\det T|[h_j - \ell_T(v_j)]$ rejects `(1, 0, 0, 1, 0, 0)` (minimum `-3`, maximum `+15`) and certifies `(4, 3, 3, 4, 3, 3)` with all 24 margins strictly $\ge +6$.

## Independent Zero-Float Verification

`verify_fujino_sato_corank3_toric_fan.py` computes exact fraction-free Bareiss determinants for all 8 cones (`[9, 9, 6, 6, 6, 6, 6, 6]`), executes the `(1, 4) -> (2, 6)` bistellar flip, verifies all 24 outer-ray convexity margins for both the rejected height `(1, 0, 0, 1, 0, 0)` (min `-3`) and repaired strictly convex height `(4, 3, 3, 4, 3, 3)` (min `+6`), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_fujino_sato_corank3_toric_fan.py
python -B -S -O verify_fujino_sato_corank3_toric_fan.py
```

## Priority & Attribution Note

- **Bibliographic erratum & source AI disclosure**: An earlier version of this README misdated Azaola–Santos Corollary 3.10 to 2002; Corollary 3.10 (flip-graph connectivity for corank-$3$ configurations) appears in **Miguel Azaola and Francisco Santos (2000)**, *Discrete & Computational Geometry* **23**(4):489–536 (`10.1007/s004540010013`), not their 2002 *DCG* **27**(1) paper. Note that `arXiv:2612.36736v1` (p. 3, Acknowledgments) discloses author use of ChatGPT (OpenAI) in developing arguments, checking references, and writing verification code (`10.5281/zenodo.24989218`). Verified `0/15` external mathematical collisions at commit `5abefb2a` (`2026-12-25T07:57:53Z`).

## References

1. Osamu Fujino and Hiroshi Sato, *A complete sevenfold without elementary contractions*, `arXiv:2612.36736v1` (2026), Question 1.5 (p. 3) and Proposition 2.2 (p. 4); verification code: DOI `10.5281/zenodo.24989218`.
2. Miguel Azaola and Francisco Santos, *The Graph of Triangulations of a Point Configuration with $d + 4$ Vertices Is $3$-Connected*, Discrete & Computational Geometry **23** (2000), no. 4, 489–536, DOI: `10.1007/s004540010013` (Corollary 3.10).
3. Osamu Fujino and Hiroshi Sato, `arXiv:2603.24965` (Remark 1.6) & `arXiv:2612.36123v1` (2026).
4. Peter Kleinschmidt, *A classification of toric varieties with few generators*, Aequationes Mathematicae **35** (1988), no. 2–3, 254–266, DOI: `10.1007/BF01830946`.
5. David A. Cox, John B. Little, and Henry K. Schenck, *Toric Varieties*, Graduate Studies in Mathematics **124**, AMS, 2011, DOI: `10.1090/gsm/124` (Theorem 11.4.8).
