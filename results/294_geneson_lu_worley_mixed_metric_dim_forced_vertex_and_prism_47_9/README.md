# Forced-Vertex Exclusion and Even-Prism Asymptotic Lower Bound $\liminf \ge 47/9 > 5$ for Mixed Probabilistic Metric Dimension (Geneson-Lu-Worley `arXiv:2612.35538v1`, Conjecture 8.1)

## Target Problem & Exact Scope

**Jesse Geneson, Haojun Lu, and Kyle Worley (*Probabilistic metric dimension of graphs*, `arXiv:2612.35538v1` [`math.CO`], pp. 6, 11, 29, Theorems 3.1 & 4.7, Conjecture 8.1)**:
Under **independent with-replacement** uniform vertex sampling, Conjecture 8.1 asks whether cycles $C_n$ (asymptotic expectation $5$) minimize the expected mixed resolving time among all connected non-path graphs of order $n$.

*(Exact scope & boundary: We explicitly maintain the paper's **with-replacement** sampling model (where $N_k$ bad $k$-sets contribute $\sum_{k=0}^{n-1} \frac{n}{n-k} N_k / \binom{n}{k}$ due to the waiting time $n/(n-k)$ for a new vertex, NOT the without-replacement formula), credit Theorems 3.1 & 4.7 for the path/cycle closed forms and limit $5$, and establish three rigorous partial results toward Conjecture 8.1: (1) a short direct proof that every connected non-path graph requires at least $3$ vertices for mixed resolving; (2) **forced-vertex exclusion**: any graph having an edge whose strict half-space on one side is a single vertex $v$ has expectation $\ge n$, excluding all such graphs from minimizing for $n \ge 6$; and (3) **even prisms $C_{2r} \square K_2$**: via exact coordinate independence under with-replacement sampling and Fatou's lemma, $\liminf_{r \to \infty} \mathbb{E}[\tau(C_{2r} \square K_2)] \ge 47/9 > 5$, so all sufficiently large even prisms are strictly worse than $C_{4r}$. Conjecture 8.1 for general graphs remains open.)*

## Proof Highlights

1. **Non-paths need $\ge 3$ vertices**: If $\{a, b\}$ is a mixed resolving set, every edge $uv$ must have one endpoint strictly closer to $a$ and the other strictly closer to $b$ (else the edge is equidistant with one endpoint). Hence $d(a, x) + d(b, x)$ is constant along every edge and therefore across the connected graph, so $d(a, x)$ uniquely determines $d(b, x)$ and each distance layer from $a$ has size at most $1$—forcing $G$ to be a path.
2. **Forced-vertex exclusion**: If an edge $e = uv$ has $\{x : d(x, u) < d(x, v)\} = \{u\}$, any vertex subset omitting $u$ fails to distinguish $e$ from $v$, so the stopping time is at least the waiting time to sample $u$, giving $\mathbb{E}[\tau] \ge n$ (strictly exceeding the cycle value for all $n \ge 6$).
3. **Even prism asymptotic lower bound $47/9 > 5$**:
   To mixed-resolve $C_{2r} \square K_2$, a sampled vertex set must mixed-resolve the $C_{2r}$ projection and must hit both $K_2$ layers (vertices and edges in the same layer carry identical layer offsets). Under independent with-replacement sampling for $k$ rounds, the $C_{2r}$ and $K_2$ coordinate sequences are **strictly independent**. For fixed $k \ge 3$ as $r \to \infty$, coordinate collisions and antipodal ties have probability $o(1)$; all $k$ points falling in a single semicircle has limit probability $k \cdot 2^{1-k}$ (counted from the unique point immediately following the gap of length $\ge r$), while all $k$ falling in one layer has probability $2^{1-k}$. By inclusion-exclusion on these two independent failure events and Fatou's lemma on finite tail truncations (with $k < 3$ contributing $3$),
   $$\liminf_{r \to \infty} \mathbb{E}[\tau(C_{2r} \square K_2)] \ge 3 + \sum_{k=3}^{\infty} \left(2^{1-k} + k\,2^{1-k} - k\,4^{1-k}\right) = 3 + \frac{1}{2} + 2 - \frac{5}{18} = \frac{47}{9} > 5. \quad \square$$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `c3f31d24669e`, `2026-12-25T09:39:59Z`, `POSE_ONLY_WATCH`)**: Conjecture 8.1 is tracked as an open problem on `IsItSolved` (`posed-7000`, `2026-12-23`, `status: open`, `0` claims) with zero prior competing bounds on forced-vertex graphs or even prisms $C_{2r} \square K_2$ (`47/9 > 5`), and none in the authors' companion Lean repository (`Lst0621/prob_metric_dim_proof`, updated `2026-12-26T20:32:44Z`). Subsequent `WorldResearchState` entries by Zixuan He (`WRS-P013004` and `WRS-P012932`, dated `2026-12-27`, post-dating our commit) address Questions 8.4 and 8.5 rather than Conjecture 8.1.

## Independent Zero-Float Verification

`verify_geneson_mixed_prism_47_9.py` computes exact BFS vertex-and-edge distance signatures from scratch for cycles $C_4, \dots, C_9$ (matching both the exact with-replacement closed formula and $N_k = n\binom{\lfloor(n-1)/2\rfloor}{k-1}$ for $k \ge 3$), certifies $N_3(Q_3) = 48$ out of $\binom{8}{3} = 56$ triples on the 3-cube $Q_3 = C_4 \square K_2$, verifies the exact rational series sum $3 + 1/2 + 2 - 5/18 = 47/9 > 5$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. J. Geneson, H. Lu, and K. Worley, *Probabilistic metric dimension of graphs*, `arXiv:2612.35538v1` [`math.CO`] (20 Dec 2026), pp. 6, 11, 29, Theorems 3.1 & 4.7 and Conjecture 8.1 (building on K. Worley, *Probabilistic Metric Dimension*, M.A. Thesis, San Jose State University, Spring 2026, DOI `10.31979/etd.r9xt-vmyn`).
