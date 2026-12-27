# Universal Order–Packing–Domination Linear Law and All-Order Minimum Order 7k − 4 for Maximal Outerplanar Graphs

## Overview

This directory establishes a universal linear inequality linking order, distance-two packing number, and domination number for every maximal outerplanar graph on at least three vertices, unconditionally closing the all-order minimum-order question for extremal domination-to-packing ratio graphs.

- **Theorem 1 (Universal Linear Law and Strict Ratio Bound)**:
  For every maximal outerplanar graph \(G\) on \(n = |V(G)| \ge 3\) vertices other than the six-vertex sun \(S\),
  \[
  4\gamma(G) \le n + \rho(G), \qquad \gamma(G) \le 2\rho(G) - 1,
  \]
  where \(\gamma(G)\) is the domination number and \(\rho(G)\) is the distance-two packing number. For \(S\) (the unique exception with \(n \ge 3\)), \(n + \rho - 4\gamma = -1\) and \(2\rho - \gamma = 0\).
- **Theorem 2 (All-Order Minimum Order \(n_{\min}(k) = 7k - 4\))**:
  For every integer \(k \ge 2\),
  \[
  \min\{\, |V(G)| : G \text{ maximal outerplanar},\ \rho(G) = k,\ \gamma(G) = 2k - 1 \,\} = 7k - 4.
  \]
  Since \(k \ge 2\) excludes \(S\) (\(\rho(S) = 1\)), the lower bound follows directly from \(4\gamma \le n + \rho\) without even invoking the strict ratio bound, matching the explicit \((7k-4)\)-vertex ear-insertion family for every \(k \ge 2\).
- **Paper-Checkable One-Sided Max-Plus Certificate and Exact Equality Grammar**:
  By combining 7 monotone-guarantee domination boundary coordinates with 6 exact max-plus packing coordinates (preserving distance-3 deep-packing optimality booleans), the 232-state exact boundary closure is compressed via coordinatewise partial-order pruning to a self-contained finite induction certificate printed in full in `proof.md`: only **9 large-order templates** (22 letters, 484 pairs / 20,328 inequalities) for \(4\gamma \le n + \rho\), and **18 large-order templates** (31 letters, 961 pairs / 40,362 inequalities) for \(\gamma \le 2\rho - 1\). Section 6 additionally provides an exact zero-slack rooted dual-parse grammar characterizing all equality graphs, verified against full subset enumeration of all 6,917 labeled polygon triangulations for \(n = 3, \ldots, 11\).
- **Attribution**:
  The strict ratio bound \(\gamma \le 2\rho - 1\) (outside \(S\)) was previously reported in Z. He's DataCite abstract (`zenodo.24665873`) and a public certificate (`FlareZ123/sniper`); the \((7k-4)\)-vertex extremal family, small-order cases \(k=2,3,4\), and order-17 census (15 graphs) are due to R. Shankar (`zenodo.25669282`). Earlier ear-count and essential-pair bounds (Campos–Wakabayashi 2013, Tokunaga 2013, Plummer–Ye–Zha 2019/2020) are explicitly distinguished via a 9-vertex separating graph where \(4\gamma \le n + \rho\) yields a strictly tighter integer bound. The universal linear law \(4\gamma \le n + \rho\), the all-order lower bound \(n_{\min}(k) \ge 7k - 4\), the compact 9-template certificate, and the exact equality grammar are established here.

## Files

- `proof.md`: Complete, self-contained mathematical proof with all Tables I–III printed in full.
- `verify_mop_linear_law_4gamma_and_7k4.py`: Zero-float, pure Python 3.9 standard-library verification companion (independent closure of all 232 states and 53,824 transitions, check of all 484 + 961 template pairs, exact subset enumeration of all 6,917 triangulations for \(n \le 11\), extremal family verification for \(k = 2, \ldots, 10\), and 32 physical source-code mutations verified in both `-B -S` and `-B -S -O` modes).

## Verification

```bash
python -B -S verify_mop_linear_law_4gamma_and_7k4.py
python -B -S -O verify_mop_linear_law_4gamma_and_7k4.py
python -B -S verify_mop_linear_law_4gamma_and_7k4.py --mutate
python -B -S -O verify_mop_linear_law_4gamma_and_7k4.py --mutate
```
