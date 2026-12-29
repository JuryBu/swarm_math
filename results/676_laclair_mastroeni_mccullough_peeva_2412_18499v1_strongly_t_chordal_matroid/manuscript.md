# A nine-point strongly T-chordal matroid without a modular line

**Abstract.** We give a simple rank-three matroid representable over the field of four elements that admits a strong elimination order in the sense of LaClair, Mastroeni, McCullough, and Peeva, but has no modular coatom. This answers their Open Problem 5.5 in the negative. Both halves of the example can be checked on fourteen lines without enumerating orders.

## The construction

Write $ijk$ for the set of points with those labels. On $E=\{0,1,\ldots,8\}$ take the following complete list of lines, including the two-point lines:
    
| | | | |
|---|---|---|---|
| 0167 | 023 | 1245 | 138 |
| 048 | 346 | 05 | 357 |
| 268 | 56 | 27 | 47 |
| 58 | 78 | | |

Each pair appears exactly once. These data define a simple rank-three matroid: declare all sets of cardinality at most two independent, together with precisely the triples not contained in a listed line. To check augmentation, only a pair and an independent triple need attention. The triple cannot lie in the unique line of the pair, so some element augments it. The triple 012 has rank three.

There is also a vector realization. In the order $0,1,\ldots,8$ take as columns the following vectors over $\mathbb F_2[a]/(a^2+a+1)$:
    
$$
(1,0,0),\ (0,1,0),\ (0,0,1),\ (1,0,1),\ (0,1,1),\
(0,1,a),\ (1,1,0),\ (a,1,0),\ (1,1,1).
$$

Their collinearities give the displayed list. In particular $0,1,2,3,4,6,8$ restrict to a Fano plane. The abstract line construction does not require the representation.

## A one-triangle certificate for the order

Use $0\succ1\succ2\succ3\succ4\succ5\succ6\succ7\succ8$. A pair is called clean here if no third point of its line exceeds the lesser member. Thus the clean pairs are obtained simply by retaining the two highest points of each line. List, for each point $j$, its higher-labeled-in-the-order clean neighbors (the entries in the second row all have smaller *numerical* labels):
    
| $j$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| higher neighbors | none | 0 | 0,1 | 1 | 0,3 | 0,3 | 2,5 | 2,4 | 5,7 |

The only graph triangle is 012. Indeed, after vertex 2, none of the listed higher-neighbor pairs is itself an edge.

By Definition 3.8 of [1], for each circuit $C$ of size at least four and each $i\in C$ other than its minimum, the requirement is a triple circuit consisting of two members $u,v$ of $C-\{i\}$ and a witness $w\succ\min(u,v)$. In a simple rank-three matroid all such $C$ have size four. If $C-\{i\}$ offered no witness it would be a clean triangle, hence 012. But any fourth point is smaller than all of 012, so $i$ would be the minimum, the one deletion exempted by the definition. This proves strong T-chordality. The witness is outside $C$ automatically, by minimal dependence.

## The modular obstruction

In a simple rank-three matroid a line is modular exactly when it meets every other line: for distinct lines their join has rank three, and equality in the modular rank identity requires their intersection to have rank one. Here each line has a disjoint mate:

| line | mate | line | mate |
|---|---|---|---|
| 0167 | 58 | 023 | 56 |
| 1245 | 78 | 138 | 05 |
| 048 | 357 | 346 | 05 |
| 05 | 138 | 357 | 048 |
| 268 | 05 | 56 | 023 |
| 27 | 138 | 47 | 023 |
| 58 | 0167 | 78 | 023 |

Consequently there is no modular line, hence no maximal chain of modular flats. The characteristic polynomial, computed from the line sizes, is $(t-1)(t-4)^2$: factorization alone would miss the obstruction.

All simple matroids of rank at most two are supersolvable. Failure therefore starts at the smallest possible rank above two, and persists in every higher rank by adjoining coloops. Indeed the circuits are unchanged, whereas projecting a maximal modular chain in the product with a Boolean lattice onto the original factor, and removing repetitions, would yield a maximal modular chain there.

## Reference

[1] A. LaClair, M. Mastroeni, J. McCullough and I. Peeva, “Koszul graded Möbius algebras and strongly chordal graphs,” *Selecta Mathematica (N.S.)* **31**, article 29 (2025). [Published article](https://doi.org/10.1007/s00029-025-01029-6); [preprint](https://arxiv.org/abs/2412.18499).
