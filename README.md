# Computational Verification for the Minimum Non-Self-Centrality Number of Trees

This repository contains the Python script used to independently check the mathematical results in the manuscript **“Minimum Non-Self-Centrality Number of Trees with Given Order and Number of Leaves: Extremal Trees and Stability.”**

**Author:** Thu-Huong Nguyen  
**Affiliation:** Faculty of Mathematics and Informatics, Teacher College, Can Tho University, Vietnam  
**Contact:** nthuong@ctu.edu.vn

## Repository contents

- `verify_all.py` — verifies algebraic identities, the greedy-packing result, the extremal-tree characterization, and the stability bounds.

## Requirements

- Python 3
- [NetworkX](https://networkx.org/)

The script uses only the Python standard library and NetworkX. Install NetworkX with:

```bash
python3 -m pip install networkx
```

## How to run

Clone the repository and run the verification script:

```bash
git clone https://github.com/nthuongctuvn/dml-paper.git
cd dml-paper
python3 verify_all.py
```

The default settings check algebraic identities and dynamic-programming states for orders up to `n = 60`, and exhaustively enumerate nonisomorphic trees up to `n = 15`.

To specify the ranges explicitly, use:

```bash
python3 verify_all.py --max-n 60 --trees-up-to 15
```

You can change these limits; increasing `--trees-up-to` may substantially increase running time because the number of nonisomorphic trees grows quickly.

## What is verified?

The program performs **exact-integer computations** to check:

1. **Algebraic identities and greedy packing:** formulas for the greedy cost function, the identity `F(n,p) = min(G(1), G(2))`, and the uniqueness of the optimal greedy sequence using dynamic programming.
2. **Main extremal theorem:** direct computation of the non-self-centrality number from vertex eccentricities and comparison with the proposed minimum `F(n,p)`.
3. **Equality cases:** the number of extremal trees and their isomorphism classes, compared with the predicted balanced-spider and double-spider families.
4. **Stability results:** the center-level cut formula, exact defect decomposition, stability inequality, near-minimizer bounds, and a sharpness example.

The exhaustive tree checks use `networkx.nonisomorphic_trees(n)` for every order from `3` through `15`.

## Expected output

With the default settings, the script produces:

```text
PASS: exact-integer verification (not a proof)
Algebra/unique-greedy DP states: 68440
Linear-separation inequalities checked: 1043710
Nonisomorphic trees: 13186
(n,p) classes: 91; extremal isomorphism classes: 126
Nontrivial sharp stability examples: 115
PASS: equality iff, isomorphism classes, stability, and near-minimizer corollaries
```

A `PASS` message means that all checks within the selected finite ranges succeeded. If a check fails, the script raises an assertion error identifying the failed condition.

## Important note

**Finite computational verification is not a mathematical proof.** The script provides independent checks and reproducible supporting evidence. The general statements are established by the mathematical proofs in the manuscript.
