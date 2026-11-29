# Computations for the combined summer report

Run the computations in a fresh directory with Python 3 and SymPy, plus
SageMath and a registered SageMath Jupyter kernel. The notebook executor
uses nbformat, nbclient and jupyter_client in Sage's Python environment.

```sh
./computations/run_all.sh /path/to/new-run
```

The same script can be invoked from the original project's
`computations/combined_report/` directory. It copies its programs, input
data and notebooks into the chosen directory. Shell commands for the
individual experiments are in `run_all.sh`; run them from the root of an
isolated copy to preserve the executed outputs. To select a kernel explicitly,
run `sage -python computations/execute_notebooks.py --kernel NAME` in that copy.

## Executed notebooks

| Notebook | Exact calculations |
| --- | --- |
| `path_coefficients.ipynb` | Path coefficients, the original root-direction audit, extremal formulas, lattice counts and the published eight-vertex Dyck-graph counterexample |
| `path_inequalities.ipynb` | Alternating-component counts in 120 binary slices, 43 gap counts, algebraic root isolation for the $P_7$ specialization, and the $P_{13}$ Hessian |
| `circular_saturation.ipynb` | Circular input enumeration, saturation through six vertices, the inferred crash input and a nonsaturated claw control |

The notebooks were executed using SageMath 10.8. The Python runs used
Python 3.13.2 and the slice and certificate checks used SymPy 1.14.0.

## Exact searches and certificates

- `audit.py` computes coefficients by inclusion–exclusion through 25
  vertices, checks maximal-class formulas on small paths and cycles,
  verifies lattice counts and rechecks the 1,616 entries in the archived
  saturation log.
- `path_inequality_attempt.py` extends the exhaustive coefficient comparisons
  through 50 vertices, tests binary slices through 45 by exact rational
  root isolation, checks randomly sampled directions using seed 224224,
  and enumerates the two path counterexamples. It checks the inequality
  after scaling each coefficient by its factorial normalization.
- `path_positive_recurrence.py` uses Stanley's generating function for an
  independent positive recurrence. It checks paths through 1000, 200, 120
  and 80 vertices for at most 3, 4, 5 and 6 colours, respectively.
- `path_attempt_certificates.py` verifies the gap formulas on all partitions
  of $B=2,\ldots,30$, the algebra in the two-gap proof, and the integer
  Sturm chain for $P_7$.
- `antidiagonal_unimodality.py` gives the finite certificate for the two
  antidiagonal proofs. `antidiagonal_closed_formula.py` checks the exact
  identities and constants used by the second proof.
- `sage_audit.py` tests all 2,123 circular area sequences of lengths 1
  through 6 with exact polyhedra and compares the coefficients to stable
  partition counts.
- `check_oeis_snapshot.py` rechecks 78 archived terms using the report
  formulas. `inputs/oeis_verification.json` records the original sources
  and retrieval dates.

The rerun outputs are in `results/`. The search domains overlap.
`historical_august21.py` is included for provenance. The exact circular
audit and notebook reproduce the relevant checks without LattE.
