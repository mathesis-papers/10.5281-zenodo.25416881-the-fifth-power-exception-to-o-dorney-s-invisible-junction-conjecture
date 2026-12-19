# The fifth-power exception to O'Dorney's invisible-junction conjecture

Haobo Ma and Wenlin Zhang. Licensed under CC BY 4.0.

Build `note.tex` with `tectonic note.tex` (Tectonic 0.17.0), or run `pdflatex note.tex` twice. The text uses Latin Modern, the AMS packages, geometry, booktabs, array, hyperref and xurl. The bibliography is inline.

Run `python3 verify.py` with SymPy 1.14.0. It forms the junction determinants as integer polynomials, computes their admissible rational roots for every `2 <= k <= 20` and `1 <= i < k`, and evaluates the ordinary determinants for three specified recurrence/exponent pairs. Arithmetic is exact.

The note gives written proofs of the one-entry identities, the univariate reduction, nonvanishing for negative second coefficient, and the classification through exponent five. The pinned Lean declaration linked in the note proves the negation of O'Dorney's determinant implication using the witness `(a,b,k,i) = (3,3,5,4)`. The continued-fraction conclusions assume O'Dorney's Exercises 4.1 and 4.6, stated without proof in arXiv:2611.01029v1, pp. 15–16.

The admissible triples (k,i,b/a²) are (4,3,1) and (5,4,1/3). The SHA-256 of the UTF-8 output of `python3 verify.py` with LF line endings is `4de4813f4ef528191c2d307f27b6712e3531aa7021eb0f8b2d136187e531fd48`.
