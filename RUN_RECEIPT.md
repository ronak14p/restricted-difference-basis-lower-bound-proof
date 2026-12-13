# Verification receipt

December 13, 2026 · Python 3.14.8

Both programs ran from the repository root against `certificates/witness.json` with assertions enabled. All 33 deliberately corrupted inputs were rejected.

## Primary replay

Exit code 0. Rejected 15 of 15 negative controls.

```text
$ python3 -B verify_primary.py
PASS small spans, Fourier constants and 128 Bernstein cells
PASS historical spans 4064 4713 5416 6166
PASS support kernels and 360^2/49109 unrestricted witness
REJECT 1
REJECT 2
REJECT 3
REJECT 4
REJECT 5
REJECT 6
REJECT 7
REJECT 8
REJECT 9
REJECT 10
REJECT 11
REJECT 12
REJECT 13
REJECT 14
REJECT 15
PASS restricted |A|^2 > 243471 n / 100000
```

## Independent replay

Exit code 0. Rejected 18 of 18 negative controls.

```text
$ python3 -B verify_independent.py
PASS finite cutoffs and trig bounds
PASS adaptive cells 351
PASS historical cyclic and interval witnesses
PASS direct kernel grid and modular bitsets
REJECT displaced mark 1
REJECT displaced mark 2
REJECT displaced mark 3
REJECT displaced mark 4
REJECT displaced mark 5
REJECT displaced mark 6
REJECT displaced mark 7
REJECT displaced mark 8
REJECT displaced mark 9
REJECT displaced mark 10
REJECT displaced mark 11
REJECT displaced mark 12
REJECT lowered kernel 0
REJECT lowered kernel 70
REJECT lowered kernel 120
REJECT lowered kernel 180
REJECT lowered kernel 280
REJECT lowered kernel 400
PASS 243471/100000 restricted, 129600/49109 unrestricted upper
```

## Manuscript checks

Chromium rendered the manuscript with KaTeX 0.16.11. The PDF has seven US Letter pages. Text extraction and renderer checks found no raw LaTeX or KaTeX errors. All seven pages were inspected as 130 dpi PNGs.

The computations certify finite checks only. See the manuscript for the analytic proof. To check file integrity, run `sha256sum -c SHA256SUMS.txt`.
