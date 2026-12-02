A Rational Certificate above 0.6 for Fractional Fully Online Matching
===================================================================
Anonymous
SUSTech
Verification draft: December 2, 2026

The manuscript gives an explicit rational certificate for the deterministic
fractional algorithm it defines. Its target is 30003/50000 = 0.60006.
The certified lower bound after interpolation losses is
61446290738567/102400000000000 = 0.600061432993818359375.

This is a draft for author verification. It does not claim the first result
above 0.6: the 2022 Tang--Zhang preprint already reports a numerical objective
above 0.6 without enough digits for comparison. It also does not determine
the optimal competitive ratio or certify a floating-point online implementation.

Files
-----
manuscript.tex                 Complete English manuscript
manuscript.pdf                 Compiled review copy
references.bib                 Version-specific references
artifact/pricing_certificate.data.json
                               The fixed rational witness
artifact/verify_certificate.py  Compact exact integer verifier
artifact/independent_audit.py   Separate Fraction/Bernstein implementation
artifact/negative_controls.py  Rejection checks for both verifiers
artifact/discover_certificate.py
                               Optional floating-point discovery program
artifact/*_report.json         Recorded verification results
artifact/requirements_discovery.txt
                               Optional discovery dependencies
review_notes.txt               Scope and review guide
manifest.json                  SHA-256 hashes for the delivered files

Verification
------------
Python 3.10+ is sufficient. Verification uses only the standard library.
Run from the directory containing this README:

  python artifact/verify_certificate.py
  python artifact/independent_audit.py --report audit.json
  python artifact/negative_controls.py

Both verifiers are also valid with python -O. They use explicit error checks.
The second implementation also checks 6400 interpolation-error polynomials
and all 5604741 original feasible grid quadruples.
The negative controls run both normal and optimized interpreters, for a
total of eight required rejections.

Expected certificate digest (64 hexadecimal characters):
  5e76e1e366837e0fdad358cf0c29cd0ca1e25c09b8490ad3408c617ca95f79fa

Expected finite checks:
  phi1_count = 3401
  psi_count = 187001
  proven_minimum = 61446290738567/102400000000000
  margin_above_target = 146738567/102400000000000

No solver, network, NumPy, or SciPy is needed to verify the witness.
Verification checks a finite numerical witness. The analytic arguments in
Sections 3--6 connect that witness to a guarantee on all input sequences.

Optional discovery
------------------
NumPy 2.3.5 and SciPy 1.16.3 were used to check the included discovery
program's small-grid execution in this environment. These version numbers
do not retroactively identify the environment of the original discovery.

  python -m pip install -r artifact/requirements_discovery.txt
  python artifact/discover_certificate.py --n 80 --out candidate.json
  python artifact/verify_certificate.py candidate.json
  python artifact/independent_audit.py candidate.json

The discovery stage is not trusted. Solver warnings about passing the
threads option to HiGHS are informational. A candidate may fail exact
verification, and a successful solve can produce a different table from
the distributed witness. Only a verified table carries a guarantee.

The n=80 search can take several minutes. The delivered witness is already
fixed, so rerunning optimization is unnecessary for reproducing the theorem.

Building the paper
------------------
Use Tectonic:

  tectonic manuscript.tex

or standard LaTeX:

  pdflatex manuscript.tex
  bibtex manuscript
  pdflatex manuscript.tex
  pdflatex manuscript.tex

The paper uses standard LaTeX packages. A first Tectonic build may download
macros and fonts via HTTPS. An optional TECTONIC_CACHE_DIR environment
variable can place its cache in a writable local directory.
No document content needs to be uploaded to compile the paper locally.

Verification status
-------------------
The draft and its checks were prepared with AI assistance in one assistant
session. Independent implementation means separate code and arithmetic
routes; it does not mean an external peer review or a Lean/Coq formal proof.
