# Stable Commutator Length in Coxeter Groups and Extension from Parabolic Subgroups

**Shiwei Chen**<br>
Nanjing Tech University, Nanjing 211816, China<br>
[ORCID 0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X) | [zabc@njtech.edu.cn](mailto:zabc@njtech.edu.cn)<br>
December 19, 2026 | Version 1.0.0 | [MIT License](LICENSE)

[Read the paper](main.pdf) | [LaTeX source](main.tex) | [Exact examples](verify_certificates.py) | [Citation](CITATION.cff)

## Results

The paper studies when stable commutator length (scl) vanishes and how
it changes under inclusion of parabolic subgroups. The Coxeter diagram
has an edge for each pair of noncommuting generators.

| Result | Statement | Proof |
| --- | --- | --- |
| Theorem A | A computable gap for integral chains in each finite-rank Coxeter system, an exact cancellation criterion, parabolic positivity and gaps for stable torsion and reflection lengths | Sections 2-5 |
| Theorem B | Odd cycles give positive element scl of order 1/d in rank d, even on squares in the commutator subgroup. This order is sharp among right-angled Coxeter groups. | Section 6 |
| Theorem C | Homogeneous quasimorphisms on a finite-rank parabolic admit a bounded linear extension to any ambient rank. The defect bound depends only on the source diagram. | Sections 7-9 |
| Theorem D | Finite-index subgroups have an integral-chain gap with an affine correction. Triangle reflection groups have an absolute integral-chain gap of 1/1,720,320. | Sections 10-11 |

The odd cycles rule out one positive element gap for scl across all
right-angled Coxeter groups. The proof bounds the number of torsion factors
in a power. Those factors may require many reflections. The question of
a rank-independent stable reflection length gap remains open here, as do
rationality of stable reflection length in general and simultaneous bounded
linear extension from an arbitrary infinite-rank parabolic.

## Build the paper

The bibliography is included in the source. With Tectonic installed, run

```sh
tectonic main.tex
```

Alternatively, run pdfLaTeX twice to resolve references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

## Run the exact checks

The standalone Python program uses the standard library of Python 3.9 or
later. It reads no data files and writes no output files. Run it from the
repository directory.

```sh
python -B verify_certificates.py
```

The program prints 17 named groups of results after checking the expected
counts and values. The computations use integers, finite rings and rational
intervals. They illustrate finite cases of the proofs. They do not compute
an optimum for scl or establish the universal theorems by enumeration.

- The six-generator example uses both reduced reflection matrices and
  reduced root lines. The adjacent-pair count gives a lower bound of
  1/120 for scl of abc. The separate disjoint count with a longer pattern
  has value 1/12 on abc and supplies the weaker test bound 1/8640.
- The triangle computation uses the cubic relation for twice the cosine
  of pi/7. It also tests an external wall and a reversible Coxeter word.
- Other checks cover affine shears, finite group averages on a translation
  lattice, signed weights, competing tree periods, gates, projection
  cancellation, and the constants in the geometric estimates.
- For each odd rank from 5 through 61 the program reduces the deletion
  identity in the group, checks the two-involution factorizations and the
  parity obstruction, and checks that the next longer window fails.

| Invocation | Expected exit | Meaning |
| --- | --- | --- |
| `python -B verify_certificates.py` | 0 | All exact checks pass |
| `python -O verify_certificates.py` | 1 | Optimized execution disables assertions and is rejected |
| `python -B verify_certificates.py --mutate` | 1 | A substituted affine translation and an enlarged odd-cycle window fail their intended assertions |
| `python -B verify_certificates.py --unknown` | 2 | Invalid command line |

## Integrity and citation

[SHA256SUMS.txt](SHA256SUMS.txt) covers every distributed file except the
manifest itself. Check the original files before rebuilding the PDF, since
PDF timestamps and engine versions can change its digest.

```sh
sha256sum -c SHA256SUMS.txt
```

Please cite Shiwei Chen, *Stable Commutator Length in Coxeter Groups and
Extension from Parabolic Subgroups*, manuscript, December 19, 2026.
Machine-readable metadata are in [CITATION.cff](CITATION.cff).
