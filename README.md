# Norms on low-degree hypersurfaces over function fields of p-adic curves

Qian Peng and Peiwei Wu  
Preprint, December 28, 2026  
Corresponding author: Qian Peng <qianpeng@student.unimelb.edu.au>

For a hypersurface of degree at most its ambient projective dimension,
Theorem 1 proves that norms from fields carrying a point generate the
second Milnor K-group. The result holds over every finite extension of
the function field of a p-adic curve. Theorem 2 gives the cyclic descent
step for projective schemes, including when the constant extension is
wildly ramified.

## Build the paper

Run the following command from the directory containing `main.tex`.

```sh
tectonic main.tex
```

The output is `main.pdf`. The source includes the bibliography and
requires no separate bibliography processor. Tectonic may download
standard TeX resources on its first run.

## Run the finite checks

Use Python 3.8 or later. The verifier uses only the standard library,
reads no input files and requires no network access.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

A successful run prints 20 counters followed by `PASS` and exits with
status 0. A failed identity raises an exception and stops the run.
Each counter records the number of cases in one test. A single case may
include several assertions.

| Part of the argument | Finite checks |
| --- | --- |
| Hypersurface descent | Euler characteristic recurrence and common prime divisors |
| Residues and transfers | Quadratic norms, Steinberg relations, projection formulas and the signed two-stage degree rule |
| Cyclic extensions | Augmentation sequences, normalized cochains, Sylow conjugation and Frobenius actions |
| Fixed graphs | Restrictions, dual potentials, contraction of edges and routing on exceptional fibres |
| Monomial valuations | Primitive rays, exponent and slope maps, and integrals with vertical or horizontal endpoints |

Section 6 gives the enumeration ranges. The checks use exact arithmetic
and exercise finite examples. The arguments for arithmetic duality,
tame transfer and the real interval of valuations are given in the paper.

## Citation

Qian Peng and Peiwei Wu. *Norms on low-degree hypersurfaces over function
fields of p-adic curves*. Preprint, December 28, 2026.

`CITATION.cff` gives the preferred citation for the program and
`.zenodo.json` describes the preprint.
