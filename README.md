# The strong Kato–Kuzumaki property C₁² for function fields of p-adic curves

Qian Peng and Peiwei Wu  
Preprint, December 28, 2026  
Qian Peng is the corresponding author (qianpeng@student.unimelb.edu.au).

The [original preprint](https://doi.org/10.5281/zenodo.25698320) establishes
norm generation for low-degree hypersurfaces. The manuscript here proves
the strong property and determines sharp bounds for hypersurfaces and
systems of equations.

## Results

Let $F$ be the function field of a curve over a finite extension of
$\mathbb Q_p$. The assertions apply over every finite extension of $F$.

- **Theorem 1.** For every proper scheme $X$ and every coherent sheaf on
  it, the Euler characteristic annihilates the quotient of the second
  Milnor group by norms from closed points of $X$.
- **Theorem 2.** Cyclic descent works for every cyclic cover of prime
  degree $\ell$ when the structure sheaf has Euler characteristic prime to
  $\ell$. The cover may preserve the constants or be wildly ramified.
- **Theorem 8.** The possible norm quotient exponents of hypersurfaces
  of degree $d$ in projective $n$-space are precisely the divisors of
  $d/\gcd(d,\operatorname{lcm}(1,\ldots,n))$. Each occurs on a smooth
  hypersurface with a closed point of that degree.
- **Theorem 9.** For forms of degrees $d_1,\ldots,d_r$ with $1\le r\le n$,
  the norms generate for every system exactly when
  $\sum_i\ell^{v_\ell(d_i)}\le n$ for every prime $\ell$. The theorem also
  gives optimal primary exponents in a range below this threshold.
  Sections 6.3 and 6.4 classify all exponents when $r=n$ and for two cubics.
- **Section 6.5.** Successive Laurent series extensions give the
  corresponding statements in higher Milnor groups.

## Building the manuscript

Run the following commands in this directory. The bibliography is part of
the source. Tectonic may fetch standard TeX resources on its first run.
The checksum command verifies the distributed files before rebuilding.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
~~~

## Finite checks

The proof is mathematical and does not depend on the program. The
following command uses Python 3.8 or later and only its standard library.
It requires no network access or input files.

~~~sh
python3 -IB -W error verify.py
~~~

A successful run prints 28 counters followed by `PASS` and exits with status
zero. Each counter counts cases, which can contain several assertions.
The computations use exact integer and rational arithmetic.

| Topic | Ranges and comparisons |
| --- | --- |
| Euler characteristics | Hyperplane recurrence for dimensions 1–64 and degrees 1–81. Common primes 2, 3, 5, 7 for both inputs 1–50. |
| Symmetric powers | Even and odd dimensions 0–8 and orders 0–24. First nonconstant terms modulo 2, 3, 5, 7 for nonzero Euler characteristics from −64 to 64. |
| Local units and symbols | One unramified quadratic model at each of 2, 3, 5, 7 through respective precisions 4, 3, 2, 2. All units, residue products and finite-field Steinberg relations. Local Steinberg tests use $x=p^a u\ne1$, $-4\le a\le4$, $1\le u<p^3$ prime to $p$. |
| Transfer | Exponents −3 to 3 in the quadratic models and in extensions given by $\alpha^e=\pi$ for $1\le e\le8$. Two-stage valuation entries and shear from −2 to 2, with $e_1,e_2,f$ from 1 to 4. |
| Cyclic groups | Orders 2, 3, 5 and moduli 2–5 for exact sequences, orders 2 and 3 at the same moduli for all normalized two-cochains with trivial action. |
| Conjugation and descent | All ordered triples of transpositions in $S_3$. Frobenius shifts of order dividing 2, 3, 5 or 7 on orbits of size 1–120. |
| Graphs | Every fixed-edge pattern and annihilator on a triangle with three terminals, and contraction on a diamond with two terminals, over fields of orders 2 and 3. All balanced demands on connected simple graphs of at most four vertices over fields of orders 2, 3 and 5. |
| Subdivisions | Positive primitive pairs with entries at most 60. Nonsingular two-by-two matrices with entries 0–5, exponent coordinates 0–4 and positive slope inputs 1–7. Both endpoint orientations over fields of orders 2, 3, 5. |
| Hypersurfaces | All degrees and dimensions 1–64, every divisor of the bound and every prime dividing it. Residue degrees 1–64 in the finite-field norm calculation. |
| Systems | All multisets of 1–5 degrees in 1–8. First nonzero coefficients and the width in Theorem 9 at 2, 3, 5, 7. Alternating Koszul sums and the triangular formula for $r\le n\le 1+\sum_i d_i$ and $0\le h\le n$. |
| Norm coordinates | Block sizes $u=1,\ldots,12$, positive powers of 2, 3, 5, 7 up to 32, and Frobenius steps 1–64. |
| Two cubics | One degree-nine field over each of the fields of order 2, 3, 5, 7. Irreducibility, linear independence over the cubic subfield and the restrictions on all three intersection lines. |

The checks do not establish arithmetic duality, the existence of lifts,
connectedness of the real interval, Bertini arguments or geometric
monodromy. Those arguments are in the manuscript.
