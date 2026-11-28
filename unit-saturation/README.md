# Two exact unit orbits in the 895449 tower

For \(F_n=\mathbb Q(\sqrt{895449})\mathbb Q(\zeta_{3^{n+1}})^+\), let
\(B_n\) be the quotient of the 3-adic negative unit lattice by the negative
circular-unit lattice. The old second-layer unit \(\eta\) and the third-layer
unit \(\theta\) below give two Galois orbits generating \(B_n\) for every
\(n\ge3\). This group has order 59,049. Two orbits are necessary, and 27 is
the smallest order of an adjoining class outside the old subgroup.

## Replay

From an extracted archive, use Python 3.11 or later, PARI/GP, a C17 compiler,
FLINT 3.x and GMP development libraries, and MPFR 4.2 or later.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S unit-saturation/verify.py --output "$(mktemp -d)"
~~~

The verifier reuses the [Gauss-period coordinates](../period-units/README.md)
and the [original split-prime input](../finite-descent/README.md). It computes
both exact powers, replays the [stable tower check](../README.md), and
recomputes the second- and third-layer directed Legendre products. It writes
the arithmetic logs, residue rows, and a JSON receipt. To use tool dependencies
outside the default paths, see `--gp`, `--cc`, `--flint-flags`,
`--mpfr-include`, and `--mpfr-lib`.

## Exact roots and orientation

Write \(U_{n,i}=\gamma^i(U_{n,0})\) with \(\gamma:X\mapsto X^4\)
in the original Gauss orientation. The [coordinate file](coordinates.json.gz)
gives both exponent vectors, a positive root \(R_2\) and a positive root
\(R_3\), and the signed \(\theta\). For layer \(n\) the entries
`a,b` give low-to-high coefficients of \(a(t_n)+\sqrt{895449}b(t_n)\),
where \(t_n=\zeta_{3^{n+1}}+\zeta_{3^{n+1}}^{-1}\).
The verifier obtains exactly
\[
R_2^{243}=V_2^2,\qquad R_3^{27}=V_3^2,\qquad
\theta=V_3/R_3^{13},\qquad \theta^{27}=V_3,
\qquad V_n=\prod_i U_{n,i}^{v_{n,i}}.
\]
The old unit is \(\eta=V_2/R_2^{121}\). Both roots and the signed
\(\theta\) have relative norm one, and their unit powers give
integrality of each element and its inverse. These are exact coefficient
checks in the integer basis for \(X=\zeta_{81}\) and
\(w=(1+\sqrt{-298483})/2\).

With \(k_i=(v_{3,i-9}-v_{3,i}-9)/27\), the checker also obtains
\[
\left(\frac{\gamma^9\theta}{\theta\prod_i U_{3,i}^{k_i}}\right)^3
   = U_{0,0}^{-1}.
\]
The original quadratic conjugation and the inverse direction of the
relative generator give negative controls. The element \(\theta\) is
fixed by neither the quadratic conjugation nor \(\gamma^9\).
The two maximal proper subfields of \(F_3\) are the real cyclotomic
subfield and \(F_2\), so \(\theta\) has absolute degree 54.

## Generation and norm quotients

Using the 729th-power labels, the two fixed relation kernels have types
\((9,9,243)\) and \((9,27,243)\). They coincide with the global groups
by the stable tower certificate. The lower inclusion is minus the
threefold repeat of its length-nine vector, since the directed
relative norm of a circular unit is the inverse of the lower unit.
The exact root \(\eta\) labels the element \(3v_2\), whose orbit
generates the entire lower group. The label \(27v_3\) has order 27,
is changed by the right shift by nine, and generates the index-three
quotient. All nine-torsion of the upper group is in the lower image.
The quotient of \(B_3\) by \(3B_3+(\gamma-1)B_3\) has order 9,
so one orbit cannot generate. The signed inclusion is injective,
and the constant global order extends these claims to every higher layer.

On the relation vectors, the signed relative norm to the second layer
folds the three length-nine blocks and negates the result. Its
composition with inclusion is multiplication by three; this equality
is checked on all 59,049 upper elements. For every \(n\ge3\), the image
inside \(B_3\) of the norm to the second layer is therefore
\(3^{n-2}B_3\). The circular-unit norm is surjective, so the corresponding
quotient of completed negative units has the same invariant factors.

| Upper layer \(n\) | Negative-unit norm quotient to layer 2 |
| --- | --- |
| 3 | \(C_3\oplus C_3\) |
| 4 | \(C_3\oplus C_9\oplus C_9\) |
| 5 | \(C_9\oplus C_9\oplus C_{27}\) |
| 6 | \(C_9\oplus C_9\oplus C_{81}\) |
| \(n\ge7\) | \(C_9\oplus C_9\oplus C_{243}\) |

For adjacent stable layers the quotient is \(C_3^3\), since the inclusion
is an isomorphism and the norm becomes multiplication by three.
