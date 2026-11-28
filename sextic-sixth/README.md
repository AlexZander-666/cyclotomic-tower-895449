# Complete sextic capitulation in layer six

Let $F_n=\mathbb Q(\sqrt{895449})\mathbb Q(\zeta_{3^{n+1}})^+$ and
$E_n=\mathbb Q(\zeta_{3^{n+1}})^+$. All 729 classes of the ordinary sextic class group
$\operatorname{Cl}(F_1)\cong C_{27}\oplus C_9\oplus C_3$ capitulate in $F_6$. The 486
classes outside the fifth-layer kernel first capitulate in $F_6$. All 486 have
minimum absolute principal-generator degree 1458 within the tower.
The [table of standard representatives](representatives.csv) gives a formula
for each class in the original sextic ideal basis.

## Replay

From the source directory, with Python 3.10+, PARI/GP, a C17 compiler, and FLINT
and GMP development libraries, run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S sextic-sixth/verify.py --output "$(mktemp -d)"
~~~

The original sextic and cubic arithmetic uses PARI/GP. The exact power-basis
arithmetic uses FLINT, tested with version 3.0.1 on arm64. Standard Debian
package names for this supplement are `python3`, `pari-gp`, `build-essential`,
`libflint-dev`, and `libgmp-dev`. For a non-default tool installation, see
`--gp`, `--cc`, and `--flint-flags`. The output includes the complete HNF
transcript, the rederived CSV and the arithmetic receipt.

## The oriented generator

The supplied [compressed coordinates](coordinates.json.gz) specify
$G=(A(t)+\sqrt{895449}\,B(t))/6$ with $t=\zeta_{2187}+\zeta_{2187}^{-1}$.
Both integer blocks have 729 coefficients, ordered by increasing powers.
Write $t_1=\zeta_9+\zeta_9^{-1}$, and let $\tau$ fix the real cyclotomic part.
The named ideal $g_1$ and its conjugate are different degree-one primes above
269. In the sextic coordinate $t_1-\sqrt{895449}$ their residues are 115 and
179 respectively, with $t_1\equiv147$ in both cases. The source HNFs give
$(\beta)=g_1^{27}$ and $(\kappa)=g_1\tau(g_1)$, where
$\kappa=6+3t_1-2t_1^2$. They give an explicit cubic unit and inverse for
$u=\beta\tau(\beta)/\kappa^{27}$.

The verifier obtains $G\tau(G)=\kappa/u$ and an integral relative trace for
$Z=G^{27}/(\beta/u^{14})$. The relative norm of $Z$ is 1. Both $Z$ and $Z^{-1}$
therefore satisfy the same monic integral quadratic, so $Z$ is a unit.
The group of fractional ideals is torsion-free. The equality of 27th powers
implies $(G)=g_1\mathcal O_{F_6}$. The independent exact check of the
unnormalized quotient $G^{27}/\beta$ also gives integral trace and the
relative unit norm $u^{-28}$. Replacing $G$ by $\tau(G)$ gives the reduced
trace denominator $269^{27}$ in both checks. The implementation computes
trace divisibility using the full denominator in the cyclotomic integer
basis. The real trace is integral precisely when it is integral there.

## Generators and minimum degrees

For standard ideal $g_1^xg_2^yg_3^z$, let $j=x\bmod3$. The
[fifth-layer certificate](../sextic-fifth/README.md) gives a generator
$H_{x-j,y,z}$ of the original standard ideal at $(x-j,y,z)$. The generator at
$(x,y,z)$ is $G^jH_{x-j,y,z}$. Each product identity is checked directly
in the sextic HNF basis. Earlier generator formulas and their correction
exponents remain available in the same table.

The fifth-layer certificate excludes each class with $j\ne0$ from its kernel.
Every proper subfield of $F_6$ is contained in one of the
maximal proper subfields $F_5,E_6$.
A generator in $F_5$ would give a principal ideal there by contraction.
A generator in a pure cyclotomic subfield would give an ideal fixed by
$\tau$. Conjugation inverts the class of every sextic ideal since the real
cubic field has class number one. No nontrivial odd-order class equals
its inverse. The same argument excludes generators of lower degree in every
later layer. The numbers of classes first capitulating at layers
1, 3, 4, 5, and 6 are 1, 8, 72, 162, and 486 respectively. The calculation
uses frozen low-degree ideal data and exact arithmetic at the supplied
coordinates.
