# Replaying the discriminant 895449 tower certificate

This directory is a standalone arithmetic supplement. It contains the input for the ordinary quadratic and sextic class groups, three completely split primes, and the coordinates of one unit-root certificate. The verifier recomputes the finite arithmetic in the accompanying proof.

## Run

Use Python 3.10 or later, a C17 compiler supporting unsigned 128-bit arithmetic, PARI/GP, and MPFR development headers and library (version 4.2 or later). On Debian-based systems the packages are `python3`, `build-essential`, `pari-gp`, and `libmpfr-dev`. The frozen low-degree computation uses PARI/GP 2.15.4. There are no Python package dependencies.

From this directory run

```sh
sha256sum -c SHA256SUMS
python3 -I -B verify.py --output "$(mktemp -d)"
```

The output contains `receipt.json`, `weights.csv`, the recomputed prime rows, and the actual GP input and output. The quick run checks the frozen complete `bnfcertify` transcript for the two lowest fields. To recompute both class groups and their oriented ideal actions as well, use

```sh
python3 -I -B verify.py --rerun-classgroups --output "$(mktemp -d)"
```

The low-field calculation can take several minutes. Options `--gp`, `--cc`, `--include` and `--mpfr-lib` accept tool or header paths for non-default installations. Output must be in a fresh directory.

## Data and checks

- `data/low-layers.gp` builds the fields from $s^2=895449$ and $t_1^3-3t_1+1=0$. It uses `bnfcertify` and checks principal-ideal HNF identities for generators and their automorphic images. The raw successful transcript is `data/low-layers.txt`. The automorphism $\gamma$ fixes $s$ and sends $t_1$ to $t_1^4-4t_1^2+2$.
- `data/parameters.json` gives the three primes and the residues $z,\mu$ of orders $q=298483$ and $3^9$. Primality, the root orders, the Gauss sum, and the original Legendre factor products are checked. Taking signed adjacent norms recovers levels 2 and 3 from level 4. The sign is $\chi_q(3)=-1$ since the product of the three conjugate factors replaces $z^a$ with $z^{3a}$.
- From the shifted rows and $3^9 I$, the verifier computes integer lattice HNF and Smith forms. At level 4 the vector for $X^{27}-1$ belongs to the relation lattice. Rotation gives the same for all its translates. The local exponent 243 is strictly smaller than $3^9$, so the necessary local conditions bound the entire actual radical. The accompanying proof applies adjacent-layer control and Nakayama to obtain stability by level 3.
- The level-3 relation lattice has index 59049. Sending its monomial generator to $e=(0,0,1)$ in the given three-generator oriented presentation respects every generating relation, and the orbit generates the target. With $T=\gamma-1$, the vectors $e,Te,T^2e$ are an additive basis of respective orders $243,27,9$, and $T^3e=-54e$. These relations give $(243,27T,9T^2,T^3+54)$.
- The root candidate in `data/parameters.json` is a rational vector in the basis $1,t,\ldots,t^8,s,st,\ldots,st^8$, where $t=X+X^{-1}$ with $X=\zeta_{27}$. The orientation is $s=-(\sum_a\chi_q(a)z^a)(X^9-X^{-9})>0$ at the standard complex embedding. The verifier checks exact norm one and integrality of the candidate $R$, and bounds $\log_2(R^{243}/W^2)$ in $(-1/4,1/4)$ at one embedding of each reciprocal pair. Here $W=\prod_i\gamma^i(U)^{v_i}$ and $v=(-8,-44,82,73,118,-80,-89,37,1)$, with $U$ the ratio of the two Legendre products at $X$. The positive integral ratio has trace in $[18,369/20)$, so the trace is 18 and each reciprocal pair consists of ones. Therefore $R^{243}=W^2$ and $W/R^{121}$ is a 243rd root of $W$.
- The root's orbit at level 3 has a three-element annihilator in the local dual. The nonzero kernel option has a cyclic order-27 $\gamma$-fixed subgroup in the quotient, whereas the certified ordinary class group at level zero is $C_3\oplus C_9$. The stable-layer comparison rules out this option. The program also checks the equivariant identification with the certified first-layer action.
- To recover the candidate coordinates from the raw real embeddings, first isolate the positive 243rd roots of the conjugates of $W^2$. Pair these values with the eighteen integral elements of the rational basis above, enclose their trace sums to isolate integers, and invert the rational trace matrix. The verifier uses the supplied coordinates and proves their identity independently. It also rejects the modified candidate $R+1$ and a reversal of the residue-row orientation.

The resulting class groups and unit-dual coinvariants have the following invariant factors.

| Level | Ordinary class group, 3-primary part | Unit-dual coinvariants |
|---|---|---|
| 0 | 3, 9 | 27 |
| 1 | 3, 9, 27 | 3, 3, 81 |
| 2 | 9, 27, 81 | 9, 9, 243 |
| 3 and higher | 9, 27, 243 | 9, 27, 243 |

For the host with $q_1=298483$, $d=298583$, and $\mathrm{ex}=2$, the CSV lists all 74,620 positive odd weights up through 149239. The strict group's invariant factors are 3 and 27 on the 24,874 weights $j\equiv1\bmod3$, and 3 and 9 on the other 49,746 weights. The calculation uses the scalar $4^j$ on the contragredient module. It distinguishes ordinary class-group types, computed from duals of the $\omega_n$ kernels, from coinvariant types.

The arithmetic supplement uses the control and stable-layer comparison from the accompanying proof. Those mathematical implications are separate from the finite replay. See [Kraft and Schoof, Sections 2–4](https://www.numdam.org/article/CM_1995__97_1-2_135_0.pdf) and [Mercuri, Paoluzi and Schoof, Section 2](https://reneschoof.github.io/MPSfinal.pdf).

## Ideal transfer and capitulation (v1.1.0)

```sh
python3 -I -B capitulation.py --output "$(mktemp -d)"
```

This entry point replays the tower certificate, then recomputes the extension and norm maps, their kernel and image types, and the first capitulation layers. It takes the same tool options as `verify.py`, including `--rerun-classgroups`. The main outputs are `receipt.json`, `first-capitulation.csv`, the underlying tower receipt, and the exact PARI input and output for the named ideal check.

With $A$ the stable ordinary 3-class group and $\omega_i=\gamma^{3^i}-1$, the unique totally ramified prime above 3 gives the norm identifications $A_i=A/\omega_iA$. Extension from $i$ to $m$ is multiplication by $\sum_{k=0}^{3^{m-i}-1}\gamma^{k3^i}$ followed by projection to $A_m$. This is the norm-extension identity on ideals, evaluated on any lift to $A$. The verifier checks all 30 pairs with $0\le i\le3$ and $i\le m\le8$. For $i\ge3$ the norm is the identity, and extension is multiplication by $3^{m-i}$ on $C_9\oplus C_{27}\oplus C_{243}$. The CSV lists all 20,439 classes in the first three layers using the displayed residue coordinates.

Put $w=(\sqrt{895449}-1)/2$, $P=(2,w)$ and $Q=(5,w-1)$. Their classes generate $A_0$, with respective orders 9 and 3. The named capitulation line is

$$\ker(j_0^3)=\langle[P^3Q]\rangle.$$

The verifier ties `data/low-bridge.gp` to the frozen ideal HNFs and algebraic embeddings, then recomputes the actual low-layer ideal extensions and norms with exact principal-ideal checks. In these coordinates $j_0^1(3,1)=(18,6,0)$, which generates $(\gamma-1)A_1[3]=j_0^1(\ker(j_0^3))$. Thus $[P^3Q]$ first capitulates in layer 3, $[Q]$ and $[P^3]$ in layer 4, and $[P]$ in layer 5.

There is a second check on the line. The frozen principal generators for $P^9,Q^3$ give ratios $\delta_i=\alpha_i/\tau(\alpha_i)$ under quadratic conjugation. If $P^{3a}Q^b$ capitulates in layer 3, then $\delta_1^a\delta_2^b$ is a cube times a norm-one unit. Raising to $3^8$ kills the 3-primary unit quotient of exponent 243. After allowing $3^9$th powers, one obtains a single exponent vector in the cyclotomic units. The three split primes give 81 simultaneous linear congruences for that vector. Only $(a,b)=(0,0),(1,1),(2,2)$ pass. This is a necessary condition, and the computed kernel order 3 makes it decisive here. The certificate identifies the class in the kernel via these checks. An explicit principal generator in the third layer is outside its scope.

## Explicit principal generator (v1.2.0)

The [three-file supplement](ideal-generator/README.md) gives and verifies an explicit generator of the extended ideal $P^3Q$ in the third cyclotomic layer. Its checker uses Python's standard library and exact integer arithmetic.

```sh
python3 -I -B -S ideal-generator/verify.py ideal-generator/candidate.json
```

The relative norm and trace identities certify the ideal equality without a class-group computation in degree 54. The tower and capitulation checks above remain available through their existing entry points.

## Finite descent with three split primes (v1.3.0)

The [finite descent](finite-descent/README.md) checks the first two nontrivial kernel claims directly from the quadratic class group, three split primes, and the explicit third-layer generator. It recomputes the original products and all nine tests per layer, using only Python and PARI/GP.

```sh
python3 -I -B -S finite-descent/verify.py --output "$(mktemp -d)"
```

## Split-prime certificate size (v1.4.0)

The [fixed-3-torsion supplement](probe-minimum/README.md) replays the same three primes and checks the effect of every block deletion. It proves the three-prime minimum when the same data must certify the unit exponent, and a two-prime existence result for the affine test given that exponent bound.

```sh
python3 -I -B -S probe-minimum/verify.py --output "$(mktemp -d)"
```

## Split-prime success densities (v1.5.0)

The [density supplement](probe-density/README.md) identifies the true Kummer group orders and gives two exact densities among primes splitting in the common cyclotomic field. The verification replays the finite group computations used with Chebotarev.

```sh
python3 -I -B -S probe-density/verify.py --output "$(mktemp -d)"
```

## Uniform finite-tower probe laws (v1.6.0)

The [uniform supplement](uniform-probes/README.md) proves the common fixed-three-torsion criterion for every finite tower cutoff $N\ge3$ and precision $h\ge6$. It replays two explicit three-prime batches through layer 4 and checks the larger 27-class affine test at precision 9. The proof includes the passage from the nine three-torsion classes to all 27 classes at $h\ge7$ and the exact split-prime densities.

```sh
python3 -I -B -S uniform-probes/verify.py --output "$(mktemp -d)"
```

## Explicit fourth-layer generator and kernel (v1.7.0)

The [fourth-layer supplement](fourth-generator/README.md) verifies an explicit generator of $Q=(5,w-1)$ in layer 4 from its 162 coordinates. The exact norm and trace checker uses Python's standard library. Combining it with the third-layer generator and finite descent gives the full layer-4 capitulation kernel $\langle[P^3],[Q]\rangle$, of order 9.

```sh
python3 -I -B -S fourth-generator/verify.py --candidate fourth-generator/candidate.json
```

## Explicit fifth-layer generator and first capitulation (v1.8.0)

The [fifth-layer supplement](fifth-generator/README.md) verifies a generator of $P=(2,w)$ from 486 exact coordinates. Independent third- and ninth-power trace tests determine the named direction. Together with the existing certificates, they give the first capitulation layer of every base class and the minimum absolute degree of a generator for each nontrivial class.

```sh
out=$(mktemp -d)
python3 -I -B -S fifth-generator/verify.py \
  --layer3 ideal-generator/candidate.json --layer4 fourth-generator/candidate.json \
  --candidate fifth-generator/candidate.json --output "$out/fifth.json"
```

## All 729 named sextic ideal classes (v1.9.0)

The [sextic filtration supplement](sextic-filtration/README.md) identifies the third-layer capitulation plane in the original sextic ideal basis. It uses two disjoint oriented prime batches and regenerates the [complete 729-class table](sextic-filtration/first-capitulation.csv).

```sh
python3 -I -B -S sextic-filtration/verify.py --output "$(mktemp -d)"
```

## Explicit generators for the full sextic-to-third-layer kernel (v1.10.0)

The [sextic generator supplement](sextic-generator/README.md) verifies a generator of $g_1^{18}g_3$ in the third layer. A second explicit generator and the independent second-layer exclusions identify the entire nine-class kernel from the sextic starting field, without using any stable class group order.

```sh
python3 -I -B -S sextic-generator/verify.py --output "$(mktemp -d)"
```

## Explicit fourth-layer generators for all 81 sextic classes (v1.11.0)

The [sextic fourth-layer supplement](sextic-fourth/README.md) verifies a degree-162 generator of $g_1^3g_2$ by two ninth-power unit traces and a third-power shortcut. Together with the earlier generators, it gives the entire 81-class kernel and checks each standard ideal correction in the original sextic basis.

```sh
python3 -I -B -S sextic-fourth/verify.py --output "$(mktemp -d)"
```

## Explicit fifth-layer generators for all 243 sextic classes (v1.12.0)

The [sextic fifth-layer supplement](sextic-fifth/README.md) adds the fifth-layer generator of $P$ to the three earlier directions. It checks the oriented correction $\theta_P$, all standard ideal HNFs, and the first layers and minimum generator degrees. The [complete table](sextic-fifth/representatives.csv) includes a generator formula for each representative.

```sh
python3 -I -B -S sextic-fifth/verify.py --output "$(mktemp -d)"
```

## Exact oriented cyclotomic units through layer six (v1.13.0)

The [period-unit supplement](period-units/README.md) provides the complete integer Gauss pair for \(q=298483\) and exact oriented coordinates in layers 0 through 6. Its verifier checks the global integer polynomial identity, reconstructs the seven units, and independently recomputes all 2,916 original factor pairs at the three split primes in layers 5 and 6. The existing class-group and principal-generator certificates retain their stated ranges.

~~~sh
python3 -I -B -S period-units/verify.py --output "$(mktemp -d)"
~~~

## Complete sixth-layer sextic capitulation

The [sixth-layer supplement](sextic-sixth/README.md) proves principalization of all 729 ordinary sextic classes and supplies generators for their standard representatives. Its 486 new classes have minimum generator degree 1458. The entry point replays the lower-layer certificates and checks the directed norm, trace and full HNF table.

## Two negative-unit orbits and their norm quotients

The [unit-saturation supplement](unit-saturation/README.md) gives the exact
degree-54 unit that adjoins to the older second-layer orbit. It replays both
oriented power identities, proves the two-orbit minimum for the stable
59,049-element group, and computes the norm quotients to layer two.

## Tate descent and ordinary ideal extension

The [Tate descent supplement](tate-descent/README.md) computes the two Tate
groups of the negative completed unit lattice and identifies them with the
kernel and fixed-class cokernel of ordinary ideal extension. They first differ
in the degree-81 extension from layer 0 to layer 4.

## Integral universal norms

The [universal-norm supplement](universal-norms/README.md) certifies the
quadratic and sextic integral unit groups in PARI, checks their actual signed
circular units and integral indices, and proves the exact five-layer norm
stabilization threshold at every base.

## Full integral unit norms

The [full-unit supplement](full-unit-norms/README.md) gives the positive
cyclotomic orbit, the index-four mixed quotient in the sextic integral
lattice, and the resulting full-unit Tate groups. The verifier replays
the unchanged v1.17.0 inputs before the two full-lattice calculations.

## Lean quotient trace

The [Lean supplement](tate-quotient-lean/README.md) verifies the
additive-group identities and the kernel and cokernel of the quotient
trace used in Tate descent, including the three-power geometric sum.
It builds and replays independently of the arithmetic data.

## Quadratic unit norm index

The [standalone Python certificate](quadratic-unit-norm-index/README.md)
proves class number one in the real cyclotomic degrees 1, 3, and 9 by
Minkowski's bound and exact principal ideal norms. It also checks low-layer
index examples and the finite augmentation-model trace controls.

## Coherent mixed unit in the sextic and quadratic layers

The standalone [coherent mixed-unit certificate](coherent-mixed-unit/README.md) checks the directed sextic unit, its two norms, and the first three real cyclotomic unit orbits. The standard-library replay uses the frozen certified input. An optional PARI/GP replay regenerates the three bottom-field transcripts and checks the sextic unit in the primitive field.

## Split-prime quadratic norms

The [split-prime certificate](split-quadratic-norms/README.md)
recomputes residue characters and exact sextic unit norms for the
29 qualifying primes through 1000 and checks the finite bounds
that determine both horizontal norm indices at every layer.

## Ramified-prime principality and dyadic signs

The [ramified-prime supplement](ramified-prime-principality/README.md)
checks exact dyadic symbols, directed cubic generators and
principality controls. It replays the 208 square-residue cases of
a larger first-layer scan and gives the reciprocity argument for
the uniform first-layer comparison.

## Degree-nine Hilbert-symbol matrices

The [degree-nine matrix supplement](degree-nine-hilbert/README.md)
replays two directed finite reciprocity computations, checks the
diagonal correction and verifies the rank on the missing
character constituent at 379.

## Conductor-nine character prefixes

The [ordered-prefix replay](norm-character-prefix/README.md) compares
two finite-field methods for all 226 tested primes and verifies the
first missing conductor-nine component in each stated splitting
family, as well as the finite even-parity model counts.

## Two unit norm preimages at conductor 63

The [conductor-63 replay](seven-unit-preimages/README.md) verifies two explicit unit
norm preimages for the quadratic extension of the real conductor-9 field
by \(\sqrt{21}\). It computes the subgroup products, checks the units, and
certifies the two independent real sign columns.

## Coherent cyclotomic unit norms

The [coherent unit supplement](coherent-tail-units/README.md) recomputes
horizontal and vertical norm products for 7 and 19, with exact signed
lifts for 7 and two exhaustive finite coefficient checks.

## Finite unit-orbit ranks and indices

The [unit-orbit supplement](unit-orbit-index/README.md) replays eight residue-rank
certificates, six exact unit-lattice index computations, and a finite full-unit
norm comparison for discriminant 895449.

## First cubic unit-norm obstruction

The [finite first-obstruction replay](first-unit-norm-defect/README.md)
certifies the eligible prime prefix through 107 and verifies the unit norm
lattice, ideal extension, and nonintegral field-norm witness at 107.

## Elementary certificate at 107

The [elementary supplement](elementary-norm-defect/README.md) verifies 24
Minkowski norm equations and a short, oriented ideal generator using Python
integers and rational arithmetic.

## Two-prime cubic saturation at 107

The [cubic-saturation certificate](cubic-saturation-107/README.md) recomputes
exact cyclotomic norm identities and a five-row cubic-residue minor at two
split rational primes. The two vertical norm relations explain why a single
prime cannot suffice. Replay this finite supplement with Python's standard
library.

```sh
cd cubic-saturation-107
sha256sum -c SHA256SUMS
python3 -I -B -S check.py
```

## Sextic unit-probe counts

The [sextic unit-probe supplement](sextic-unit-probe-counts/README.md) enumerates
the complete rank distributions for two signed sextic modules and recomputes
an explicit one-prime rank-five witness for discriminant 21.

~~~sh
cd sextic-unit-probe-counts
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py
~~~

## Degree-ten unit probes at precision 25

The [degree-ten examples](degree-ten-unit-probes/README.md) replay certificates
over the same real quadratic base. The one-prime and two-prime tests have
unit determinants modulo 25. The scripts also check the exact vertical norm
identity and the local unit norm obstruction, respectively.

```sh
cd degree-ten-unit-probes
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py
```

## Split-cube conductor prefix over Q(√2)

The [split-cube conductor replay](split-cube-conductors/README.md) checks
the four eligible cubic conductors through 241, using exact short
generators and an explicit unit with the desired relative norm. It
optionally replays both the certified ideal and signed-unit computations
in PARI/GP.

~~~sh
cd split-cube-conductors
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py
~~~

## A norm of minimum integer denominator 17

The [conductor-79 norm witness](norm-witness-17/README.md) replays the exact
unit norm, the oriented simple divisor above 17 and every smaller splitting
test. It includes the short ideal input needed for the integer-denominator
lower bound.

~~~sh
cd norm-witness-17
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py /path/to/new-witness.json
~~~

## One-prime norm support and simple adjacent divisors

The [conductor-3457 certificate](one-prime-norm-support/README.md) compares
three split primes in one certified sextic field. At 31, an exact norm
witness has coefficients ±2 in its divisor, while every single adjacent
pair with coefficients ±1 fails. The two other primes give controls.

~~~sh
cd one-prime-norm-support
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py --gp gp
~~~

## Squarefree denominator with two simple poles

The [squarefree-pole certificate](squarefree-norm-poles/README.md) compares
the earlier denominator 961 with a new element of denominator 31 and
the same unit norm. All twelve possible one-pole divisors at the new
denominator are excluded by certified ideal-class computations.

~~~sh
cd squarefree-norm-poles
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py --gp gp
~~~

## Finite pole-height spectra

The [Pareto solver](pole-height-spectra/README.md) computes the attainable
tradeoff between the maximum pole order and the number of distinct
poles. The bundled conductor-3457 case uses certified field data.
Separate Jordan examples over F₃ and F₅ test the two algorithms on
abstract modules.

~~~sh
cd pole-height-spectra
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py
~~~
