# Full integral unit norms in the 895449 tower

Write \(H_i=\mathbf Q(\zeta_{3^{i+1}})^+\) and
\(F_i=H_i\mathbf Q(\sqrt{895449})\). Let \(E_i\) be the full integral unit
group of \(F_i\), \(P_i\) the units of \(H_i\), and
\(L_i=\{u\in E_i:u\tau(u)=1\}\), with \(\tau\) the quadratic involution.
Write \(W_i\) for the full integral universal norm group and \(V_i\) for the
negative integral universal norm group. Positive and negative here refer to
the action of \(\tau\).

| Base \(i\) | \(E_i/W_i\) | \(E_i/(P_iL_i)\) | \(W_i/(P_iV_i)\) |
| --- | --- | --- | --- |
| 0 | \(C_{27}\) | 1 | 1 |
| 1 | \(C_3^2\oplus C_{81}\) | \(C_2^2\) | \(C_2^2\) |

The two mixed generators in the sextic layer are genuine integral units
in \(W_1\). Their images together span the index-four quotient
\(W_1/(P_1V_1)\). The first stable full norm image is at gap five at every base.

## Replay

Use Python 3.11 or later, PARI/GP **2.15.4**, a C17 compiler,
FLINT 3.x, GMP, and MPFR 4.2 or later, including development headers.
From an extracted archive run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S full-unit-norms/verify.py --output "$(mktemp -d)"
~~~

The checker replays the [v1.17.0 negative integral certificate](../universal-norms/README.md)
from its unchanged source, checking its hashes against
[the upstream release identity](upstream.json). It reruns both GP field
certifications. It then verifies the positive cyclotomic units, both
integral lattice computations, and the mixed representatives in exact
number-field coordinates. The outputs are `positive.json`,
`full-direct.json`, `full-independent.json`, `cross-check.json`, and a unified
`receipt.json`. The upstream portion takes roughly three and a half
minutes on one CPU. See `--gp`, `--cc`, `--flint-flags`,
`--mpfr-include`, and `--mpfr-lib` for non-default tool installations.

## Positive circular units and Tate groups

Let \(t_i=\zeta_{3^{i+1}}+\zeta_{3^{i+1}}^{-1}\), \(\pi_i=2-t_i\), and
\(\rho_i=\gamma(\pi_i)/\pi_i\) for the cyclotomic fourth-power action
\(\gamma\). The exact polynomial norm gives
\(N_{H_{i+1}/H_i}\pi_{i+1}=\pi_i\), hence the \(\rho_i\) form a
norm-compatible family. Their orbit product is 1. The software checks all
labels through layer 4 and rejects the reverse fourth-power direction.

For each \(i\) a rational prime splits completely in the cyclotomic
field and has 3 as a noncube. The existence follows by adjoining
\(\sqrt[3]{3}\) to that abelian field and applying Chebotarev to a
nonidentity element of the Kummer kernel. The cubic-residue log vector of
the \(\pi_i\) orbit has nonzero augmentation because the orbit product
is 3. This vector is a unit in the characteristic-three group ring.
The \(\rho_i\) log vector is its difference under the cyclotomic shift,
so the shifted rows have kernel exactly the constant vectors. The one
constant relation is realized by the total orbit product. The rank
\(3^i-1\) agrees with the unit rank, and the orbit generates
\(P_i\otimes\mathbf Z_3\). The finite checks use primes
7, 19, 109, 163 and 487 and give ranks 0, 2, 8, 26 and 80.
The classical circular-unit index method provides another route to
three-primary generation. [Bulant, §2](https://dml.cz/handle/10338.dmlcz/133268)

The positive module is the group ring modulo the total orbit sum,
identified with its augmentation ideal by multiplication by
\(\gamma-1\). The standard projections in the tower give one free
Iwasawa module in the positive inverse limit. The negative orbit
gives the other. The augmentation short exact sequence with the
regular lattice gives positive Tate groups \(0\) in degree zero and
\(C_{3^{n-k}}\) in degree one for \(F_n/F_k\). Consequently
\[
 \widehat H^0(G,E_n)\simeq\widehat H^0(G,L_n),\qquad
 H^1(G,E_n)\simeq H^1(G,L_n)\oplus C_{3^{n-k}} .
\]
The integral cohomology is killed by the extension degree, so the
three-adic comparison determines these types. The software verifies
the positive augmentation calculation in ten finite intervals and
checks twenty full Tate types against the independent negative
calculation. For example, in \(F_4/F_0\) the two full types are
\(C_9\) and \(C_3^2\oplus C_{81}\).

## The integral criterion and mixed classes

The norm cokernel is a finite three-group, the positive norm on the
completion is onto, and \(1-\tau\) acts as 2 on the negative part.
It follows that \(u\in W_i\) exactly when \(u/\tau(u)\in V_i\).
The same criterion holds for each finite upper norm image, with
\(V_i\) replaced by the corresponding negative norm image. Thus the
negative sharp gap-five threshold also holds for the full units.

Inclusion gives
\[
 W_i/(P_iV_i)\longrightarrow E_i/(P_iL_i).
\]
If \(p\ell\) lies in its kernel, then \(\ell^2\in V_i\) and the odd order
of \(L_i/V_i\) gives \(\ell\in V_i\). The target is killed by 2, while
the inclusion \(W_i\subset E_i\) has odd index, which gives surjectivity.
The exact lattice check also verifies this inclusion on every binary
coset in both fields.

Let \(f_1,\ldots,f_5\) be the sextic fundamental units in the certified
PARI order. The positive free part is generated by \(f_1,f_2\).
The subgroup generated by \(-1\) and the \(\rho_1\) orbit has quotient
\(C_2^2\) in the integral positive group. In the same free
coordinates a basis for \(W_1\) is
\[
 e_1,\ e_2,\ 81e_3,\ 57e_3+3e_4,\ 51e_3+3e_5,
\]
with torsion \(-1\) also included. The two mixed classes can be
represented by \(f_4^{81}\) and \(f_5^{81}\). Their negative ratios
land in \(V_1\); their quadratic norms remain independent modulo
positive squares. For a representative \(u\) chosen from the underlying
unit basis, the alternative \(u(u/\tau u)^{40}\) preserves its original
quadratic norm and lies in the same class. The checker evaluates all
four representatives and their norm-preserving alternatives using the
signed fundamental units and exact rational coordinates.
