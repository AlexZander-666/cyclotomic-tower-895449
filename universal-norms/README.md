# Integral universal norms in the 895449 tower

Write \(L_k=\{u\in\mathcal O_{F_k}^{\times}:u\tau(u)=1\}\) for the integral
negative units and \(D_k=\langle-1,U_{k,0},\ldots,U_{k,3^k-1}\rangle\)
for the actual negative circular units in the fixed Gauss direction.
The group of integral universal norms is
\(V_k=\bigcap_{n>k}N_{F_n/F_k}L_n\).

**At every base \(k\), the first stable norm image is at gap five.**
The last drop has index three:
\[
 V_k=N_{F_{k+5}/F_k}L_{k+5},\qquad
 [N_{F_{k+4}/F_k}L_{k+4}:V_k]=3.
\]
At the first two bases the certified integral lattices give \(V_k=D_k\).

| Base \(k\) | Ordinary field degree | \(L_k/D_k\) | \([L_k:V_k]\) | \([V_k:D_k]\) |
| --- | --- | --- | --- | --- |
| 0 | 2 | \(C_{27}\) | 27 | 1 |
| 1 | 6 | \(C_3\oplus C_3\oplus C_{81}\) | 729 | 1 |

## Replay

Use Python 3.11 or later, PARI/GP **2.15.4**, a C17 compiler,
FLINT 3.x, GMP, and MPFR 4.2 or later, including development headers.
From the extracted archive run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S universal-norms/verify.py --output "$(mktemp -d)"
~~~

The two fixed GP jobs run `bnfinit` and `bnfcertify` afresh, then export the
certified ordered fundamental units and the integral bases. The sextic job
took roughly three and a half minutes on a single CPU on the original run.
The verifier also replays the [Tate calculation](../tate-descent/README.md)
and compares both integral lattice calculations. It writes the GP inputs and
logs, both lattice receipts, and a unified `receipt.json`. Tool paths can be
specified with `--gp`, `--cc`, `--flint-flags`, `--mpfr-include`, and
`--mpfr-lib`.

## Actual units, direction, and torsion

For \(w=(1+\sqrt{895449})/2\) the certified fundamental unit is
\[
 \epsilon=711972922160485279408917600979
         +1506372003920808354338508552w .
\]
The exact oriented identity is \(U_{0,0}=-\epsilon^{27}\). Hence
\(V_0=\langle -1,\epsilon^{27}\rangle\).
The degree-six calculation transports the original primitive \(t-\sqrt{895449}\)
to the reduced field. It checks that \(t^3-3t+1=0\), that \(\tau\) fixes
\(t\) and negates \(\sqrt{895449}\), and that \(\gamma t=t^4-4t^2+2\) while
\(\gamma\) fixes \(\sqrt{895449}\). The product of the three forward
Gauss units is exactly \(U_{0,0}^{-1}\). Their ordered signed exponent columns
in the five GP fundamental units are
\[
 (6,-6,3,-9,15;0),\quad
 (12,3,9,-15,3;1),\quad
 (9,3,15,-3,9;1).
\]
The last component is the exponent of \(-1\) modulo 2.

If \(A_\tau\) and \(a_\tau\) are the free and torsion parts of the signed
quadratic action, the integral norm-one condition on the free coordinates
\(v\) is \((I+A_\tau)v=0\) and \(a_\tau v=0\bmod 2\).
The verifier retains the torsion generator \(-1\). Omitting that generator
would double the indices and give Smith factors \((54)\) and \((3,3,162)\).
The independent route uses rational arithmetic in \((t,\sqrt{895449})\),
verifies the exponent proposals by exact products, and checks equality of
all three lattices \(L_k,D_k,V_k\) by inclusion in both directions.

## The integral image and the sharp threshold

The directed circular-unit norm from layer \(n\) to \(k\) sends
\(U_{n,i}\) to \(U_{k,i\bmod 3^k}^{(-1)^{n-k}}\). The odd extension degree
preserves \(-1\). Thus \(D_k\) lies in every norm image. Inclusion followed by
norm is raising to \(3^{n-k}\), so the integral norm cokernel is a finite
three-group. The previously certified circular basis gives finite index
\([L_k:D_k]\). On the completed quotient \((L_k/D_k)\otimes\mathbf Z_3\), the
norm is zero at gap five by the Tate calculation. Both facts give
\[
 V_k/D_k=(L_k/D_k)[3'],\qquad
 L_k/V_k\simeq (L_k/D_k)_{(3)} .
\]
Here \([3']\) denotes the subgroup of elements of order prime to 3.
The integer lattice for \(V_k\) is the sum of the lattice for \(D_k\) and
\(3^aL_k\) when \(3^a\) kills the three-primary quotient.

The actual indices of the norm images in \(L_k\) are as follows.

| Base \(k\) | Gap 4 | Gap 5 |
| --- | --- | --- |
| 0 | 9 | 27 |
| 1 | 243 | 729 |
| 2 | 6,561 | 19,683 |
| \(k\ge3\) | 19,683 | 59,049 |

The stable row follows from multiplication by \(3^{n-k}\) on the stable
group of type \((9,27,243)\). The factor 243 reaches its entire size at gap five.
These indices establish the exact threshold at every base using the earlier
tower theorem and the finite Tate boundary checks.

For \(u\in V_k\), choose \(z\in L_{k+6}\) of norm \(u\) in layer \(k\).
Its norm in layer \(k+1\) belongs to \(V_{k+1}\), so the construction can
be iterated to give a coherent integral lift. On three-adic completion, the
signed generator \(U_{k,0}^{(-1)^k}\) makes the transitions into the standard
group-ring projections. This identifies the completed inverse limit with
\(\mathbf Z_3[[\operatorname{Gal}(F_\infty/F_0)]]\).
The classical definition of universal circular norms by projection from a
norm inverse limit is given by [Belliard, §2](https://jrbelliard.perso.math.cnrs.fr/asycohpre.pdf).
