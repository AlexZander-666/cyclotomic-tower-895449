# Tate descent in the 895449 tower

Put \(F_i=\mathbf Q(\sqrt{895449},\zeta_{3^{i+1}}+\zeta_{3^{i+1}}^{-1})\),
\(G=\operatorname{Gal}(F_n/F_k)\) for \(k<n\), and
\(L_n=(\mathcal O_{F_n}^{\times}\otimes\mathbf Z_3)^-\).
Then \(\widehat H^0(G,L_n)\) and \(H^1(G,L_n)\) have the same order.
They have different invariant factors exactly when \(k\in\{0,1,2\}\) and
\(n-k\ge4\). In the first case, \(F_4/F_0\), their types are \(C_9\)
and \(C_3^2\). The relative degree is 81 and the top field has absolute
degree 162.

## Replay

Use Python 3.11 or later, PARI/GP, a C17 compiler, FLINT 3.x and GMP development
libraries, and MPFR 4.2 or later. From an extracted archive run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S tate-descent/verify.py --output "$(mktemp -d)"
~~~

The verifier replays the [unit saturation](../unit-saturation/README.md)
and stable tower inputs, reduces the supplied [oriented Smith basis](smith-basis.json)
to precision 729, and checks its full span against the original Legendre residue
constraints. It then runs the direct unit calculation, the ordinary-class
calculation, and a replay of the earlier ideal transfers. It checks all 20 common
intervals, and both ideal-arithmetic descriptions on 26 intervals.
The output contains the two Tate computations, the transfer data, and `receipt.json`.

## Two arithmetic descriptions

Let \(A_i\) be the ordinary three-class group and
\(j:A_k\to A_n^G\) ideal extension into the fixed classes. For this tower,
\[
H^1(G,L_n)\simeq\ker j,\qquad
\widehat H^0(G,L_n)\simeq\operatorname{coker}j .
\]

For the first isomorphism, Hilbert 90 identifies unit cohomology with invariant
principal fractional ideals modulo extended principal ideals. An extended
ideal generated upstairs by \(b\) gives the cocycle \(g\mapsto g(b)/b\).
The space of invariant fractional ideals modulo extended ideals is supported
at the ramified primes. The unique prime above 3 is fixed by the quadratic
involution. Its contribution disappears in the three-primary negative part.
The resulting principal-ideal obstruction is exactly the ordinary
capitulation kernel.

For the second isomorphism, fix \(\sigma=\gamma^{3^k}\), with
\(\gamma\) acting as the fourth power on the cyclotomic roots of unity.
For a representative ideal \(D\) of a fixed class, write
\(\sigma D/D=(a)\). The class of \(Na\) modulo norms of units is well-defined.
Hilbert 90 identifies its kernel with classes having an invariant ideal
representative. In the negative part these are exactly the extended classes,
by the same ramified-ideal argument. Every lower unit is a local norm at
unramified places and at real places. The product formula for the cyclic local
norm obstruction forces the same at the unique remaining place, and the Hasse
norm theorem makes it a norm of a field element. If \(Na\) is a unit, the ideal
\((a)\) has zero sum on each orbit of primes, so it can be written as
\(\sigma D/D\). This proves surjectivity onto the unit norm quotient. The construction
uses the specified generator for the concrete map. For the general connection
between capitulation, fixed classes and unit cohomology see
[González-Avilés](https://arxiv.org/abs/math/0605586v3).

All of the ordinary three-class groups here are in the quadratic negative part.
The two arithmetic arguments apply after the flat completion at 3 and the
exact negative projection.

## Finite modules and the stable tail

The negative circular-unit lattice is a sum of regular \(\mathbf Z_3[G]\)
lattices, so quotienting by it preserves the Tate groups. In the stable
unit quotient \(M=B_3\), put
\[
D=\gamma^{3^k}-1,qquad Q=\sum_{r=0}^{3^{n-k}-1}\gamma^{r3^k}.
\]
The upper unit quotient is \(B_n=M[DQ]\), where square brackets denote
the kernel of an operator. The direct calculation computes
\[
\widehat H^0=M[D]/QM[DQ],\qquad
H^1=M[Q]/DM[DQ].
\]
The ordinary-class route instead uses the weighted dual of the oriented
companion action and the exact ideal extension between class coinvariants.
It computes the kernel and the cokernel of the extension into fixed classes,
as well as the norm kernel on the dual unit quotient. The agreement is
checked using the full sequence of \(3^r\)-torsion counts, which determines
the invariant factors.

For fixed \(k\le2\), after reaching the third layer every additional step
multiplies \(Q\) on the same stable module by 3. Its first zero is at
\(n=k+5\), so the last column holds for every subsequent layer.
For \(k\ge3\), \(D=0\) and \(Q=3^{n-k}\). The two types then have
factors \(3^{\min(n-k,e)}\) for \(e=2,3,5\).

The table gives the invariant factors of \(\widehat H^0\) and \(H^1\)
in that order. A single type means both groups have that type, and 1 is the
trivial group.

| Source \(k\) | Gap 1 | Gap 2 | Gap 3 | Gap 4 | Gap at least 5 |
| --- | --- | --- | --- | --- | --- |
| 0 | 1 | 1 | (3) | (9) / (3,3) | (27) / (3,9) |
| 1 | 1 | (3,3) | (3,3,9) | (3,3,27) / (3,9,9) | (3,3,81) / (3,9,27) |
| 2 | (3,3) | (3,9,9) | (9,9,27) | (9,9,81) / (9,27,27) | (9,9,243) / (9,27,81) |

In the first unequal case, the two groups have order 9, and their three-torsion
orders are 3 and 9 respectively. The verifier checks this distinction, the
multiplicity in \(Q\), and the correct early upper unit quotient.
