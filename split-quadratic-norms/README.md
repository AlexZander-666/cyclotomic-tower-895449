# Quadratic norm indices at split primes

This certificate covers the 29 primes \(s\le1000\) satisfying
\(s\equiv3\pmod4\) and \(s\equiv\pm1\pmod9\). Put
\(H_k=\mathbf Q(\zeta_{3^{k+1}}+\zeta_{3^{k+1}}^{-1})\) and
\(F_k=H_k(\sqrt{3s})\), and write \(P_k,E_k\) for their unit groups.
It compares the two horizontal norm subgroups
\[
 N_{F_k/H_k} E_k
 \quad\text{and}\quad
 P_k\cap N_{F_k/H_k}F_k^\times .
\]
They coincide for the listed primes at every finite layer.

Let \(a=v_3(s^2-1)-1\). For 22 primes, the base-two logarithm of their
common index in \(P_k\) is \(3^{\min(a,k)}\).
The seven primes \(71,199,379,503,523,739,971\) have logarithm \(1\)
at \(k=0\) and \(3^{\min(a,k)}-2\) at \(k\ge1\). The index first
stabilizes at \(a\) except for the five of those seven primes with
\(a=1\), for which it is constant from layer zero. The complete
[table](data/indices.csv) lists both the last completely split layer
and the first stable layer. The higher-layer assertions are
deductions from finite inputs. The full-unit computations take
place over the cubic and sextic fields at layer one.

## Replay

The offline replay uses Python 3.10 or later and the standard library.
It recomputes the directed finite-field signs and ranks, checks exact
polynomial norm identities against all 29 frozen certified PARI
transcripts, and recomputes the index table and a rank-lowering control.

~~~sh
sha256sum -c SHA256SUMS
out=$(mktemp -d)/replay
python3 -I -B -S verify.py --output "$out"
~~~

A second mode regenerates all 29 certified transcripts with PARI/GP
2.15.4 and checks them byte for byte. It uses the BNF certification
script included here.

~~~sh
out=$(mktemp -d)/recertified
python3 -I -B -S verify.py --gp gp --output "$out"
~~~

These commands use the current directory as the supplement root.
The optional mode expects the frozen PARI transcript conventions.
The offline mode independently checks the exact arithmetic from
the certified output.

## How the bounds close

The quotient \(D_k=P_k/N E_k\) and the quotient \(A_k\) by the
field-element norm subgroup are both elementary abelian 2-groups.
The primes above \(3\) and \(s\) are exactly the ramified places in
\(F_k/H_k\), with \(3^{\min(a,k)}\) primes over \(s\).
The ordinary strongly ambiguous class formula and the odd class
number of \(H_k\) give \(\dim D_k\le3^{\min(a,k)}\).
At a ramified prime a quadratic norm with valuation zero downstairs
comes from a local unit, whose residue norm is a square. The
directed residue characters of \(-1\) and the conjugates of
\(-t_k\) therefore give lower bounds for \(\dim A_k\).
[Lemmermeyer, Theorem 1 (2)](https://arxiv.org/pdf/1309.1071) ·
[Morisawa, Theorem C](https://doi.org/10.4064/aa153-1-3)

The \(\mathbf F_2[\operatorname{Gal}(H_a/\mathbf Q)]\)-module
\(P_a/P_a^2\) has one simple constituent of each conductor
\(3^j\), \(0\le j\le a\). This follows by reducing the
characteristic polynomial of the Dirichlet logarithmic
representation and including the sign. The positive-conductor
constituent has degree \(2\cdot3^{j-1}\) because that is the order
of \(2\) modulo \(3^j\). The residue character at \(3\) detects
\(-1\), so the trivial constituent survives in \(A_a\) and
\(D_a\). Inclusion and vertical norm satisfy \(Ni=1\) and
\(iN=\sum_{\delta\in\operatorname{Gal}(H_n/H_k)}\delta\) on
the quotients. Consequently every earlier layer is the invariants
under the corresponding relative group. Above level \(a\), a
constituent of conductor greater than \(3^a\) exceeds the dimension
bound, so both maps are isomorphisms in that range.

For 22 primes the residue bound fills the entire permitted module.
For the other seven, the actual layer-one unit norms exclude the
conductor-three constituent. The residue rank fills all the
remaining constituents. Equality in the resulting lower and
upper bounds gives \(A_k=D_k\) and proves the displayed indices.
The verifier also rejects a deliberately lowered rank at \(s=379\),
\(k=2\), where the bounds would leave a gap. The all-height conclusion
is for these 29 primes.

Files in this supplement are available under the [Apache License 2.0](LICENSE).
