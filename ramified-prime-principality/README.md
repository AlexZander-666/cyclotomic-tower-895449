# Ramified primes and a dyadic norm test in the real ninth-cyclotomic field

Let \(H=\mathbf Q(t)\) for \(t=\zeta_9+\zeta_9^{-1}\), let \(b=-t\),
and let \(s\equiv3\pmod4\) be prime with \(s\equiv\pm1\pmod9\).
The degree-six field is \(F=H(\sqrt{3s})\). If \(b\) has square
residue at all three primes over \(s\), no ramified prime over \(s\)
in \(F/H\) is principal. The unit and field-element norm subgroups
of the base units coincide. Their common index is two in the
square-residue case and eight in the other case. This gives the
first-layer conclusion for every prime in the stated congruence
classes. If \(v_3(s^2-1)=2\), the finite reduction of the
[split-prime certificate](https://github.com/AlexZander-666/cyclotomic-tower-895449/releases/tag/v1.22.0)
extends the equality to every layer.

## Exact replay

Use Python 3.10 or later. The standard-library verifier compares
two exact cubic computations at the 853 qualifying primes through
50000. For the 208 square-residue cases it reproduces the chosen
generator, norm, signature and dyadic coordinate from the frozen
PARI transcript. The independent screen finds generators by
integer norm enumeration and checks all eight base-unit square
classes. The replay also exhausts the 64 residue norm-form pairs.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py --output "$(mktemp -d)/replay"
~~~

Optionally regenerate the cubic certification transcript with
PARI/GP 2.15.4 and compare it byte for byte.

~~~sh
python3 -I -B -S verify.py --gp gp --output "$(mktemp -d)/recertified"
~~~

The positive principality control is the exact ideal generator
above \(s=19\), with relative norm \(10-33t+12t^2\). This case
fails the all-square residue hypothesis. In the negative control
\(s=71\), \(2-3t^2\) has norm 71 and opposite residue characters at
the other two primes, so the ramified ideal over its vanishing
prime has exact order two. The test includes the effect of changing
the generator at \(s=19\), where the hypotheses for invariant
comparison fail, and abstract examples distinguishing a square
class from the identity.

## Why the obstruction is uniform

The cubic is unramified and inert at 2. For a dyadic unit \(u\), write
\(c(u)=(u^7-1)/2\bmod2\) in the residue field \(\mathbf F_8\).
The local Hilbert pairing of \(u,v\) is
\((-1)^{\operatorname{Tr}(c(u)c(v))}\).
For \(u^7=1+2A\) and \(v^7=1+2B\), in the case \(A\bmod2\ne0\)
the generator \(\sqrt{1+2A}-1\) is Eisenstein. Reducing its unit
norm form modulo 4 gives the residue equation
\(\bar z+\bar A\bar z^2=\bar B\). Multiplying by \(\bar A\)
identifies its image with the trace-zero plane. Conversely a
solution lifts by Hensel, giving the exact norm. If \(\bar A=0\),
the same lifting equation is solvable for all \(B\).

The three \(b\)-conjugates have dyadic coordinates spanning the
trace-zero plane. Their real signatures span the even-weight
plane, so with \(-1\) they allow a totally positive generator
\(\pi\) of any prime over \(s\), with \(N_{H/\mathbf Q}\pi=s\).
When the three \(b\)-residues are squares, reciprocity for \(\pi\)
paired with each \(b\)-conjugate forces \(c(\pi)\in\mathbf F_2\).
Since \(s^7\equiv3\bmod4\), its trace is \(1\). Pairing \(\pi\)
with its cubic conjugate gives dyadic symbol \(-1\). The only
other potential contributions are at their two conjugate prime
ideals. Their product is \(-1\) by reciprocity, which is precisely
opposition of the two off-diagonal residue characters. Changing a
generator multiplies both signs by the same unit character:
in this square-residue case every base unit has the same
character at the three primes over \(s\) and at the prime over 3.
Indeed the \(b\)-orbit gives the norm-positive units modulo squares,
and \(-1\) is nonsquare at all four places. Unramified unit norms,
real splitting and the cyclic Hasse norm theorem then give index
two for the field-element norm subgroup.

If a ramified ideal over \(s\) were principal, its generator's
quadratic norm would be a base generator times a unit. Its residues
at the other two ramified primes would be squares, contrary to
the opposition just proved. The prime over 3 in the sextic field
is principal: its square extends from \(H\), and its cube extends
from the ramified prime of the quadratic subfield, whose class
number is odd. Over \(\mathbf Q\) the only ramified primes are
\(3,s\), and \(-1\) is not a local norm at 3. The ordinary ambiguity
formula gives a trivial fixed class group, ruling out even class
number by counting orbits of the quadratic involution on the
2-primary class group. The three
classes over \(s\) are conjugate, have order two in the negative
case, and have product one by the divisor of \(\sqrt{3s}\).
They generate the strongly ambiguous group. The ordinary
ambiguity formulas give the indices stated above. In the
remaining residue case the local character rank is already three,
matching the strongly ambiguous upper bound on the index.
[Ambiguous class formula, Theorem 1](https://arxiv.org/pdf/1309.1071)

The finite replay certifies the exact arithmetic controls. The
uniform first-layer conclusion uses reciprocity and the ordinary
ambiguity formulas in the argument above.

Files in this supplement are available under the [Apache License 2.0](LICENSE).
