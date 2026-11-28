# Unit probes at precision 25 in two degree-ten fields

Run `sha256sum -c SHA256SUMS` and `python3 -I -B -S verify.py`
from this directory. The verifier uses the Python 3.10+ standard library.

Both fields have the same quadratic subfield Q(√5), whose fundamental
unit is ε = (1+√5)/2. The first field is the maximal real subfield
of Q(ζ₂₅). The unit η = ζ₂₅¹²(1+ζ₂₅) has vertical norm −ε.
The nine indicated conjugates give a residue matrix with a 9-by-9
minor of determinant 19 modulo 25 at 101. The second field is the
compositum of Q(√5) and the maximal real subfield of Q(ζ₁₁).
Its degree-five local extension at either prime over 11 is totally
ramified. The reductions of ε are 8 and 4, outside the fifth powers
{1,−1}, so its unit norm index is five. The exact cyclotomic unit
coordinates give mod-5 ranks 6 and 8 at 3301 and 3851. Together
those primes give a 9-by-9 minor of determinant 24 modulo 25.

A unit minor suffices for detection on the full unit quotient at
the stated precision. Both fields are totally real of degree ten,
so their unit quotients by 25th powers are free of rank nine over
the integers modulo 25. A unit determinant exhibits nine independent
unit classes and an injective residue test. In the norm index-five
field the vertical unit norms are all fifth powers. The two sets of
five embeddings over the quadratic field each give a sum-zero
relation modulo 5. A single split rational prime can therefore
supply at most rank eight and cannot separate the full quotient.

The rational-prime checks are finite. The optional command
`gp -q -f conductor25.gp` replays the separate PARI class-number
certification for the conductor-25 field. This is not needed for
the rank argument. It has been tested with PARI/GP 2.15.4.
