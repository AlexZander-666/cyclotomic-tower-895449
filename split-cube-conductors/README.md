# Relative unit norms in a split-cube conductor prefix

This finite certificate fixes the real quadratic base Q(√2), the unit
ε = 1+√2 and relative degree three. For a prime conductor ℓ congruent
to 1 modulo 3, take the compositum with the real cubic subfield of
Q(ζℓ). The test retains conductors split in Q(√2) for which ε is a cube
in the residue field. Through 241 the retained conductors are exactly
79, 103, 223 and 241. Their respective relative unit norm indices are
3, 3, 3 and 1.

Use Python 3.10 or newer and its standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py
~~~

For the first three cases, the program expands short generators in the
cubic period field over Q(√2). A monic relative characteristic polynomial
over the quadratic integers proves integrality. The relative norm has
signed absolute norm ±ℓ and vanishes on exactly the indicated split
quadratic prime. Thus the element generates the unique prime above that
quadratic prime. The strongly ambiguous class number formula for this
cyclic cubic extension gives the norm index as 3 divided by the order of
that ideal class. The two ramified prime classes are inverse since their
product comes from the principal ramified prime of the conductor cubic
field. The base class number is one.

For 241 a short integral unit directly has relative norm ε. Its relative
characteristic polynomial and norm are recomputed over Q(√2). The
two shortest witness replays are independently callable as follows.

~~~sh
python3 -I -B -S short79.py
python3 -I -B -S short241.py /path/to/new-receipt.json
~~~

An optional second command adds the certified ideal-class and full
signed-unit calculations in PARI/GP 2.15.4. It checks both approaches
against the same four cases.

~~~sh
python3 -I -B -S verify.py --gp gp
~~~

The prefix minima concern precisely the stated split-cube condition and
the range through 241. For the class formula see Lemmermeyer's
[Theorem 1, equation (2)](https://arxiv.org/pdf/1309.1071).
