# Rank distributions for sextic unit probes

Run `sha256sum -c SHA256SUMS` and `python3 -I -B -S verify.py` in this directory
with Python 3.10 or newer. The verifier uses the standard library.

A sample consists of one labelled linear functional on a five-dimensional
space over the field with three elements. The probe includes all six
translates under the two commuting automorphisms of orders two and three.
We check two modules. Both have a positive block of length two. The negative
blocks have lengths three in the first model and two plus one in the second
model. The lengths are those of the Jordan blocks of the order-three
automorphism.

All 243 functionals are enumerated, and the algorithm iterates joins of
subspaces with their exact multiplicities. It independently checks the
rank distributions against the signed-block counting formulas for zero
through eight probes. In the first model one probe can reach rank five.
In the second two are required. The one- and two-probe fractions of
labelled tuples giving rank five are respectively 4/9 and 64/81 in the
first model, and 0 and 128/243 in the second. These fractions count finite
vectors. A density theorem for rational primes requires a separately
justified identification of the model and the Kummer Frobenius law.

An independent arithmetic check recomputes all six residue rows of the
five explicit cyclotomic units in the real compositum of the cubic
field of conductor 9 and the quadratic field of discriminant 21.
At the rational prime 127 their matrix has rank five. The companion
two-prime arithmetic example for discriminant 321 is in the
[cubic-saturation supplement for v1.31.0](https://github.com/AlexZander-666/cyclotomic-tower-895449/releases/tag/v1.31.0).
