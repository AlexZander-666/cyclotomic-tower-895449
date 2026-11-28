# Denominators 31 and 961 for two different pole conditions

In the totally real sextic field obtained by adjoining r = √2 to the
cyclic cubic field of conductor 3457, let t satisfy
t³ + t² − 1152t + 13700 = 0. The fixed generator σ of the cubic
automorphism group sends t to (t² + 15t − 766)/8 and fixes r.

This supplement compares two explicit elements, both of relative norm
1 + r. The earlier element has a single pole of order two and least
integer denominator 961. The new element x has two simple poles and
least integer denominator 31. In the same r,t coordinates it is

    x = (−718 + 449t − 25t² + r(−7800 + 590t − 6t²)) / 124.

The split primes are labelled by the residues of (t,r) modulo 31.

| Prime | Old witness | New witness |
|---|---:|---:|
| (2,8) | 0 | +1 |
| (2,23) | −2 | −1 |
| (11,8) | 0 | −1 |
| (11,23) | +2 | +1 |
| (17,8) | 0 | 0 |
| (17,23) | 0 | 0 |

The columns are valuations with the rational prime 31 having valuation
one. The norm is a unit, so the valuations in each relative orbit sum
to zero. With denominator 31, a single simple pole would force just one
simple zero in its orbit. PARI/GP certifies the class group and excludes
all twelve ordered pairs. Python uses exact rational arithmetic to
verify the two relative norms, the monic integral characteristic
polynomials of the two cleared numerators, and all six valuations by
Hensel lifting. Taking the quadratic involution gives the different norm
1 − r and serves as a direction check.

The minimum of two poles concerns denominator 31. The least integer
denominator 961 concerns the specified older element. The certificate does
not address which rational prime or conductor is least. The older
one-prime support example is documented in [v1.36.0](https://github.com/AlexZander-666/cyclotomic-tower-895449/releases/tag/v1.36.0).

## Replay

Use Python 3.10 or later and PARI/GP. The recorded replay uses PARI/GP
2.15.4 and needs no network or previous checkout.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py --gp gp
~~~
