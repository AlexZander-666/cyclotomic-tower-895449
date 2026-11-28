# Pole height and pole count in finite ideal class models

The solver accepts a finite abelian group in cyclic-factor coordinates,
an odd prime p, an action σ whose p-th power is the identity, a commuting
involution τ and a nonzero σ-fixed target class c. The σ-orbit sum must
vanish on each generator. The two cycles of the model have class labels
from the σ-orbits of a and τ(a).

The first coordinate of a frontier pair is the maximum pole order.
The second is the number of distinct poles. At each height the solver
computes the minimum pole count: it tracks the running valuation sum
and class contribution on each zero-sum cycle, then joins two states
whose classes add to c. Its witnesses give the valuations and their
integer antiderivatives on both cycles.

If the class a has order m, in each active cycle one may choose a pole,
reduce every other valuation modulo m to the range 0 through m−1, and
assign minus their sum to the chosen pole. The total class is preserved
because all valuation differences are preserved modulo m, and an
additive constant in the antiderivative contributes a zero orbit sum.
The pole count can only decrease. Consequently the height
(p−1)(m−1) suffices to compute the whole frontier.

## Bundled models and scope

| Model | Empty | {(1,1)} | {(1,2),(2,1)} | {(1,2),(3,1)} |
|---|---:|---:|---:|---:|
| Certified class data for conductor 3457 | 4 | 2 | 6 | 0 |
| Abstract length-two Jordan block over F₃ | 1 | 2 | 6 | 0 |
| Abstract length-two Jordan block over F₅ | 1 | 4 | 10 | 10 |

For conductor 3457 the prime controls 23, 31 and 113 have frontiers
{(1,1)}, {(1,2),(2,1)} and empty, respectively. The two elements over 31
are certified in the earlier releases. This program checks that their
exact divisors attain the two computed corners. Conditional on complete
splitting, the field-row class proportions give the Chebotarev densities
1/3, 1/6 and 1/2 for the three spectra in table order. The programs
enumerate classes, with no sampling of rational primes. [Field class data
and support](https://github.com/AlexZander-666/cyclotomic-tower-895449/releases/tag/v1.36.0) ·
[Witnesses over 31](https://github.com/AlexZander-666/cyclotomic-tower-895449/releases/tag/v1.37.0)

The two Jordan tables are finite module controls. The abstract inputs do
not assert realization by a number field.

## Replay

Python 3.10+ and its standard library suffice. The first command replays
all tables by dynamic programming and all local weak-composition checks.
For both cubic models it also recomputes the frontiers with an independent
Cayley search and orbit join. The quintic Jordan results are checked
against the signed-square criterion, individually for every class.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py
python3 -I -B -S solve.py models.json --case 0 --cross-check
~~~

For a custom model, supply a JSON object with keys p, orders,
sigma_columns, tau_columns and c. The optional classes array selects
starting classes instead of enumerating the entire group. Matrices are
lists of columns, and coordinates use the specified cyclic moduli.
