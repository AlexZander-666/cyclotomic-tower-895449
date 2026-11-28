# Named capitulation in the sextic starting field

Let $F_n=\mathbb Q(\sqrt{895449})\mathbb Q(\zeta_{3^{n+1}})^+$. This supplement classifies all 729 classes of the ordinary ideal class group of $F_1$, using the original three PARI basis ideals $g_1,g_2,g_3$ of orders $(27,9,3)$. For $(x,y,z)$ in this basis, take the first condition that holds.

| Condition | First capitulation layer | Count |
| --- | ---: | ---: |
| $(x,y,z)=(0,0,0)$ | 1 | 1 |
| $9\mid x$, $3\mid y$, $x/9-y/3+z\equiv0\pmod3$ | 3 | 8 |
| $x-3y\equiv0\pmod9$ | 4 | 72 |
| $3\mid x$ | 5 | 162 |
| all other classes | 6 | 486 |

The first layer is measured from $F_1$ and the identity is included. The complete named table is in [first-capitulation.csv](first-capitulation.csv).

```sh
python3 -I -B -S sextic-filtration/verify.py --output "$(mktemp -d)"
```

The entry point uses the [standalone package dependencies](../README.md#run). It replays the tower and transfer check, rebuilds the original Euler products for two disjoint three-prime batches, and matches the regenerated 729-row CSV byte for byte. It writes the exact HNF inputs, actual outputs and a JSON receipt. The options `--gp`, `--cc`, `--include`, `--mpfr-lib`, and `--rerun-classgroups` are as in the main tower verifier.

## The actual ideal basis and direction

The original sextic polynomial and integral basis, the three ideal HNFs, and the coordinates of the principal powers appear in [`data/low-layers.txt`](../data/low-layers.txt). The [class-group input](../data/low-layers.gp) certifies the ordinary class group by `bnfcertify`. In this supplement, `nfinit`, `idealpow` and `idealhnf` additionally check in that basis that $(\beta_i)=g_i^{m_i}$ with $(m_1,m_2,m_3)=(27,9,3)$. The ideal norms are $269,33792587,1621043$. The original primitive element is $t-\sqrt{895449}$ for $t=\zeta_9+\zeta_9^{-1}$. All embedding evaluations retain the same sign of the quadratic root and the chosen cyclotomic orientation $\zeta_9\mapsto\zeta_9^4$.

For each split prime and each cyclotomic shift, let the $i$th right-hand side be $(M/m_i)\log(\beta_i/\tau\beta_i)\pmod M$ at that shift, where $M=3^h$ and $\tau$ fixes the cyclotomic subfield. On $F_1$ the right-hand side varies with the shift modulo 3. If $g_i$ principalizes, the ratio of its certified power generator to the same power of a new generator is a unit. Taking the quotient by its quadratic conjugate and raising to $M/m_i$ puts this unit in the cyclotomic unit image modulo $M$th powers, since $243\mid M/27$ for both precisions. The equations for an arbitrary product follow by the same argument using a common 27th power and the certified powers of the three ideals. Thus the residue equations are necessary for capitulation, with one shared exponent vector across all shifts and all primes.

| Precision $h$ | Split primes | Local passing classes in layers 2, 3, 4 |
| --- | --- | --- |
| 8 | 27416857483, 50917021039, 109667429929 | 1, 9, 81 |
| 9 | 58750408891, 258501799117, 305502126229 | 1, 9, 81 |

The exact integer HNF of the unit matrix with $MI$ attached tests whether a proposed right-hand side is in its modular column span. At each layer both batches are tested on all 729 class coordinates. Each selects the same plane

$$K_3=\langle(9,3,0),(18,0,1)\rangle.$$

Reversing just the cyclotomic shift on the right-hand sides rejects $(18,0,1)$ in both batches. At precision 9 that wrong test still accepts nine coordinates, so matching the count alone would miss the error.

## From passing classes to exact kernels

The [certified transfer computation](../README.md#ideal-transfer-and-capitulation-v110) gives the true kernel orders $1,9,81,243,729$ for layers 2 through 6, and gives exponent 9 in layer 5. It uses the already certified stable module and the exact norm and extension formulas. The necessary local conditions return exactly the true kernel sizes through layer 4, so the named local kernels are exact there.

There is also a relative norm check on layer 4. Tripling a layer-4 capitulating class lands in $K_3$. In the true sextic group the preimage of $K_3$ under tripling has exactly 81 elements, so it is the entire layer-4 kernel. The size and exponent in layer 5 force its kernel to be all of $A_1[9]$. Layer 6 has the whole group as its kernel. These steps give the stated first-layer conditions; the direct residue computations reach layer 4 and the transfer calculation gives the remaining layers.
