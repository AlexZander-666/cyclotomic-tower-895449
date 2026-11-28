# The complete 81-class fourth-layer sextic kernel

Let $F_n=\mathbb Q(\sqrt{895449})\mathbb Q(\zeta_{3^{n+1}})^+$. In the original ideal basis $(g_1,g_2,g_3)$ for the sextic field $F_1$, the ideal $I=g_1^3g_2$ has class coordinates $(3,1,0)$ of order 9. This supplement verifies a generator $G$ of $I\mathcal O_{F_4}$ and gives generators of the standard ideal representatives of all 81 classes in the kernel of $\operatorname{Cl}(F_1)\to\operatorname{Cl}(F_4)$.

```sh
python3 -I -B -S sextic-fourth/verify.py --output "$(mktemp -d)"
```

The replay uses Python and PARI/GP. It verifies the explicit main candidate, replays the [third-layer kernel](../sextic-generator/README.md), and checks the HNF of each ideal correction. The [81-row table](representatives.csv) lists the exact exponents. The output contains the regenerated table, the GP input and actual output, and a JSON receipt. No additional class group computation above the sextic field is used.

## Exact fourth-layer generator

Set $t_n=\zeta_{3^{n+1}}+\zeta_{3^{n+1}}^{-1}$. The two blocks in `candidate.json` have 81 ascending integer coefficients and common denominator 6. They represent $G=(A(t_4)+\sqrt{895449}\,B(t_4))/6$. The checker constructs the cyclotomic relation $S_{81}(t_4)+1$ and evaluates exact integer products and traces, where $S_j(X+X^{-1})=X^j+X^{-j}$.

From the [certified sextic transcript](../data/low-layers.txt), the principal generators $\beta_1,\beta_2$ satisfy $(\beta_1)=g_1^{27}$ and $(\beta_2)=g_2^9$. The replay checks their HNFs and rebuilds $\beta=\beta_1\beta_2$ so that $I^9=(\beta)$. For quadratic conjugation $\tau$ fixing the cyclotomic subfield, `cubic-norm.json` supplies the coordinates of $\kappa$ and $u$, which the verifier checks by $\beta\tau\beta=\kappa^9u$. The elements $u$ and $u^{-1}$ are integral in the cubic power basis, so $I\tau I=(\kappa)$ by torsion freeness of the fractional ideal group.

The exact equations give $G\tau G=\kappa u$. The relative norms of $G^9/\beta$ and $G^9/(\beta u^4)$ are respectively the integral unit $u^8$ and 1. Both traces are integral. The relative quadratic equations then prove that the two quotients are units, so $(G)=I\mathcal O_{F_4}$. The verifier also computes an independent third-power check. It reconstructs a sextic generator $\rho$ of $I^3(P^3Q)\mathcal O_{F_1}$ by exact HNF. With the [explicit third-layer generator](../ideal-generator/README.md) $H_3$ of $P^3Q$, the quotient $\eta=\rho/H_3$ generates $I^3$. The trace of $G^3/\eta$ is integral and its relative norm is a nonconstant integral unit with explicit integral inverse.

Adding one to $G$ changes its norm. Conjugating $G$ preserves the norm but makes the reduced denominators of the two ninth-power traces equal to $(269\cdot467)^9$, and that of the third-power trace equal to $(269\cdot467)^3$. The original ideal HNFs identify the two branches at 269: $g_1$ occurs with exponent 3 in $I$, while $g_2$ contributes exponent 2 on the other branch. The norm of $g_2$ is $269^2\cdot467$ and the 467 branch occurs with exponent 1. Thus the norm-one branch differences are one at both unramified primes. The two terms of each wrong trace have opposite valuations and cannot cancel their poles.

## All standard ideal representatives

The relative norm sends a class in the fourth-layer kernel to its triple in the already certified third-layer kernel. This bounds the fourth-layer kernel by the 81-element norm preimage. The new generator $G$ and the earlier explicit generators $G_Q$ of $Q$ in layer 4 and $G_J$ of $J=g_1^{18}g_3$ in layer 3 give the full preimage. Their source coordinates are $(3,1,0)$, $(9,6,0)$ and $(18,0,1)$. The three directions have respective orders $9,3,3$, and the replay checks that the 81 combinations are distinct and cover the preimage.

The replay computes a sextic element $\theta$ satisfying $(\theta)=(Q\mathcal O_{F_1})/(g_1^9g_2^6)$. It checks the oriented HNF of this fractional ideal and rejects reciprocal and conjugate controls. For $(a,b,c)$ in the ranges $0\le a<9$, $0\le b,c<3$, set $A=3a+9b+18c$ and $B=a+6b$. Then

$$
\frac{G^aG_Q^bG_J^c}{\theta^b\beta_1^{\lfloor A/27\rfloor}\beta_2^{\lfloor B/9\rfloor}}
$$

generates the extension of $g_1^{A\bmod27}g_2^{B\bmod9}g_3^c$. Every one of these 81 corrected ideal HNFs is checked in the original sextic field. The checks use the genuine directed generators and their established ideal equalities.

The new nine-class is excluded at layer 3, so no generator lies in $F_3$. A generator in the pure real cyclotomic subfield of $F_4$ would have a conjugation-invariant ideal and hence would force the nontrivial odd-order class of $I$ to equal its inverse. These are the maximal proper subfields of the cyclic field $F_4$. The minimum possible absolute degree of its generator is therefore 162.
