# An explicit fifth-layer ideal generator

Let $F=\mathbb Q(\sqrt{895449})$ and $F_n=F\mathbb Q(\zeta_{3^{n+1}})^+$. Write $t_n=\zeta_{3^{n+1}}+\zeta_{3^{n+1}}^{-1}$, $w=(\sqrt{895449}-1)/2$, $P=(2,w)$ and $Q=(5,w-1)$. The supplied `candidate.json` gives an explicit generator of $P\mathcal O_{F_5}$ in the form

$$G=\frac{A(t_5)+\sqrt{895449}B(t_5)}{6}.$$

Both blocks list 243 integer coefficients in ascending order. The square root is positive at the chosen real embedding. The direct verifier uses only the Python standard library.

```sh
out=$(mktemp -d)
python3 -I -B -S fifth-generator/verify.py \
  --layer3 ideal-generator/candidate.json \
  --layer4 fourth-generator/candidate.json \
  --candidate fifth-generator/candidate.json \
  --output "$out/fifth.json"
```

## Integer equalities

The real cyclotomic polynomial is $S_{243}(t_5)+1$, where $S_1(t)=t$ and $S_{3j}=S_j^3-3S_j$. Since $S_j(X+X^{-1})=X^j+X^{-j}$, this polynomial vanishes at $t_5$ and has the real cyclotomic degree 243. The quadratic field $F$ is ramified at 298483 and a 3-power cyclotomic field is unramified there, so $F_5$ has degree 486. Polynomial composition checks the exact embeddings $t_n=t_{n+1}^3-3t_{n+1}$ for both adjacent layers used here.

Write $\tau$ for the quadratic conjugation fixing the real cyclotomic subfield. The checker verifies $P^9=(\alpha_1)$ with $\alpha_1=-5210-11w$ by a quadratic HNF and $N_{F/\mathbb Q}(\alpha_1)=-512$. It also divides the known [third-layer generator](../ideal-generator/README.md) $H_3$ of $P^3Q$ by the [fourth-layer generator](../fourth-generator/README.md) $G_4$ of $Q$. Their quotient $\eta$ has relative norm $-8$, and $\eta^3/\alpha_1$ has norm 1 and integral relative trace. This gives the ideal identity $(\eta)=P^3$ directly.

For the fifth-layer candidate the verifier checks the signed relative norm $G\tau G=-2$. It then checks the traces of $Z_3=G^3/\eta$ and $Z_9=G^9/\alpha_1$ coefficient by coefficient. In both cases the trace has denominator 1 in the integral power basis and the relative norm is 1. Each $Z$ and its inverse satisfy the monic polynomial $X^2-\operatorname{Tr}(Z)X+1$, so $Z$ is an algebraic unit. Either power identity proves $(G)=P\mathcal O_{F_5}$, because the fractional ideal group is torsion free. The verifier reports digests of both integral trace vectors.

Shifting the candidate to $G+1$ fails the signed norm identity. Quadratic conjugation preserves the norm and changes the reduced trace denominator to 8 and 512 respectively. This checks orientation. At an unramified prime above 2 the two terms in the conjugate trace have unequal valuations, so they cannot cancel. All multiplication, division checks and polynomial reductions use exact arithmetic. The numerical search for the candidate is outside the replay.

## All 27 first capitulation layers

The [quadratic certification and finite descent](../finite-descent/README.md) give the base coordinates $[P^iQ^j]$, with $i\bmod 9$ and $j\bmod 3$, a trivial kernel at layer 2, and the exact diagonal kernel $\langle[P^3Q]\rangle$ at layer 3. A trivial kernel at layer 2 forces one at layer 1. The generators $H_3,G_4$ and the norm to layer 3 give the complete fourth-layer kernel $\langle[P^3],[Q]\rangle$. The generator $G$ makes $P$ principal in layer 5 as well, so every base class has capitulated there.

| First layer | Base classes | Count | Minimal absolute degree of a generator for a nontrivial class |
| --- | --- | ---: | ---: |
| 0 | identity | 1 | — |
| 3 | nonidentity of $\langle[P^3Q]\rangle$ | 2 | 54 |
| 4 | other classes with $3\mid i$ | 6 | 162 |
| 5 | $3\nmid i$ | 18 | 486 |

For a nontrivial class whose first layer is $r$, the minimum degree holds throughout the tower, including for fractional ideals representing that class. Each finite $F_m/\mathbb Q$ is cyclic of order $2\cdot3^m$. If a principal generator in $F_m$ lies in its pure cyclotomic subfield, then $\tau$ fixes the extended ideal. Contracting to $F$ gives $I=\tau I$, impossible for a nontrivial odd-order class because quadratic conjugation inverts it. The generator therefore generates some $F_j$ over $\mathbb Q$. Contracting the principal ideal to $F_j$ shows $j\ge r$. The generator in the first layer realizes the bound.

Replay the whole table with the commands below. PARI/GP is used for the quadratic class-group certification in the finite descent. The rest uses the explicit generators, third-layer residues, and the relative norm between adjacent layers.

```sh
out=$(mktemp -d)
python3 -I -B -S finite-descent/verify.py --output "$out/descent"
python3 -I -B -S fifth-generator/verify.py \
  --layer3 ideal-generator/candidate.json \
  --layer4 fourth-generator/candidate.json \
  --candidate fifth-generator/candidate.json \
  --output "$out/fifth.json" --prior . "$out/descent/receipt.json"
```
