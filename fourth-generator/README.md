# An explicit fourth-layer ideal generator

Let $F=\mathbb Q(\sqrt{895449})$, $K=F\mathbb Q(\zeta_{243})^+$, $t=\zeta_{243}+\zeta_{243}^{-1}$, and $w=(\sqrt{895449}-1)/2$. Here $K$ is the fourth layer above $F$. The ideal $Q=(5,w-1)$ of $F$ has an explicit generator in $K$. The supplied `candidate.json` gives

$$G=\frac{A(t)+\sqrt{895449}\,B(t)}{6},$$

with the 81 coefficients of each of $A$ and $B$ listed in ascending order. The square root is positive in the chosen real embedding.

```sh
python3 -I -B -S fourth-generator/verify.py --candidate fourth-generator/candidate.json
```

The checker uses only the Python standard library and exact integer arithmetic. It derives the real cyclotomic polynomial $S_{81}(t)+1$, where $S_{3j}=S_j^3-3S_j$ and $S_1=t$. It verifies the following identities by polynomial multiplication and coefficient reduction.

1. Put $\alpha=9745595775151-20619453606w$. In the quadratic base, $Q^3$ has HNF columns $(125,0)$ and $(54,1)$ in the basis $1,w$. These columns come from the unique lift of $w\equiv1\bmod5$ to a root modulo 125. The checker verifies that $\alpha$ belongs to this ideal and has norm $-125$, so $(\alpha)=Q^3$.
2. The norm $G\tau G$ is $-5$, where $\tau$ is the quadratic conjugation fixing the cyclotomic subfield. Consequently $Z=G^3/\alpha$ satisfies $Z\tau Z=1$. Its relative trace has integral coefficients in the power basis of $t$.
3. The monic polynomial with roots $Z$ and $\tau Z$ has integral coefficients, so both are algebraic integers and $Z$ is a unit. It follows that $(G)^3=(\alpha)=(Q\mathcal O_K)^3$. The fractional ideal group is torsion free, giving $(G)=Q\mathcal O_K$.

The verifier checks two altered inputs. Replacing $G$ with $G+1$ fails the norm identity. Conjugating $G$ preserves the norm but fails the trace test for the specified $Q$.

## The complete capitulation kernel in layer 4

For $P=(2,w)$, the independent [third-layer generator](../ideal-generator/README.md) makes $P^3Q$ principal in layer 3. Extending it to layer 4 and dividing by $G$ gives a generator of $P^3$ there. This proves that $\langle[P^3],[Q]\rangle$ is in the layer-4 kernel.

For the converse, if $P^iQ^j$ is principal in layer 4, its relative norm to layer 3 is principal. That norm ideal has class $[P^{3i}]$ because $[Q]^3=1$. The [three-prime finite descent](../finite-descent/README.md) gives the exact layer-3 kernel $\langle[P^3Q]\rangle$, which has trivial intersection with the $[P^3]$ axis. Thus $3\mid i$, proving the reverse inclusion. The complete layer-4 kernel has 9 elements among the 27 base classes. The proof uses a quadratic class-group certification and a third-layer local residue computation.

To replay the whole inference, including the finite descent, from the package root use the commands below. The finite descent command uses PARI/GP for the quadratic certification. The generator verifier runs the preceding third-layer identity directly and enumerates the norm preimage on all 27 base classes.

```sh
out=$(mktemp -d)
python3 -I -B -S finite-descent/verify.py --output "$out/descent"
python3 -I -B -S fourth-generator/verify.py \
  --candidate fourth-generator/candidate.json \
  --output "$out/fourth.json" \
  --prior ideal-generator/verify.py ideal-generator/candidate.json "$out/descent/receipt.json"
```
