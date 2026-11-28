# An explicit ideal generator in the third cyclotomic layer

This supplement accompanies the arithmetic certificate for discriminant 895449. It verifies an explicit generator of the extended ideal $I=P^3Q$ in $K=\mathbb Q(t,\sqrt{895449})$, where $t=\zeta_{81}+\zeta_{81}^{-1}$, $w=(\sqrt{895449}-1)/2$, $P=(2,w)$, and $Q=(5,w-1)$.

The three files are self-contained. Use Python 3.10 or later with only the standard library.

```sh
python3 -I -B -S verify.py candidate.json
```

The integers in `numerator_a` and `numerator_b` are the ascending power coefficients of $A(t)$ and $B(t)$. The candidate is $G=(A(t)+\sqrt{895449}\,B(t))/6$. The verification uses exact integer polynomial arithmetic and no numerical reconstruction.

In the quadratic field, $w^2+w=223862$ and $\mathbb Z[w]$ is the ring of integers. Simple-root Hensel lifting verifies the two oriented prime-power ideals in the basis $1,w$. By the Chinese remainder theorem the HNF columns of $I^3$ form the matrix $[64000,31054;0,1]$. Substitution in this lattice and equality of indices prove

$$
 I^3=(\alpha),\qquad \alpha=479366073382-1014229067w,\qquad N(\alpha)=64000.
$$

For the upper field, the verifier generates the monic polynomial $S_{27}(t)+1$, where $S_0=2$, $S_1=t$, and $S_{n+1}=tS_n-S_{n-1}$. This is the degree-27 minimal polynomial of $\zeta_{81}+\zeta_{81}^{-1}$. The extension obtained by adjoining $\sqrt{895449}$ has degree two over that field. Write $\tau$ for its involution. Exact remainders verify $G\tau(G)=40$ and $Z+\tau(Z)\in\mathbb Z[t]$ for $Z=G^3/\alpha$. Since $Z\tau(Z)=40^3/64000=1$, both $Z$ and its inverse are integral by the same monic quadratic equation. Therefore $(G)^3=(\alpha)=I^3\mathcal O_K$. The fractional ideal group is torsion-free, so $(G)=I\mathcal O_K$.

The conjugate candidate preserves the relative norm 40 but fails trace integrality. The shifted candidate $G+1$ fails the norm test. These checks distinguish the orientation of the ideal and the role of each exact identity.
