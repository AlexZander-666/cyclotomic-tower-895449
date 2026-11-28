# Directed Hilbert matrices in the degree-nine real cyclotomic field

This supplement replays two finite reciprocity computations at
\(s=379\) and \(s=107\) in
\(H=\mathbf Q(t)\), \(t=\zeta_{27}+\zeta_{27}^{-1}\).
The real cyclotomic polynomial is \(C_9(t)+1\), where
\(C_j(z+z^{-1})=z^j+z^{-j}\). PARI/GP certifies the base
class number, integral basis and inert dyadic prime.

Use roots \(r_i=C_{4^i}(r_0)\) modulo \(s\), with \(r_0\) the
least root. The corresponding prime is \(q_i=(s,t-r_i)\).
The generator at \(q_0\) is corrected to be totally positive
by refining rational brackets for the nine real roots.
Use the inverse Galois translates \(\pi_i=\gamma^{-i}\pi_0\)
so that the generators and prime labels agree. The Hermite
forms, rational norms and generator signs are checked.

The code computes the dyadic parameters
\(c_i=(\pi_i^{511}-1)/2\bmod2\) and forms
\[
 C_{ij}=\operatorname{Tr}_{\mathbf F_{2^9}/\mathbf F_2}(c_ic_j),
 \qquad
 (-1)^{R_{ij}}=(\pi_j,3s)_{q_i}.
\]
Thus \(R\) has a prime index on each row and a generator index
on each column. On the diagonal the tame computation lifts
\(r_i\) to a root modulo \(s^2\) before dividing the evaluation
of \(\pi_i\) by \(s\). PARI's local Hilbert-symbol computation
checks the full \(R\), the dyadic Gram matrix, and the two
off-diagonal tame symbols for every pair. In both cases the
replay verifies
\[
 R+R^{\mathsf T}= I+C \quad\text{over }\mathbf F_2.
\]

| \(s\) | Positive unit character rank | Full unit character rank | Missing dimension | Rank of \(R\) on that subspace |
| ---: | ---: | ---: | ---: | ---: |
| 379 | 6 | 7 | 2 | 2 |
| 107 | 8 | 9 | 0 | 0 |

At \(379\), the missing subspace is the \(\Phi_3\) constituent and
the columns of the restricted map in the chosen basis are
\((1,1)^\mathsf T,(1,0)^\mathsf T\). The upper and lower witness
entries are \(R_{0,1}=1\) and \(R_{1,0}=0\). The parity control
flips a single asymmetric entry and detects two failed identities.
Dropping the identity term causes all nine diagonal identities to
fail. The independent finite controls also exercise self-duality
and two counterexamples to inferences without its hypotheses.

## Replay

Use Python 3.10 or later and the standard library. This mode consumes
the checked PARI transcripts and independently recomputes the exact
polynomial arithmetic, finite-field ranks and matrices.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py --output "$(mktemp -d)/replay"
~~~

To regenerate the two transcripts byte for byte, use PARI/GP 2.15.4.

~~~sh
python3 -I -B -S verify.py --gp gp --output "$(mktemp -d)/recertified"
~~~

The two samples are finite checks in the degree-nine base field.
The general arithmetic theorem is outside this software replay.
The exercises and data are licensed under [Apache License 2.0](LICENSE).
