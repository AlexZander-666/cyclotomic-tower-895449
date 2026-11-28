# Quotient trace in Lean 4

For an additive commutative group \(M\) and commuting additive endomorphisms
\(D,Q\), the map induced by \(Q\) sends \(M/DM\) into the kernel of the
descended \(D\) on \(M/DQM\). This supplement constructs that map and
identifies its kernel with \(\ker Q/D(\ker(DQ))\) and its cokernel with
\(\ker D/Q(\ker(DQ))\). It proves both kernel–image intersection
identities and checks the quotient maps on representatives.

The geometric-sum calculation specializes this construction to
\(D=\gamma^{3^k}-1\) and
\(Q=\sum_{j<3^g}(\gamma^{3^k})^j\) for any gap \(g\). Their two products
equal \(\gamma^{3^{k+g}}-1\). The formal results concern the additive-group
calculation. The arithmetic identification of ideal maps and their
interpretation in Tate cohomology are separate results.

## Replay

Use Git, Bash, Python 3 and Lean 4.33.1. The following commands run from this
directory and create a Mathlib checkout and a fresh output directory. An
already built checkout of the same Mathlib revision can be used in its place.

```sh
git clone https://github.com/leanprover-community/mathlib4.git mathlib4
git -C mathlib4 checkout --detach 0df444a360eaa60ab8c11dca51a86af692955474
(cd mathlib4 && lake exe cache get)
./check.sh mathlib4 replay
```

The check compiles the proof, checks the declarations and their transitive
axioms in a separate Lean invocation, then runs `leanchecker`. The expected
final line is `Verified 22 declarations and replayed TateQuotient`. The
compile, statement, and kernel logs are written to the output directory.
The standard axiom set permitted by the check consists of `propext`,
`Classical.choice` and `Quot.sound`.

The files in this supplement are available under [Apache License 2.0](LICENSE).
