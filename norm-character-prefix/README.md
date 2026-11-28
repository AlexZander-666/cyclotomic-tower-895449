# First missing conductor-nine character component

This certificate compares two exact finite-field constructions for the
quadratic characters of \(-t_k\), where
\(t_k=\zeta_{3^{k+1}}+\zeta_{3^{k+1}}^{-1}\).
Put \(a(s)=v_3(s^2-1)-1\). The complete increasing prefix in
this replay consists of the rational primes
\(s\le37691\), \(s\equiv3\pmod4\), and \(s\equiv\pm1\pmod{27}\).
Every prime in this list has \(a(s)\ge2\).

| Increasing prime family in the replay | First missing conductor-nine component in layer 2 | Exact depth \(a(s)\) | Directed nine bits | Ordinal |
| --- | ---: | ---: | --- | ---: |
| All qualifying primes with \(a(s)\ge2\) | 6967 | 3 | 110110110 | 55 |
| Qualifying primes with exact \(a(s)=2\) | 37691 | 2 | 101101101 | 146 |

The two algorithms verify all 226 rows of the full ordered prefix,
including the 146 exact-depth-two rows. In both constructions the nine
roots start at the least root and follow the fourth-power cyclotomic
action. One algorithm enumerates polynomial roots and averages the
resulting character vector over subgroups. The other constructs
primitive cyclotomic roots in \(\mathbf F_s\) or \(\mathbf F_{s^2}\)
and obtains the conductor components by binary polynomial division.
A missing conductor-nine component in layer 2 is equivalent to the
nine character bits having period dividing three. The two codes also
check all split layers for the two witnesses and the adjacent
norm-character projections.

The replay counts even-parity bit vectors separately in finite
models of sizes \(4\) and \(256\). For increasing conductor order, the
presence-mask counts at depth two are \((1,63,3,189)\) for
\(00,01,10,11\). These are finite combinatorial counts. The software
documents the ordered prime prefix and the finite models.

## Replay

The verifier uses Python 3.10 or later and the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py --output "$(mktemp -d)/replay"
~~~

The new directory contains the full prefix CSV and a machine-readable
receipt. The parity-preserving two-bit control changes a missing
component to a present one, so checking the parity alone would fail.

Files in this supplement are available under the [Apache License 2.0](LICENSE).
