# Two explicit unit norm preimages for \(s=7, k=1\)

Let \(L=\mathbb Q(\zeta_{63})^+\), \(t=\zeta_9+\zeta_9^{-1}\), \(d=\sqrt{21}>0\) in the standard embedding, \(H=\mathbb Q(t)\), and \(F=H(d)\). In \(\mathbb Q[x]/\Phi_{63}(x)\) the checker takes \(\zeta_9=x^7\), and computes \(d\) from the quadratic Gauss sum with character \(\left(\frac{21}{\cdot}\right)\). It checks \(d^2=21\) and uses the largest root of the real conductor-21 polynomial to certify its positive orientation.

Write \(\eta_m(2)=\zeta_m^{(m-1)/2}(1+\zeta_m)\) and let \(\sigma_a\) act by \(\zeta_m\mapsto\zeta_m^a\). The real Galois group uses residues modulo 63 up to sign. Exact stabilizers of \(H\) and \(F\) have representatives \([1,8,10,17,19,26]\) and \([1,17,26]\), respectively. The restriction of \(\sigma_8\) generates \(\operatorname{Gal}(F/H)\), and \(\sigma_4\) fixes \(d\) and cycles the three conjugates of \(t\).

| Unit of \(F\) | Exact coordinates | Relative norm to \(H\) | Signs in increasing order of the real root \(t\) |
|---|---|---|---|
| \(v_0=N_{L/F}\eta_{63}(2)\) | \(-t^2/2+d(t^2+2t-2)/6\) | \(-t^2-2t\) | \((+,-,-)\) |
| \(v_1=\sigma_4(v_0)\) | \(-1-t/2+d(4-t-2t^2)/6\) | \(2t^2+t-6\) | \((-,-,+)\) |

The first target is exactly \(N_{L/H}\eta_{63}(2)=\eta_9(2)/\sigma_4\eta_9(2)\), where \(4=7^{-1}\bmod 9\). The test rejects replacement of \(\sigma_4\) by \(\sigma_7\). Minimal polynomials are monic integral with constant term of absolute value one. Both targets have absolute norm \(+1\). The checker isolates the real roots of \(t^3-3t+1\) in rational intervals and uses Sturm counts to rule out any sign change of either target in those intervals. The two negative-sign columns have rank two over \(\mathbb F_2\). Thus the targets give independent square classes of norm-positive units, with explicit unit norm preimages. This certificate covers the stated layer and prime.

## Replay

The only mathematical dependency is PARI/GP. Version 2.15.4 produced the included exact output. The commands also use Bash and standard coreutils. Set `GP_BIN` if the executable is outside `PATH`.

```bash
out=$(mktemp -d)
./replay.sh "$out/replay"
```

The script checks the package hashes, exit status, and exact output. The calculation uses polynomial arithmetic over the rationals and Sturm counting for the real signs. [Expected output](expected.txt)

This supplement and its included license are self-contained.
