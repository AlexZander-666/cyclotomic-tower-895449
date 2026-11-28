# Exact cyclotomic unit norms and finite integral lifts

This package checks cyclotomic unit products for the primes 7 and 19. Put \(H_k=\mathbf Q(\zeta_{3^{k+1}})^+\), \(F_k=H_k(\sqrt{3s})\), and \(L_k=\mathbf Q(\zeta_{s3^{k+1}})^+\). The calculation constructs real circular units in \(L_k\) and their exact norms in \(F_k\) and \(H_k\). It checks the inverse Frobenius factor in the horizontal distribution identity, as well as unit inverses and real sign matrices.

| Prime \(s\) | Layer \(k\) | Circular parameters \(b\) | Sign-orbit rank |
|---:|---:|---|---:|
| 7 | 2 | 2, 4, 5 | 8 |
| 19 | 1 | 2, 4, 5 | 0 |
| 19 | 2 | 2, 4, 5 | 6 |

For \(b=2\), the passages \(0\to1\) and \(1\to2\) for 7 and \(1\to2\) for 19 are checked in the integer cyclotomic quotient and independently in PARI/GP. Corresponding consecutive sign-column ranks are \(0\to2\), \(2\to8\), and \(0\to6\). The program matches all the exact lower elements, upper elements, and vertical norm images across both implementations.

The signed lift example in the first three fields for 7 uses the order-\(3^k\) lift of Frobenius on \(H_k\) that fixes \(F_0\). It checks exact vertical norms and explicit horizontal square factors. Substituting the arithmetic Frobenius on \(F_k\) or the unrepaired 0/1 exponents breaks both exact vertical equalities in the example.

The separate coefficient check exhausts 256 compatible sequences over layers 0–2 and 64 over layers 1–2 with initial modulus \(T^3-1\). In these finite models, adding the even integral discrepancy to one coefficient in each projection fibre preserves the prescribed parities and gives the exact projection. A single nonzero sequence is evaluated in the actual number fields. These are finite arithmetic checks for the listed layers and inputs.

## Offline replay

Use Python 3.10 or later and PARI/GP. The reference calculation used GP 2.15.4. The script requires Python assertions enabled. Set `GP_BIN` or use `--gp` if the executable is outside `PATH`.

```bash
sha256sum -c SHA256SUMS
out=$(mktemp -d)
python3 -I -B -S verify.py "$out/replay"
cat "$out/replay/receipt.json"
```

Exact coefficient tables, finite-model summaries, and the reference signed-lift output are included under `expected/`.
