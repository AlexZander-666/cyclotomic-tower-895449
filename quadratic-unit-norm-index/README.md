# Quadratic unit norm index certificates

This standalone Python certificate accompanies the discriminant 895449 tower. It needs Python 3.10 or later and uses only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py | cmp - evidence.json
```

The program proves the ordinary class number is one in the real \(3\)-power cyclotomic fields of degrees \(1,3,9\). For degree nine, the polynomial \(C_9(T)+1\) has power-basis discriminant \(3^{22}\), giving Minkowski bound \(4480/27\). The program enumerates every possible prime ideal below that bound and checks a principal generator by a fraction-free integer determinant at each rational prime. Conjugation supplies the other primes over each completely split rational prime. The shifted polynomial is Eisenstein and the ramified prime over 3 has generator \(2-t\).

The index table covers four example layers. Its arithmetic interpretation uses the ordinary class number of the real cyclotomic base being odd. This parity is supplied for all positive layers by [Morisawa, Theorem C](https://www.impan.pl/shop/en/publication/transaction/download/product/82111). The two finite ramified places, the residue character at 3, and [Lemmermeyer's strongly ambiguous class number formula](https://arxiv.org/pdf/1309.1071) give index two in the positive units. Thus the resulting elementary two-quotient has rank \(3^k-1\). The standalone verifier computes class numbers only for \(k=0,1,2\).

The second part checks \(\Phi_{3^j}\) over \(\mathbb F_2\) for \(j\le5\), and the two compositions of norm and inclusion in the abstract augmentation model for \(0\le k<n\le5\). These are finite model checks. They use neither full-unit computations in the quadratic extensions nor compatible choices of their fundamental units.
