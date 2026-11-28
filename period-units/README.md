# Exact oriented cyclotomic units through layer six

For \(q=298483\), take \(s=\sum_{a=1}^{q-1}(a/q)\zeta_q^a\), so \(s^2=-q\). The compressed integer pair gives the two directed factors
\[
F_\pm(Y)=\prod_{(a/q)=\pm1}(1-Y\zeta_q^a)
         =(A(Y)\pm sB(Y))/2 .
\]
The verifier checks all 298,483 coefficients of \(A^2+qB^2=4\Phi_q\) over the integers. The constants \((2,0)\) and linear coefficients \((1,-1)\) fix the sign and ordering. The implementation uses the reciprocal-product convention. [R. P. Brent, *On Computing Factors of Cyclotomic Polynomials*, §2.2 and §4.2](https://maths-people.anu.edu.au/~brent/pub/pub135.html)

For layers \(0\le n\le6\), the seven compressed coordinate files give the original unit \(U=F_+(X)/F_-(X)\) in \(\mathbb Z[w][X]/(\Phi_{3^{n+1}}(X))\), with \(w=(1+s)/2\) and \(w^2-w+(q+1)/4=0\). In layer 6 each integer block has 1,458 coefficients. The C checker verifies the geometric inverse for \(\Phi_q(X)\), the unit and conjugation relations, the full orbit under \(X\mapsto X^4\), and the inverse relation for each adjacent norm. The signed embedding of the real quadratic base is fixed by \(\sqrt{895449}=-s(X^{3^n}-X^{-3^n})\).

At three split primes the verifier independently recomputes both original Legendre products in every sixth- and fifth-layer orbit row and compares them to the Gauss pair. This covers 2,187 sixth-layer factor pairs and 729 fifth-layer pairs. The sixth-layer oriented units, residue logarithms and crossed adjacent norms are also checked. Reversing the sign of \(B\) swaps the two factors and is rejected in all 2,916 rows. The scope is arithmetic for these units and finite comparison orbits. Principal generators and capitulation in layer 6 require additional certificates.

## Replay

Use Linux with Python 3.11 or later, a C17 compiler with 128-bit integers, and FLINT 3.x and GMP development libraries. Run from the repository root with an empty output directory.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S period-units/verify.py --output "$(mktemp -d)"
~~~

Set <code>--flint-prefix</code> to the dependency prefix if FLINT is outside the system include and library paths. Use <code>--rebuild-pair</code> to regenerate the integer pair from the two truncated series and CRT as well. The archive contains source and mathematical data.

## Coordinate formats

The files <code>data/n0.json.gz</code> through <code>data/n6.json.gz</code> are UTF-8 JSON compressed with gzip. For each \(a(X)+w b(X)\), the lists hold exact signed integers in ascending powers of \(X\). [Coordinate hashes and scope](data/manifest.json)

The XZ-compressed pair starts with eight bytes <code>GPABv1\0\0</code> followed by three unsigned 64-bit little-endian integers \(q,m,\lfloor m/2\rfloor+1\), where \(m=(q-1)/2\). For each lower index the file interleaves \(A_i,B_i\). Each coefficient starts with an unsigned 32-bit little-endian word whose high bit is its sign and whose low 31 bits give the length in bytes of the following little-endian magnitude. The omitted indices follow \(A_{m-i}=-A_i,\ B_{m-i}=B_i\). The saved original comparison rows carry their input roots and the raw product hashes. [Source and conventions](data/sources.json)
