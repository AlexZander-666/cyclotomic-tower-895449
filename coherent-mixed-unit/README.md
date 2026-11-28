# Coherent mixed unit at discriminant 895449

This standalone certificate checks one mixed unit in the directed sextic field, its descent to the quadratic layer, and the first three real cyclotomic unit orbits. The archive binds the original mixed-unit calculation, its independent primitive-field check, and the separately certified bottom-field unit bases.

## Replay

From this directory, use Python 3.10 or later and choose a new output path.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B -S verify.py --output replay
~~~

The default command has no Python package or PARI/GP dependency. It verifies the exact arithmetic against the bundled certified PARI/GP transcripts. With PARI/GP 2.15.4 available, this command also reruns and compares each of the three bottom-field certification transcripts and the directed primitive sextic calculation.

~~~sh
python3 -I -B -S verify.py --gp gp --output replay-with-pari
~~~

## Checks

Write `t = zeta_9 + zeta_9^(-1)` and `s = sqrt(895449)`. The sextic field uses the ordered basis `1, t, t^2, s, st, st^2`. The conjugation `tau` changes the sign of `s`. The chosen generator `gamma` fixes `s` and sends `t` to `2-t-t^2`.

- The unit `w1 = f2^(-4) (f3 f4)^(-9)` is reconstructed from the certified sextic fundamental-unit basis, where `f2=t`. Its quadratic norm is `-t` and its norm to the quadratic layer is `w0=1`. The verifier checks integrality of the unit and its inverse, both unit-lattice presentations, the signed relative-unit ratio, and the original cyclotomic norm orientation.
- Replacing `w1` by `-w1` preserves the quadratic norm and changes the norm to the quadratic layer to `-1`. Twisting by `gamma` or taking the inverse changes the chosen quadratic norm.
- In the first three real cyclotomic fields, the signed orbit of `-(zeta+zeta^(-1))` has ranks 0, 2, and 8 modulo squares in the units of absolute norm +1. The checker reconstructs all listed powers, adjacent norms, and sign controls from the bundled GP data, and identifies the layer-one orbit in the sextic field.

The explicit mixed units cover layers 0 and 1. The real cyclotomic base-field computations cover layers 0 through 2.
