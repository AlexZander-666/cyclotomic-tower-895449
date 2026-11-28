/* Evaluate the two original cyclotomic products at every sixth-layer orbit point. */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { q = 298483 };

static uint64_t mul_mod(uint64_t a, uint64_t b, uint64_t p)
{
    return (uint64_t)((__uint128_t)a * b % p);
}

int main(int argc, char **argv)
{
    if (argc != 5) {
        fputs("usage: split-original p z x orbit_size\n", stderr);
        return 2;
    }
    const uint64_t p = strtoull(argv[1], NULL, 10);
    const uint64_t z = strtoull(argv[2], NULL, 10);
    const uint64_t x0 = strtoull(argv[3], NULL, 10);
    const size_t orbit_size = strtoul(argv[4], NULL, 10);
    if (p < 3 || p >= (UINT64_C(1) << 62) || z == 0 || z >= p || x0 == 0 || x0 >= p ||
        (orbit_size != 243 && orbit_size != 729))
        return 2;

    static unsigned char square[q];
    static uint64_t positive[(q - 1) / 2], negative[(q - 1) / 2];
    for (uint64_t a = 1; a <= (q - 1) / 2; ++a)
        square[a * a % q] = 1;
    size_t ip = 0, in = 0;
    uint64_t z_power = 1;
    for (size_t a = 1; a < q; ++a) {
        z_power = mul_mod(z_power, z, p);
        if (square[a])
            positive[ip++] = z_power;
        else
            negative[in++] = z_power;
    }
    if (ip != (q - 1) / 2 || in != ip || mul_mod(z_power, z, p) != 1)
        return 2;

    uint64_t x = x0;
    for (size_t j = 0; j < orbit_size; ++j) {
        uint64_t plus = 1, minus = 1;
        for (size_t a = 0; a < ip; ++a) {
            const uint64_t plus_term = mul_mod(x, positive[a], p);
            const uint64_t minus_term = mul_mod(x, negative[a], p);
            if (plus_term == 1 || minus_term == 1)
                return 2;
            plus = mul_mod(plus, p + 1 - plus_term, p);
            minus = mul_mod(minus, p + 1 - minus_term, p);
        }
        printf("%zu %" PRIu64 " %" PRIu64 " %" PRIu64 "\n", j, x, plus, minus);
        x = mul_mod(x, x, p);
        x = mul_mod(x, x, p);
    }
    return x == x0 ? 0 : 1;
}
