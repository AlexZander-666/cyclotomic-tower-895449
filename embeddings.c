/* Direct Legendre products and outward-rounded logarithms at all real embeddings. */
#include <inttypes.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { Q = 298483, M = 27, D = Q * M, DEGREE = 9, SCALE_BITS = 20 };

static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t p)
{
    return (uint64_t)((__uint128_t)a * b % p);
}

static uint64_t power(uint64_t a, uint64_t k, uint64_t p)
{
    uint64_t out = 1;
    while (k) {
        if (k & 1)
            out = mulmod(out, a, p);
        k /= 2;
        a = mulmod(a, a, p);
    }
    return out;
}

static int initialize_signs(int8_t chi[Q])
{
    long sum = 0;
    for (int a = 1; a < Q; ++a) {
        uint64_t symbol = power((uint64_t)a, (Q - 1) / 2, Q);
        if (symbol == 1)
            chi[a] = 1;
        else if (symbol == Q - 1)
            chi[a] = -1;
        else
            return 0;
        sum += chi[a];
    }
    return sum == 0 && chi[3] == -1;
}

static int log_bounds(const int8_t chi[Q])
{
    printf("MPFR %s %d\n", mpfr_get_version(), SCALE_BITS);
    mpfr_t low, high, sum_low, sum_high;
    mpfr_inits2(96, low, high, sum_low, sum_high, (mpfr_ptr) NULL);
    unsigned k = 1;
    for (unsigned j = 0; j < DEGREE; ++j) {
        mpfr_set_ui(sum_low, 0, MPFR_RNDN);
        mpfr_set_ui(sum_high, 0, MPFR_RNDN);
        for (unsigned a = 1; a < Q; ++a) {
            unsigned r = (k * Q + a * M) % D;
            if (2 * r > D)
                r = D - r;
            if (r == 0 || 2 * r >= D)
                return 1;
            mpfr_set_ui(low, r, MPFR_RNDN);
            mpfr_set_ui(high, r, MPFR_RNDN);
            mpfr_div_ui(low, low, D, MPFR_RNDD);
            mpfr_div_ui(high, high, D, MPFR_RNDU);
            if (mpfr_cmp_ui_2exp(low, 0, 0) <= 0 || mpfr_cmp_ui_2exp(high, 1, -1) > 0)
                return 1;
            mpfr_sinpi(low, low, MPFR_RNDD);
            mpfr_sinpi(high, high, MPFR_RNDU);
            mpfr_log2(low, low, MPFR_RNDD);
            mpfr_log2(high, high, MPFR_RNDU);
            if (chi[a] == 1) {
                mpfr_add(sum_low, sum_low, low, MPFR_RNDD);
                mpfr_add(sum_high, sum_high, high, MPFR_RNDU);
            } else {
                mpfr_sub(sum_low, sum_low, high, MPFR_RNDD);
                mpfr_sub(sum_high, sum_high, low, MPFR_RNDU);
            }
        }
        if (!mpfr_number_p(sum_low) || !mpfr_number_p(sum_high))
            return 1;
        mpfr_mul_2ui(sum_low, sum_low, SCALE_BITS, MPFR_RNDD);
        mpfr_mul_2ui(sum_high, sum_high, SCALE_BITS, MPFR_RNDU);
        printf("%u %u %ld %ld\n", j, k,
               mpfr_get_si(sum_low, MPFR_RNDD), mpfr_get_si(sum_high, MPFR_RNDU));
        k = k * 4 % M;
    }
    mpfr_clears(low, high, sum_low, sum_high, (mpfr_ptr) NULL);
    return k == 1 ? 0 : 1;
}

static int residues(const int8_t chi[Q], uint64_t prime, uint64_t x, uint64_t z)
{
    enum { HIGH_ORDER = 243, HIGH_DEGREE = 81 };
    uint64_t gauss = 0;
    uint64_t roots[HIGH_DEGREE];
    uint64_t prod[HIGH_DEGREE][2];
    uint64_t shifted[HIGH_DEGREE];
    for (unsigned j = 0; j < HIGH_DEGREE; ++j) {
        uint64_t root = power(x, power(4, j, HIGH_ORDER), prime);
        roots[j] = root;
        shifted[j] = root;
        prod[j][0] = 1;
        prod[j][1] = 1;
    }
    uint64_t z_power = 1;
    for (int a = 1; a < Q; ++a) {
        z_power = mulmod(z, z_power, prime);
        gauss = (gauss + (chi[a] == 1 ? z_power : prime - z_power)) % prime;
        unsigned side = chi[a] == 1 ? 0 : 1;
        for (unsigned j = 0; j < HIGH_DEGREE; ++j) {
            shifted[j] = mulmod(shifted[j], z, prime);
            if (shifted[j] == 1)
                return 1;
            prod[j][side] = mulmod(prod[j][side], prime + 1 - shifted[j], prime);
        }
    }
    if (mulmod(z_power, z, prime) != 1)
        return 1;
    printf("GAUSS %" PRIu64 "\n", gauss);
    for (unsigned j = 0; j < HIGH_DEGREE; ++j)
        printf("%u %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
               j, roots[j], prod[j][0], prod[j][1]);
    return 0;
}

int main(int argc, char **argv)
{
    int8_t *chi = calloc(Q, sizeof(*chi));
    if (!chi || !initialize_signs(chi)) {
        free(chi);
        return 1;
    }
    int result = 2;
    if (argc == 2 && strcmp(argv[1], "logbounds") == 0)
        result = log_bounds(chi);
    if (argc == 4) {
        uint64_t p = strtoull(argv[1], NULL, 10);
        uint64_t x = strtoull(argv[2], NULL, 10);
        uint64_t z = strtoull(argv[3], NULL, 10);
        if (p > D && p < (UINT64_C(1) << 62) && x > 0 && x < p && z > 0 && z < p)
            result = residues(chi, p, x, z);
    }
    free(chi);
    return result;
}
