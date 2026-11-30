#include <stdio.h>
#include <string.h>
#include <prime.h>
#include <ff.h>

static uint64 abs_u(int64 v)
{
    return v < 0 ? (uint64)0 - (uint64)v : (uint64)v;
}

// Looks for prime factors of a given curve's discriminant, which are the bad primes
int bad_primes(const invariants *inv, uint64 *primes, int max)
{
    uint64 fp[16];
    int fe[16];
    int k, i;
    if (inv->disc == 0)
        return 0;
    k = factor(abs_u(inv->disc), fp, fe, 16);
    for (i = 0; i < k && i < max; i++)
        primes[i] = fp[i];
    return k < max ? k : max;
}

// Checks if a prime is good for an invariant and prime
int is_good_prime(const invariants *inv, uint64 p)
{
    if (inv->disc == 0)
        return 0;
    return modint(inv->disc, p) != 0;
}

// Returns good primes up to a uint64 bound
int good_primes_upto(const invariants *inv, uint64 bound, uint64 *out, int max)
{
    int cnt = 0;
    uint64 p;
    for (p = 2; p <= bound; p++) {
        if (is_prime(p) && is_good_prime(inv, p)) {
            if (cnt < max)
                out[cnt] = p;
            cnt++;
        }
    }
    return cnt < max ? cnt : max;
}

static void minimal_data(const invariants *inv, uint64 p, int *vd, int *vc4, int *vc6, int *k)
{
    int a = valuation(inv->c4, p);
    int b = valuation(inv->c6, p);
    int d = valuation(inv->disc, p);
    int ka = a / 4;
    int kb = b / 6;
    int kk = ka < kb ? ka : kb;
    *k = kk;
    *vd = d - 12 * kk;
    *vc4 = a - 4 * kk;
    *vc6 = b - 6 * kk;
}

int minimal_disc_valuation(const invariants *inv, uint64 p)
{
    int vd, vc4, vc6, k;
    if (p < 5 || inv->disc == 0)
        return -1;
    minimal_data(inv, p, &vd, &vc4, &vc6, &k);
    return vd;
}

static int neg_is_square(int64 v, uint64 p)
{
    uint64 r = modint(v, p);
    uint64 n = (p - r) % p;
    return powmod(n, (p - 1) / 2, p) == 1;
}

/* Checks the reduction type of the curve, its minimal discrmininant valuation, conductor exponent,
 * and Kodara symbol at some given prime. Good reduction can be handled directly and uses Tate's algorhitm
 * for primes greater or equal to 5 and separate algorhitms for p=2 or p=3 */
prime_info inf_prime(const curve *c, const invariants *inv, uint64 p)
{
    prime_info r;
    int vd, vc4, vc6, k, i;
    memset(&r, 0, sizeof(r));
    r.disc_val_min = -1;
    r.conductor_exp = -1;

    if (is_good_prime(inv, p)) {
        r.type = good;
        r.disc_val_min = 0;
        r.conductor_exp = 0;
        strcpy(r.kodaira, "I0");
        return r;
    }

    if (p >= 5) {
        int64 c6u = inv->c6;
        minimal_data(inv, p, &vd, &vc4, &vc6, &k);
        r.disc_val_min = vd;
        if (vd == 0) {
            r.type = good;
            r.conductor_exp = 0;
            strcpy(r.kodaira, "I0");
            return r;
        }
        if (vc4 == 0) {
            for (i = 0; i < 6 * k; i++)
                c6u /= (int64)p;
            r.type = neg_is_square(c6u, p) ? mult_split : mult_nonsplit;
            r.conductor_exp = 1;
            snprintf(r.kodaira, sizeof(r.kodaira), "I%d", vd);
            return r;
        }
        r.type = additive;
        r.conductor_exp = 2;
        if (vd == 2)
            strcpy(r.kodaira, "II");
        else if (vd == 3)
            strcpy(r.kodaira, "III");
        else if (vd == 4)
            strcpy(r.kodaira, "IV");
        else if (vd == 6)
            strcpy(r.kodaira, "I0*");
        else if (vc4 == 2)
            snprintf(r.kodaira, sizeof(r.kodaira), "I%d*", vd - 6);
        else if (vd == 8)
            strcpy(r.kodaira, "IV*");
        else if (vd == 9)
            strcpy(r.kodaira, "III*");
        else if (vd == 10)
            strcpy(r.kodaira, "II*");
        return r;
    }

    if (modint(inv->c4, p) != 0) {
        r.disc_val_min = valuation(inv->disc, p);
        r.conductor_exp = 1;
        snprintf(r.kodaira, sizeof(r.kodaira), "I%d", r.disc_val_min);
        if (p == 2) {
            uint64 n = ff_count_points(c, inv, 2);
            if (n == 2)
                r.type = mult_split;
            else if (n == 4)
                r.type = mult_nonsplit;
            else
                r.type = mult_unknown;
        } else {
            r.type = neg_is_square(inv->c6, p) ? mult_split : mult_nonsplit;
        }
        return r;
    }

    r.type = additive_or_nonminimal;
    return r;
}

// Finds conductor of a curve. If the conductor exponent is less than 0, it returns 0. When found the conductor, returns 1 and stores in *n
int conductor(const curve *c, const invariants *inv, int64 *n)
{
    uint64 bad[16];
    int cnt, i, e;
    int64 total = 1;
    if (inv->disc == 0)
        return 0;
    cnt = bad_primes(inv, bad, 16);
    for (i = 0; i < cnt; i++) {
        prime_info info = inf_prime(c, inv, bad[i]);
        if (info.conductor_exp < 0)
            return 0;
        for (e = 0; e < info.conductor_exp; e++) {
            if (!mul_chk(total, (int64)bad[i], &total))
                return 0;
        } // multiply the total by bad[i]^conductor_exp
    }
    *n = total;
    return 1;
}

// Formats reduction name for a given reduction
const char *reduction_name(reduction t)
{
    switch (t) {
    case good:
        return "good";
    case mult_split:
        return "split multiplicative";
    case mult_nonsplit:
        return "non-split multiplicative";
    case mult_unknown:
        return "multiplicative (splitting undecided)";
    case additive:
        return "additive";
    case additive_or_nonminimal:
        return "additive or non-minimal model (undecided for p = 2, 3)";
    }
    return "unknown";
}
