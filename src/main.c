#include <ctype.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ellipticlib.h>

#define max_bound 2000000ULL
#define good_cap 200000

static void usage(const char *prog)
{
    printf("eccl (elliptic-cli) [elliptic curve console tool]\n");
    printf("usage: %s <curve> [options]\n\n", prog);
    printf("curve:\n");
    printf("  -w(a,b)              y^2 = x^3 + a*x + b\n");
    printf("  -gw(a,b,c,d,e)       y^2 + a*x*y + b*y = x^3 + c*x^2 + d*x + e\n\n");
    printf("options:\n");
    printf("  -p N                 take the reduction mod prime N\n");
    printf("  -pt(x,y)             point over F_p, used with -p\n");
    printf("  -b N                 bound for the list of good primes (default; 100)\n");
    printf("  -h                   show help (this)\n\n");
    printf("parentheses must be quoted in most shells (like bash) like:\n");
    printf("  %s '-w(-1,0)' -p 101\n", prog);
    printf("  %s -w -1 0 -p 101\n", prog);
    printf("For the fish shell, avoid using () because it starts command grouping.\n");
    printf("\n");
    printf("Author: Rusin Danilo Olegovich <rusindanilo@gmail.com> 2026-today\n");
}

/* searches a string for signed decimal integers and converts them with
 * strtoll(), checks for a conversion error and stores them in a given 
 * output array */
static int scan_numbers(const char *s, int64 *out, int need, int have)
{
    while (*s && have < need) {
        if (isdigit((unsigned char)*s) ||
            ((*s == '-' || *s == '+') && isdigit((unsigned char)s[1]))) {
            char *end;
            errno = 0;
            long long v = strtoll(s, &end, 10);
            if (errno)
                return -1;
            out[have++] = (int64)v;
            s = end;
        } else {
            s++;
        }
    }
    return have;
}

/* reads the needed number of integers from the given argument
 * and next arguments and updating the argument index respectively */
static int read_numbers(int argc, char **argv, int *idx, const char *rest, int need, int64 *out)
{
    int have = scan_numbers(rest, out, need, 0);
    while (have >= 0 && have < need && *idx + 1 < argc) {
        const char *next = argv[*idx + 1];
        unsigned char c = (unsigned char)next[0];
        if (!(isdigit(c) || c == '(' || c == ',' ||
              ((c == '-' || c == '+') && isdigit((unsigned char)next[1]))))
            break;
        (*idx)++;
        have = scan_numbers(argv[*idx], out, need, have);
    }
    return have == need;
}

/* prints the j-invariant with invariants. For a rational j-invariant (fraction), it will print 
 * the full invariant, and when it is irrational it will print said approximation. If it exceeds
 * a 64-bit range then it will still print an approximation, but gives a warning */
static void print_j(const invariants *inv)
{
    rational j;
    if (j_invariant(inv, &j)) {
        if (j.den == 1)
            printf("j-invariant: %lld\n", (long long)j.num);
        else
            printf("j-invariant: %lld/%lld\n", (long long)j.num, (long long)j.den);
        printf("j-invariant (approx): %.12g\n", j_invariant_approx(inv));
    } else {
        printf("j-invariant (approx): %.12g (exact value exceeds 64-bit range)\n",
               j_invariant_approx(inv));
    }
}

/* Prints primes given a bound, elliptic curve and j-invariant. It will find the discriminant factorization
 * and good/bad primes, alongside reduction mod p, kodaira type (see Elliptic Surfaces on https://en.wikipedia.org/wiki/Elliptic_surface)
 * this also finds the conductor of said curve */
static void report_primes(const curve *c, const invariants *inv, uint64 bound)
{
    uint64 fp[16];
    int fe[16];
    uint64 bad[16];
    int k, nb, i, ng;
    int64 cond;
    uint64 *gp;

    k = factor(inv->disc < 0 ? (uint64)0 - (uint64)inv->disc : (uint64)inv->disc,
                  fp, fe, 16);
    printf("discriminant factorization: %s", inv->disc < 0 ? "-" : "");
    if (k == 0)
        printf("1");
    for (i = 0; i < k; i++) {
        if (i)
            printf(" * ");
        printf("%llu", (unsigned long long)fp[i]);
        if (fe[i] > 1)
            printf("^%d", fe[i]);
    }
    printf("\n");

    nb = bad_primes(inv, bad, 16);
    printf("bad primes:");
    if (nb == 0)
        printf(" none");
    for (i = 0; i < nb; i++)
        printf(" %llu", (unsigned long long)bad[i]);
    printf("\n");

    for (i = 0; i < nb; i++) {
        prime_info info = inf_prime(c, inv, bad[i]);
        printf("  p = %llu: %s reduction", (unsigned long long)bad[i],
               reduction_name(info.type));
        if (info.kodaira[0])
            printf(", kodaira type %s", info.kodaira);
        if (info.disc_val_min >= 0)
            printf(", minimal v_p(disc) = %d", info.disc_val_min);
        if (info.conductor_exp >= 0)
            printf(", conductor exponent %d", info.conductor_exp);
        printf("\n");
    }

    if (conductor(c, inv, &cond))
        printf("conductor: %lld\n", (long long)cond);
    else
        printf("conductor: cannot be found (additive reduction at 2 or 3, or overflow)\n");

    gp = malloc(sizeof(uint64) * good_cap);
    if (!gp)
        return;
    ng = good_primes_upto(inv, bound, gp, good_cap);
    printf("good primes up to %llu (%d):", (unsigned long long)bound, ng);
    for (i = 0; i < ng; i++)
        printf(" %llu", (unsigned long long)gp[i]);
    printf("\n");
    free(gp);
}

/* For a given curve, invariants, prime number, and projective points, it finds and initializes
 * a base field. Gives frobenius trace (a_p = p+1 - #E(F_p) for a finite field F_p), projective points
 * and if it satisfies the hasse bound, etc. Checks supersingularity. When checking the base field, it
 * will error if a prime is too big (exceeds 2^32). Finds kodaira type, checks anomalous-ness of a curve,
 * finds j-invariant mod p and when doing projective operations, gives the point at infinity (O) */
static void report_field(const curve *c, const invariants *inv, uint64 p,
                         int have_pt, int64 px, int64 py)
{
    ff f;
    uint64 n, jp;
    int64 ap;
    char buf[160];
    int good;

    base_field(c, p, buf, sizeof(buf));
    printf("\nreduction mod p = %llu\n", (unsigned long long)p);
    printf("base field: %s\n", buf);
    if (!ff_init(&f, c, p)) {
        printf("error: p needs to be some prime below 2^32\n");
        return;
    }
    good = is_good_prime(inv, p);
    printf("prime is: %s\n", good ? "good" : "bad");
    {
        prime_info info = inf_prime(c, inv, p);
        printf("reduction type: %s", reduction_name(info.type));
        if (info.kodaira[0])
            printf(" (kodaira %s)", info.kodaira);
        printf("\n");
    }
    n = ff_count_points(c, inv, p);
    ap = ff_trace(p, n);
    printf("projective point count: %llu\n", (unsigned long long)n);
    printf("trace of frobenius (Frob) a_p: %lld\n", (long long)ap);
    if (!good) {
        printf("point group structure undefined, reduced curve is singular\n");
        return;
    }
    printf("hasse bound |a_p| <= 2*sqrt(p): %s\n", ff_hasse_holds(p, ap) ? "holds" : "violated");
    printf("supersingular: %s\n", ff_is_supersingular(p, ap) ? "yes" : "no");
    printf("anomalous: %s\n", ff_is_anomalous(p, n) ? "yes" : "no");
    if (ff_j_invariant(inv, p, &jp))
        printf("j-invariant mod p: %llu\n", (unsigned long long)jp);

    {
        point pt;
        int have = 0;
        if (have_pt) {
            pt.x = modint(px, p);
            pt.y = modint(py, p);
            pt.inf = 0;
            if (!ff_on_curve(&f, pt)) {
                printf("point (%llu, %llu) not on the curve\n",
                       (unsigned long long)pt.x, (unsigned long long)pt.y);
            } else {
                have = 1;
            }
        } else if (ff_find_point(&f, &pt)) {
            have = 1;
            printf("sample point found by search\n"); // brute-force algorhitm
        }
        if (have) {
            point d = ff_add(&f, pt, pt);
            point ng = ff_neg(&f, pt);
            printf("point: (%llu, %llu)\n", (unsigned long long)pt.x, (unsigned long long)pt.y);
            printf("negation: (%llu, %llu)\n", (unsigned long long)ng.x, (unsigned long long)ng.y);
            if (d.inf)
                printf("doubling: point at infinity (O)\n");
            else
                printf("doubling: (%llu, %llu)\n", (unsigned long long)d.x, (unsigned long long)d.y);
            printf("order of point: %llu\n",
                   (unsigned long long)ff_point_order(&f, pt, n));
        }
    }
}

/* Main function. Launches the cli, calls appropriate function when needed. Arguments and usage listed in static void usage(const char *prog); */
int main(int argc, char **argv)
{
    curve curve;
    invariants inv;
    int have_curve = 0, have_p = 0, have_pt = 0;
    uint64 p = 0, bound = 100;
    int64 nums[5], pt[2] = {0, 0};
    char buf[256];
    int64 sa, sb;
    int i;

    if (argc < 2) {
        usage(argv[0]);
        return 1;
    }

    for (i = 1; i < argc; i++) {
        const char *a = argv[i];
        if (strncmp(a, "-gw", 3) == 0) {
            if (!read_numbers(argc, argv, &i, a + 3, 5, nums)) {
                fprintf(stderr, "error: -gw needs five integers\n");
                return 1;
            }
            curve = make_general(nums[0], nums[1], nums[2], nums[3], nums[4]);
            have_curve = 1;
        } else if (strncmp(a, "-w", 2) == 0) {
            if (!read_numbers(argc, argv, &i, a + 2, 2, nums)) {
                fprintf(stderr, "error: -w needs two integers\n");
                return 1;
            }
            curve = make_weierstrass(nums[0], nums[1]);
            have_curve = 1;
        } else if (strncmp(a, "-pt", 3) == 0) {
            if (!read_numbers(argc, argv, &i, a + 3, 2, pt)) {
                fprintf(stderr, "error: -pt needs two integers\n");
                return 1;
            }
            have_pt = 1;
        } else if (strncmp(a, "-p", 2) == 0) {
            if (!read_numbers(argc, argv, &i, a + 2, 1, nums) || nums[0] < 2) {
                fprintf(stderr, "error: -p needs a prime\n");
                return 1;
            }
            p = (uint64)nums[0];
            have_p = 1;
        } else if (strncmp(a, "-b", 2) == 0) {
            if (!read_numbers(argc, argv, &i, a + 2, 1, nums) || nums[0] < 2 ||
                (uint64)nums[0] > max_bound) {
                fprintf(stderr, "error: -b needs an integer in [2, %llu]\n", max_bound);
                return 1;
            }
            bound = (uint64)nums[0];
        } else if (strcmp(a, "-h") == 0 || strcmp(a, "--help") == 0) {
            usage(argv[0]);
            return 0;
        } else {
            fprintf(stderr, "error: unknown argument '%s'\n", a);
            return 1;
        }
    }

    if (!have_curve) {
        fprintf(stderr, "error: no curve given, use -w or -gw\n");
        return 1;
    }
    if (have_pt && !have_p) {
        fprintf(stderr, "error: -pt requires -p\n");
        return 1;
    }

    if (!invariants_compute(&curve, &inv)) {
        fprintf(stderr, "error: coefficients too big (invariants overflow 64 bits)\n");
        return 2;
    }

    equation(&curve, buf, sizeof(buf));
    printf("curve: %s\n", buf);
    printf("coefficients: a1=%lld a2=%lld a3=%lld a4=%lld a6=%lld\n",
           (long long)curve.a1, (long long)curve.a2, (long long)curve.a3,
           (long long)curve.a4, (long long)curve.a6);
    base_field(&curve, 0, buf, sizeof(buf));
    printf("base field: %s\n", buf);
    printf("b2=%lld b4=%lld b6=%lld b8=%lld\n", (long long)inv.b2, (long long)inv.b4,
           (long long)inv.b6, (long long)inv.b8);
    printf("c4=%lld c6=%lld\n", (long long)inv.c4, (long long)inv.c6);
    printf("discriminant: %lld\n", (long long)inv.disc);

    if (!is_nonsingular(&inv)) {
        printf("the curve is singular (discriminant is zero), stop.\n");
        return 0;
    }
    printf("nonsingular: yes\n");
    print_j(&inv); // print j-invariant
    if (short_model(&inv, &sa, &sb))
        printf("short weierstrass model over Q: y^2 = x^3 + (%lld)*x + (%lld)\n",
               (long long)sa, (long long)sb);

    report_primes(&curve, &inv, bound);
    if (have_p)
        report_field(&curve, &inv, p, have_pt, pt[0], pt[1]);

    return 0;
}
