#include <stdlib.h>
#include <ff.h>

#define table_limit 67108864ULL

int ff_init(ff *f, const curve *c, uint64 p)
{
    if (p < 2 || p > 4294967295ULL || !is_prime(p))
        return 0;
    f->p = p;
    f->a1 = modint(c->a1, p);
    f->a2 = modint(c->a2, p);
    f->a3 = modint(c->a3, p);
    f->a4 = modint(c->a4, p);
    f->a6 = modint(c->a6, p);
    return 1;
}

static uint64 fadd(const ff *f, uint64 a, uint64 b)
{
    return (a + b) % f->p;
}

static uint64 fsub(const ff *f, uint64 a, uint64 b)
{
    return (a + f->p - b) % f->p;
}

static uint64 fmul(const ff *f, uint64 a, uint64 b)
{
    return mulmod(a, b, f->p);
}

static uint64 finv(const ff *f, uint64 a)
{
    int64_t t = 0, nt = 1;
    int64_t r = (int64_t)f->p, nr = (int64_t)a;
    while (nr) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt;
        t = nt;
        nt = tmp;
        tmp = r - q * nr;
        r = nr;
        nr = tmp;
    }
    if (t < 0)
        t += (int64_t)f->p;
    return (uint64)t;
}

point ff_infinity(void)
{
    point r;
    r.x = 0;
    r.y = 0;
    r.inf = 1;
    return r;
}

int ff_on_curve(const ff *f, point pt)
{
    uint64 x2, lhs, rhs;
    if (pt.inf)
        return 1;
    if (pt.x >= f->p || pt.y >= f->p)
        return 0;
    x2 = fmul(f, pt.x, pt.x);
    lhs = fadd(f, fadd(f, fmul(f, pt.y, pt.y), fmul(f, f->a1, fmul(f, pt.x, pt.y))),
               fmul(f, f->a3, pt.y));
    rhs = fadd(f, fadd(f, fmul(f, x2, pt.x), fmul(f, f->a2, x2)),
               fadd(f, fmul(f, f->a4, pt.x), f->a6));
    return lhs == rhs;
}

point ff_neg(const ff *f, point pt)
{
    if (pt.inf)
        return pt;
    pt.y = fsub(f, fsub(f, 0, pt.y), fadd(f, fmul(f, f->a1, pt.x), f->a3));
    return pt;
}

point ff_add(const ff *f, point a, point b)
{
    uint64 lam, nu, den, inv, x3, y3;
    point r;
    if (a.inf)
        return b;
    if (b.inf)
        return a;
    if (a.x == b.x) {
        uint64 x2, num, nnum;
        den = fadd(f, fadd(f, a.y, b.y), fadd(f, fmul(f, f->a1, b.x), f->a3));
        if (den == 0)
            return ff_infinity();
        x2 = fmul(f, a.x, a.x);
        num = fsub(f,
                   fadd(f, fadd(f, fmul(f, 3, x2), fmul(f, 2, fmul(f, f->a2, a.x))), f->a4),
                   fmul(f, f->a1, a.y));
        nnum = fsub(f,
                    fadd(f, fmul(f, f->a4, a.x), fmul(f, 2, f->a6)),
                    fadd(f, fmul(f, x2, a.x), fmul(f, f->a3, a.y)));
        inv = finv(f, den);
        lam = fmul(f, num, inv);
        nu = fmul(f, nnum, inv);
    } else {
        den = fsub(f, b.x, a.x);
        inv = finv(f, den);
        lam = fmul(f, fsub(f, b.y, a.y), inv);
        nu = fmul(f, fsub(f, fmul(f, a.y, b.x), fmul(f, b.y, a.x)), inv);
    }
    x3 = fsub(f, fsub(f, fsub(f, fadd(f, fmul(f, lam, lam), fmul(f, f->a1, lam)), f->a2), a.x), b.x);
    y3 = fsub(f, fsub(f, fsub(f, 0, fmul(f, fadd(f, lam, f->a1), x3)), nu), f->a3);
    r.x = x3;
    r.y = y3;
    r.inf = 0;
    return r;
}

point ff_mul(const ff *f, point pt, uint64 k)
{
    point acc = ff_infinity();
    while (k) {
        if (k & 1)
            acc = ff_add(f, acc, pt);
        pt = ff_add(f, pt, pt);
        k >>= 1;
    }
    return acc;
}

int ff_find_point(const ff *f, point *out)
{
    uint64 x, y;
    point cand;
    cand.inf = 0;
    for (x = 0; x < f->p; x++) {
        for (y = 0; y < f->p; y++) {
            cand.x = x;
            cand.y = y;
            if (ff_on_curve(f, cand)) {
                *out = cand;
                return 1;
            }
        }
    }
    return 0;
}

uint64 ff_point_order(const ff *f, point pt, uint64 group_order)
{
    uint64 primes[16];
    int exps[16];
    int k, i, e;
    uint64 o = group_order;
    if (pt.inf)
        return 1;
    k = factor(group_order, primes, exps, 16);
    for (i = 0; i < k; i++) {
        for (e = 0; e < exps[i]; e++) {
            uint64 q = o / primes[i];
            if (ff_mul(f, pt, q).inf)
                o = q;
            else
                break;
        }
    }
    return o;
}

uint64 ff_count_points(const curve *c, const invariants *inv, uint64 p)
{
    ff f;
    uint64 x, y, b2, t4, b6;
    unsigned char *sq = NULL;
    long long s = 0;
    if (!ff_init(&f, c, p))
        return 0;
    if (p == 2) {
        uint64 n = 1;
        point pt;
        pt.inf = 0;
        for (x = 0; x < 2; x++) {
            for (y = 0; y < 2; y++) {
                pt.x = x;
                pt.y = y;
                if (ff_on_curve(&f, pt))
                    n++;
            }
        }
        return n;
    }
    if (p <= table_limit) {
        sq = calloc((size_t)p, 1);
        if (sq) {
            for (y = 0; y < p; y++)
                sq[(y * y) % p] = 1;
        }
    }
    b2 = modint(inv->b2, p);
    t4 = (2 * modint(inv->b4, p)) % p;
    b6 = modint(inv->b6, p);
    for (x = 0; x < p; x++) {
        uint64 v = (4 * x + b2) % p;
        v = (v * x + t4) % p;
        v = (v * x + b6) % p;
        if (v == 0)
            continue;
        if (sq)
            s += sq[v] ? 1 : -1;
        else
            s += powmod(v, (p - 1) / 2, p) == 1 ? 1 : -1;
    }
    free(sq);
    return (uint64)((long long)p + 1 + s);
}

int64 ff_trace(uint64 p, uint64 count)
{
    return (int64)p + 1 - (int64)count;
}

int ff_hasse_holds(uint64 p, int64 ap)
{
    return ap * ap <= 4 * (int64)p;
}

int ff_is_supersingular(uint64 p, int64 ap)
{
    return ap % (int64)p == 0;
}

int ff_is_anomalous(uint64 p, uint64 count)
{
    return p == count;
}

int ff_j_invariant(const invariants *inv, uint64 p, uint64 *j)
{
    ff f;
    curve dummy;
    uint64 c4, d;
    dummy.a1 = dummy.a2 = dummy.a3 = dummy.a4 = dummy.a6 = 0;
    if (!ff_init(&f, &dummy, p))
        return 0;
    d = modint(inv->disc, p);
    if (d == 0)
        return 0;
    c4 = modint(inv->c4, p);
    *j = fmul(&f, fmul(&f, fmul(&f, c4, c4), c4), finv(&f, d));
    return 1;
}
