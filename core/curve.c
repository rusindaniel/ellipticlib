#include <stdio.h>
#include <curve.h>

static int64 mul(int64 a, int64 b, int *ok)
{
    int64 r = 0;
    if (!mul_chk(a, b, &r)) {
        *ok = 0;
        return 0;
    }
    return r;
}

static int64 add(int64 a, int64 b, int *ok)
{
    int64 r = 0;
    if (!add_chk(a, b, &r)) {
        *ok = 0;
        return 0;
    }
    return r;
}

static int64 sub(int64 a, int64 b, int *ok)
{
    if (b == INT64_MIN) {
        *ok = 0;
        return 0;
    }
    return add(a, -b, ok);
}

curve make_weierstrass(int64 a, int64 b)
{
    curve c;
    c.a1 = 0;
    c.a2 = 0;
    c.a3 = 0;
    c.a4 = a;
    c.a6 = b;
    return c;
}

curve make_general(int64 a, int64 b, int64 c2, int64 d, int64 e)
{
    curve c;
    c.a1 = a;
    c.a3 = b;
    c.a2 = c2;
    c.a4 = d;
    c.a6 = e;
    return c;
}

int invariants_compute(const curve *c, invariants *r)
{
    int ok = 1;
    int64 a1sq = mul(c->a1, c->a1, &ok);
    int64 a3sq = mul(c->a3, c->a3, &ok);
    int64 t1, t2, t3, t4, t5;
    int64 b2cube, p1, p2, p3, p4;

    r->b2 = add(a1sq, mul(4, c->a2, &ok), &ok);
    r->b4 = add(mul(2, c->a4, &ok), mul(c->a1, c->a3, &ok), &ok);
    r->b6 = add(a3sq, mul(4, c->a6, &ok), &ok);

    t1 = mul(a1sq, c->a6, &ok);
    t2 = mul(4, mul(c->a2, c->a6, &ok), &ok);
    t3 = mul(mul(c->a1, c->a3, &ok), c->a4, &ok);
    t4 = mul(c->a2, a3sq, &ok);
    t5 = mul(c->a4, c->a4, &ok);
    r->b8 = sub(add(add(t1, t2, &ok), t4, &ok), add(t3, t5, &ok), &ok);

    r->c4 = sub(mul(r->b2, r->b2, &ok), mul(24, r->b4, &ok), &ok);

    b2cube = mul(r->b2, mul(r->b2, r->b2, &ok), &ok);
    r->c6 = sub(add(sub(0, b2cube, &ok), mul(36, mul(r->b2, r->b4, &ok), &ok), &ok),
                mul(216, r->b6, &ok), &ok);

    p1 = mul(mul(r->b2, r->b2, &ok), r->b8, &ok);
    p2 = mul(8, mul(r->b4, mul(r->b4, r->b4, &ok), &ok), &ok);
    p3 = mul(27, mul(r->b6, r->b6, &ok), &ok);
    p4 = mul(9, mul(r->b2, mul(r->b4, r->b6, &ok), &ok), &ok);
    r->disc = sub(sub(sub(p4, p1, &ok), p2, &ok), p3, &ok);

    return ok;
}

int is_nonsingular(const invariants *inv)
{
    return inv->disc != 0;
}

// Finds rational j-invariant
int j_invariant(const invariants *inv, rational *j)
{
    int64 num, g;
    int64 den = inv->disc;
    if (den == 0)
        return 0;
    if (!mul_chk(inv->c4, inv->c4, &num))
        return 0;
    if (!mul_chk(num, inv->c4, &num))
        return 0;
    if (den == INT64_MIN || num == INT64_MIN)
        return 0;
    g = (int64)gcd(num < 0 ? (uint64)-num : (uint64)num,
                       den < 0 ? (uint64)-den : (uint64)den);
    if (g > 1) {
        num /= g;
        den /= g;
    }
    if (den < 0) {
        num = -num;
        den = -den;
    }
    j->num = num;
    j->den = den;
    return 1;
}

// Approximates j-invariant if it isn't rational
double j_invariant_approx(const invariants *inv)
{
    long double c4 = (long double)inv->c4;
    if (inv->disc == 0)
        return 0.0;
    return (double)(c4 * c4 * c4 / (long double)inv->disc);
}

int short_model(const invariants *inv, int64 *a, int64 *b)
{
    int64 x, y;
    if (!mul_chk(inv->c4, -27, &x))
        return 0;
    if (!mul_chk(inv->c6, -54, &y))
        return 0;
    *a = x;
    *b = y;
    return 1;
}

// Searches for base field for a curve, prime, buffer and size n
void base_field(const curve *c, uint64 p, char *buf, size_t n)
{
    (void)c;
    if (p == 0)
        snprintf(buf, n, "Q (characteristic 0, coefficients in Z)");
    else if (is_prime(p))
        snprintf(buf, n, "F_%llu (characteristic %llu, %llu elements)",
                 (unsigned long long)p, (unsigned long long)p, (unsigned long long)p);
    else
        snprintf(buf, n, "invalid: %llu is not prime", (unsigned long long)p);
}

// Helper function for appending stuff
static size_t append(char *buf, size_t n, size_t pos, int64 c, const char *mono, int first)
{
    uint64 mag;
    int w;
    if (c == 0 || pos + 1 >= n)
        return pos;
    mag = c < 0 ? (uint64)0 - (uint64)c : (uint64)c;
    if (first)
        w = snprintf(buf + pos, n - pos, "%s", c < 0 ? "-" : "");
    else
        w = snprintf(buf + pos, n - pos, "%s", c < 0 ? " - " : " + ");
    pos += (size_t)w;
    if (pos + 1 >= n)
        return pos;
    if (mono[0] && mag == 1)
        w = snprintf(buf + pos, n - pos, "%s", mono);
    else if (mono[0])
        w = snprintf(buf + pos, n - pos, "%llu*%s", (unsigned long long)mag, mono);
    else
        w = snprintf(buf + pos, n - pos, "%llu", (unsigned long long)mag);
    return pos + (size_t)w;
}

// Generates text for an equation for a given curve
void equation(const curve *c, char *buf, size_t n)
{
    size_t pos = 0;
    int w = snprintf(buf, n, "y^2");
    int first;
    pos = (size_t)w;
    pos = append(buf, n, pos, c->a1, "x*y", 0);
    pos = append(buf, n, pos, c->a3, "y", 0);
    if (pos + 1 < n) {
        w = snprintf(buf + pos, n - pos, " = x^3");
        pos += (size_t)w;
    }
    pos = append(buf, n, pos, c->a2, "x^2", 0);
    pos = append(buf, n, pos, c->a4, "x", 0);
    pos = append(buf, n, pos, c->a6, "", 0);
    first = 0;
    (void)first;
}
