#include <arith.h>

int add_chk(int64 a, int64 b, int64 *r)
{
    if ((b > 0 && a > INT64_MAX - b) || (b < 0 && a < INT64_MIN - b))
        return 0;
    *r = a + b;
    return 1;
}

int mul_chk(int64 a, int64 b, int64 *r)
{
    if (a == 0 || b == 0) {
        *r = 0;
        return 1;
    }
    if (a > 0) {
        if (b > 0) {
            if (a > INT64_MAX / b)
                return 0;
        } else {
            if (b < INT64_MIN / a)
                return 0;
        }
    } else {
        if (b > 0) {
            if (a < INT64_MIN / b)
                return 0;
        } else {
            if (a == INT64_MIN || b == INT64_MIN || -a > INT64_MAX / -b)
                return 0;
        }
    }
    *r = a * b;
    return 1;
}

uint64 gcd(uint64 a, uint64 b)
{
    while (b) {
        uint64 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static uint64 addmod(uint64 a, uint64 b, uint64 m)
{
    return a >= m - b ? a - (m - b) : a + b;
}

uint64 mulmod(uint64 a, uint64 b, uint64 m)
{
    uint64 r = 0;
    a %= m;
    b %= m;
    if (a < 4294967296ULL && b < 4294967296ULL)
        return (a * b) % m;
    while (b) {
        if (b & 1)
            r = addmod(r, a, m);
        a = addmod(a, a, m);
        b >>= 1;
    }
    return r;
}

uint64 powmod(uint64 b, uint64 e, uint64 m)
{
    uint64 r = 1 % m;
    b %= m;
    while (e) {
        if (e & 1)
            r = mulmod(r, b, m);
        b = mulmod(b, b, m);
        e >>= 1;
    }
    return r;
}

uint64 modint(int64 a, uint64 m)
{
    if (a >= 0)
        return (uint64)a % m;
    uint64 r = ((uint64)0 - (uint64)a) % m;
    return r == 0 ? 0 : m - r;
}

int is_prime(uint64 n)
{
    static const uint64 bases[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    uint64 d;
    int s = 0;
    size_t i;
    if (n < 2)
        return 0;
    for (i = 0; i < sizeof(bases) / sizeof(bases[0]); i++) {
        if (n % bases[i] == 0)
            return n == bases[i];
    }
    d = n - 1;
    while (!(d & 1)) {
        d >>= 1;
        s++;
    }
    for (i = 0; i < sizeof(bases) / sizeof(bases[0]); i++) {
        uint64 x = powmod(bases[i], d, n);
        int composite = 1;
        int r;
        if (x == 1 || x == n - 1)
            continue;
        for (r = 1; r < s; r++) {
            x = mulmod(x, x, n);
            if (x == n - 1) {
                composite = 0;
                break;
            }
        }
        if (composite)
            return 0;
    }
    return 1;
}

static uint64 rho(uint64 n)
{
    uint64 c;
    if (n % 2 == 0)
        return 2;
    for (c = 1;; c++) {
        uint64 x = 2, y = 2, d = 1;
        while (d == 1) {
            x = (mulmod(x, x, n) + c) % n;
            y = (mulmod(y, y, n) + c) % n;
            y = (mulmod(y, y, n) + c) % n;
            d = gcd(x > y ? x - y : y - x, n);
        }
        if (d != n)
            return d;
    }
}

static void split(uint64 n, uint64 *f, int *cnt)
{
    uint64 d;
    if (n == 1)
        return;
    if (is_prime(n)) {
        f[(*cnt)++] = n;
        return;
    }
    d = rho(n);
    split(d, f, cnt);
    split(n / d, f, cnt);
}

int factor(uint64 n, uint64 *primes, int *exps, int max)
{
    uint64 raw[64];
    int cnt = 0, out = 0, i, j;
    uint64 p;
    if (n < 2)
        return 0;
    for (p = 2; p < 1000 && p * p <= n; p++) {
        while (n % p == 0) {
            raw[cnt++] = p;
            n /= p;
        }
    }
    split(n, raw, &cnt);
    for (i = 1; i < cnt; i++) {
        uint64 key = raw[i];
        j = i - 1;
        while (j >= 0 && raw[j] > key) {
            raw[j + 1] = raw[j];
            j--;
        }
        raw[j + 1] = key;
    }
    for (i = 0; i < cnt; i++) {
        if (out > 0 && primes[out - 1] == raw[i]) {
            exps[out - 1]++;
        } else if (out < max) {
            primes[out] = raw[i];
            exps[out] = 1;
            out++;
        }
    }
    return out;
}

// Valuation helper mod p
int valuation(int64 n, uint64 p)
{
    uint64 m;
    int v = 0;
    if (n == 0)
        return val_inf;
    m = n < 0 ? (uint64)0 - (uint64)n : (uint64)n;
    while (m % p == 0) {
        m /= p;
        v++;
    }
    return v;
}

// Implements Legendre symbol in modular arithmetic
int legendre(int64 a, uint64 p)
{
    uint64 r = modint(a, p);
    if (r == 0)
        return 0;
    return powmod(r, (p - 1) / 2, p) == 1 ? 1 : -1;
}
