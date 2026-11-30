#pragma once

#include <stddef.h>
#include <stdint.h>

#define val_inf 1000000

typedef int64_t int64;
typedef uint64_t uint64;

/** @brief does checked signed integer addition. */
int add_chk(int64 a, int64 b, int64 *r);

/** @brief does checked signed integer multiplication. */
int mul_chk(int64 a, int64 b, int64 *r);

/** @brief finds greatest common divisor of two integers. */
uint64 gcd(uint64 a, uint64 b);

/** @brief finds product of two integers modulo m. */
uint64 mulmod(uint64 a, uint64 b, uint64 m);

/** @brief finds modular exponentiation. */
uint64 powmod(uint64 b, uint64 e, uint64 m);

/** @brief reduces a signed integer modulo m. */
uint64 modint(int64 a, uint64 m);

/** @brief checks if an integer is prime. */
int is_prime(uint64 n);

/**
 * @brief factorizes an integer into prime powers.
 * @param n integer to factorize.
 * @param primes output array of prime factors.
 * @param exps output array of corresponding exponents.
 * @param max maximum number of distinct factors.
 * @return number of distinct prime factors.
 */
int factor(uint64 n, uint64 *primes, int *exps, int max);

/** @brief finds p-adic valuation of an integer. */
int valuation(int64 n, uint64 p);

/** @brief finds legendre symbol (a/p). */
int legendre(int64 a, uint64 p);