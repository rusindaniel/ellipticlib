#pragma once

#include <curve.h>

/** @brief reduction type at a prime. */
typedef enum {
    good,
    mult_split,
    mult_nonsplit,
    mult_unknown,
    additive,
    additive_or_nonminimal
} reduction;

/** @brief reduction data at a prime. */
typedef struct {
    reduction type;
    int disc_val_min;
    int conductor_exp;
    char kodaira[16];
} prime_info;

/** @brief finds the prime divisors of the curve discriminant. */
int bad_primes(const invariants *inv, uint64 *primes, int max);

/** @brief test if a prime is a prime of good reduction. */
int is_good_prime(const invariants *inv, uint64 p);

/** @brief gets good primes up to a given bound. */
int good_primes_upto(const invariants *inv, uint64 bound, uint64 *out, int max);

/** @brief finds minimal discriminant valuation at a prime. */
int minimal_disc_valuation(const invariants *inv, uint64 p);

/** @brief finds the reduction of a curve at a prime. */
prime_info inf_prime(const curve *c, const invariants *inv, uint64 p);

/** @brief computes the conductor of an elliptic curve. */
int conductor(const curve *c, const invariants *inv, int64 *n);

/** @brief returns the name of a reduction type. */
const char *reduction_name(reduction t);