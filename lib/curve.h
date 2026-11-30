#pragma once

#include <stddef.h>
#include <arith.h>

/**
 * @brief generalized weierstrass curve:
 * y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6. 
 * https://crypto.stanford.edu/pbc/notes/elliptic/weier.html
 */
typedef struct {
    int64 a1, a2, a3, a4, a6;
} curve;

/** @brief weierstrass invariants of a curve. */
typedef struct {
    int64 b2, b4, b6, b8, c4, c6, disc;
} invariants;

/** @brief rational number given by a numerator and denominator. */
typedef struct {
    int64 num, den;
} rational;

/** @brief constructs y^2 = x^3 + a*x + b. */
curve make_weierstrass(int64 a, int64 b);

/** @brief constructs a generalized weierstrass curve. */
curve make_general(int64 a, int64 b, int64 c, int64 d, int64 e);

/** @brief computes the weierstrass invariants of a curve. */
int invariants_compute(const curve *c, invariants *inv);

/** @brief checks if a curve is nonsingular. */
int is_nonsingular(const invariants *inv);

/** @brief finds rational j-invariant. */
int j_invariant(const invariants *inv, rational *j);

/** @brief finds approximate j-invariant. */
double j_invariant_approx(const invariants *inv);

/** @brief finds a short weierstrass model. https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html */
int short_model(const invariants *inv, int64 *a, int64 *b);

/**
 * @brief writes the base field of a curve into a buffer.
 * @param c curve.
 * @param p field characteristic, or zero for characteristic zero.
 * @param buf output buffer.
 * @param n buffer capacity.
 */
void base_field(const curve *c, uint64 p, char *buf, size_t n);

/**
 * @brief writes the weierstrass equation into a buffer.
 * @param c curve.
 * @param buf output buffer.
 * @param n buffer capacity.
 */
void equation(const curve *c, char *buf, size_t n);