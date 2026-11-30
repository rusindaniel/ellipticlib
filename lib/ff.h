#pragma once

#include <curve.h>

/** @brief point on some elliptic curve over a finite field. */
typedef struct {
    uint64 x, y;
    int inf;
} point;

/**
 * @brief generalized weierstrass curve over F_p.
 * y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6.
 */
typedef struct {
    uint64 p, a1, a2, a3, a4, a6;
} ff;

/** @brief inits a finite-field curve from an integer curve. */
int ff_init(ff *f, const curve *c, uint64 p);

/** @brief gives the point at infinity. */
point ff_infinity(void);

/** @brief checks if a point belongs to a finite-field curve. */
int ff_on_curve(const ff *f, point pt);

/** @brief finds the inverse of a point. */
point ff_neg(const ff *f, point pt);

/** @brief adds two points on a finite-field curve. */
point ff_add(const ff *f, point a, point b);

/** @brief finds scalar multiplication of a point. */
point ff_mul(const ff *f, point pt, uint64 k);

/** @brief finds a point on a finite-field curve. */
int ff_find_point(const ff *f, point *out);

/** @brief finds the order of a point given the group order. */
uint64 ff_point_order(const ff *f, point pt, uint64 group_order);

/** @brief counts the points on a curve over F_p. */
uint64 ff_count_points(const curve *c, const invariants *inv, uint64 p);

/** @brief computes frobenius trace a_p = p + 1 - #E(F_p). https://ocw.mit.edu/courses/18-783-elliptic-curves-spring-2021/e5bb504df8307e211aa207c016e97025_MIT18_783S21_notes24.pdf */
int64 ff_trace(uint64 p, uint64 count);

/** @brief checks if the frobenius trace satisfies the hasse bound. https://en.wikipedia.org/wiki/Hasse%27s_theorem_on_elliptic_curves */
int ff_hasse_holds(uint64 p, int64 ap);

/** @brief checks if a curve is supersingular. */
int ff_is_supersingular(uint64 p, int64 ap);

/** @brief checks if a curve is anomalous over F_p. */
int ff_is_anomalous(uint64 p, uint64 count);

/** @brief finds j-invariant modulo p. */
int ff_j_invariant(const invariants *inv, uint64 p, uint64 *j);