/*
 * poly: polynomials in x with rational (int32) coefficients, degree at most 9, and what is
 * built on them: exact division, rational roots, factorisation, partial fractions.
 * No device headers. Every function returns 0 on failure (not a polynomial, overflow,
 * degree too high) and leaves the global error flag alone.
 */
#ifndef POLY_H
#define POLY_H

#include "expr.h"

#define POLYN 10 /* coefficients 0..9 */

typedef struct {
    int32_t p[POLYN], q[POLYN]; /* coefficient k is p[k]/q[k] */
    int deg;                    /* 0 for constants, including zero */
} poly;

void poly_zero(poly *a);
int poly_is_zero(const poly *a);
/* e must be expanded (a sum of c*x^k). */
int poly_from_expr(eref e, poly *out);
eref poly_to_expr(const poly *a);
int poly_mul(const poly *a, const poly *b, poly *out);
/* n = quo*d + rem, d nonzero. out pointers must differ from the inputs. */
int poly_divmod(const poly *n, const poly *d, poly *quo, poly *rem);
/* One rational root, or 0 if none. */
int poly_find_root(const poly *a, int32_t *rp, int32_t *rq);

typedef struct {
    int nroots;
    int32_t rp[POLYN], rq[POLYN];
    int mult[POLYN];
    poly rest; /* what is left after the rational roots: degree 0 (the leading constant) or >= 2 */
} polyfac;
int poly_factor(const poly *a, polyfac *out);

typedef struct {
    poly quo;                    /* polynomial part of N/D */
    polyfac fac;                 /* the denominator's factorisation (rest is the quadratic or constant) */
    int32_t ap[POLYN], aq[POLYN]; /* A_ij numerators in order: root 0 powers 1..m0, root 1 ... */
    int nA;
    int has_quad;                /* rest has degree 2: (Bx + C) / rest */
    int32_t bp, bq, cp, cq;
} pfrac;
/* N/D in partial fractions; D must factor into rational roots and at most one quadratic. */
int poly_pfrac(const poly *n, const poly *d, pfrac *out);

#endif
