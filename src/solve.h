/*
 * solve: roots of polynomials in x whose coefficients may contain parameters (letters), and
 * conditions on the parameters when the roots are related (equal, twice each other, sum to s...).
 * No device headers. Failures return 0 and leave the error flag alone, except pool exhaustion.
 */
#ifndef SOLVE_H
#define SOLVE_H

#include "expr.h"
#include "poly.h"

/* A polynomial in x with expression coefficients (constants as far as x is concerned). */
typedef struct {
    eref c[POLYN];
    int deg; /* 0 for constants */
} spoly;

/* e is expanded inside; fails (0) if it is not a polynomial in x of degree below POLYN. */
int sp_from_expr(eref e, spoly *p);
eref sp_to_expr(const spoly *p);
/* All coefficients rational: fills q and returns 1. */
int sp_numeric(const spoly *p, poly *q);

#define MAXROOTS 9

typedef struct {
    double re, im;      /* numeric value; NaN when the coefficients have parameters */
    eref re_e, im_e;    /* exact parts, or -1; with parameters re_e is the whole root, im_e is 0 */
    int mult;           /* multiplicity, 1 unless known to be repeated */
} root;

typedef struct {
    int n;
    root r[MAXROOTS];
    int exact;          /* every root has an exact form */
    int symbolic;       /* coefficients had parameters */
} rootlist;

/*
 * Roots of the polynomial p(x) = 0 (p given as an expression in x, equation already moved to one
 * side). Rational roots exactly, then the quadratic formula (surds, complex), then numerical
 * complex roots for what remains; with parameters, degree 1 and 2 by formula. Sorted by real part.
 */
int solve_roots(eref p, rootlist *out);

/* Numeric complex roots of sum coef[k] x^k, degree n >= 1 (Durand-Kerner). Returns 1 if converged. */
int roots_numeric(const double *coef, int n, double *re, double *im);

/*
 * Relations between the roots. types:
 *  1 one root is m times the other (quadratic)   2 two roots add up to s
 *  3 two roots multiply to t                     4 the roots differ by d (quadratic)
 *  5 sum of the squares of the roots is s        6 repeated root (quadratic, cubic)
 *  7 two distinct real roots (quadratic)         8 no real roots (quadratic)
 *  9 sum of the roots is s                      10 product of the roots is t
 * 11 arithmetic progression (cubic)             12 geometric progression (cubic)
 * 13 one root is the sum of the other two (cubic)
 * Gives an expression that must be 0 (types 1-6, 9-13) or, for 7 and 8, the discriminant that must be
 * positive or negative. value is m, s, t or d (ignored by the others). Returns 0 and sets *why
 * to a message if the type does not apply.
 */
#define REL_COUNT 13
int rel_condition(eref p, int type, eref value, eref *cond, const char **why);
const char *rel_describe(int type);

/* Solve cond = 0 for the parameter `letter` (other letters stay as symbols). */
int solve_for(eref cond, int letter, rootlist *out);

/* Where cond (a polynomial with rational coefficients in `letter`) is > 0 (want 1) or < 0 (want -1):
 * writes the roots found into out (real ones sorted) and the sign on each interval. */
typedef struct {
    int n;                 /* real roots, sorted */
    double val[POLYN];
    eref exact[POLYN];     /* -1 if no exact form */
    int sign[POLYN + 1];   /* sign of cond on (-inf, r0), (r0, r1), ... (r_{n-1}, inf) */
} signchart;
int sign_chart(eref cond, int letter, signchart *out);

/* A parameter letter that occurs in e (x excluded), or 0; *count gets how many different ones. */
int first_param(eref e, int *count);

#endif
