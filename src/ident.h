/*
 * ident: exact value from a decimal. Given v typed with `digits` significant figures,
 * find the simplest closed form that rounds to it. No device headers, no malloc.
 *
 * Forms (p, q, n, r are small integers, sign carried by p):
 *   ID_RAT    p/q                    ID_SURD   (p/q) sqrt(n)      n squarefree, n >= 2
 *   ID_PI     (p/q) pi               ID_PI2    (p/q) pi^2
 *   ID_E      (p/q) e                ID_LN     (p/q) ln(n)        n >= 2, not a perfect power
 *   ID_EXP    e^(p/q)  (v > 0)       ID_SURD2  (p + q sqrt(n)) / r, p and q nonzero, r > 0
 *
 * A form is accepted only if it carries at most digits-3 decimal digits of information
 * (dig(1) = 0, plus a small penalty per form), so a coincidence is very unlikely.
 */
#ifndef IDENT_H
#define IDENT_H

#include <stdint.h>

enum { ID_NONE, ID_RAT, ID_SURD, ID_PI, ID_PI2, ID_E, ID_LN, ID_EXP, ID_SURD2 };

typedef struct {
    int kind;
    int32_t p, q, n, r;
    int cost; /* information content, lower is simpler */
} ident;

/* Fills *out and returns 1, or sets kind = ID_NONE and returns 0. digits is clamped to 3..12. */
int ident_find(double v, int digits, ident *out);

/* The same with an absolute tolerance (half a unit of the last typed decimal) instead of the
 * worst-case relative one; abs_tol <= 0 falls back to ident_find's. */
int ident_find_tol(double v, int digits, double abs_tol, ident *out);

/* The form's value as a double. */
double ident_value(const ident *id);

/* Plain-ASCII text for tests and logs, e.g. "(3/2)*sqrt(5)", "(1+sqrt(5))/2". */
int ident_ascii(const ident *id, char *out, int cap);

#endif
