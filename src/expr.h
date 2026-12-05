/*
 * expr: hash-consed expression nodes in a static pool, with canonical-form constructors.
 * No device headers, no malloc, no libm. All walks are loops: a node's children always
 * have smaller indices than the node, so index order is a bottom-up order.
 *
 * Canonical form (every constructor returns it, so equal expressions are the same ref):
 *   NUM   rational p/q in lowest terms, |p|,q < 1e9
 *   ADD   right-nested chain of terms sorted by ref, at most one NUM term, like terms merged
 *         (a term is c*base; the MUL node has the NUM first)
 *   MUL   right-nested chain of factors sorted by ref, NUM coefficient first, equal bases merged
 *   POW   base^exp. x/y is x*y^-1 and sqrt(x) is x^(1/2). NUM bases with fractional exponents are
 *         split into primes: 12^(1/2) = 2*3^(1/2), 2^(-1/2) = (1/2)*2^(1/2).
 *   FN    sin cos tan ln exp asin acos atan sinh cosh tanh abs of one argument (exp(1) is E)
 *   VAR   x            CONST   pi or e
 * The ADD/MUL/POW chain rebuilding recurses between ex_mul and ex_pow a few levels at most
 * (guarded by a depth counter); everything else is iterative.
 *
 * Errors (pool full, overflow, domain, syntax, unsupported) set a sticky flag; constructors
 * then return the NUM 0 node so callers can carry on and check ex_error() once.
 */
#ifndef EXPR_H
#define EXPR_H

#include <stdint.h>

#define EX_POOL 1100

typedef int16_t eref;

enum { T_NUM, T_VAR, T_CONST, T_ADD, T_MUL, T_POW, T_FN };
enum { C_PI, C_E };
enum { F_SIN, F_COS, F_TAN, F_LN, F_EXP, F_ASIN, F_ACOS, F_ATAN, F_SINH, F_COSH, F_TANH, F_ABS, F_COUNT };
enum { ERR_NONE, ERR_POOL, ERR_OVF, ERR_DOMAIN, ERR_SYNTAX, ERR_UNSUP };

void ex_reset(void);
int ex_error(void);
void ex_set_error(int e); /* keeps the first error */
void ex_clear_error(void);
int ex_count(void); /* nodes in use */

int ex_type(eref e);
int ex_fnid(eref e); /* FN: function; CONST: C_PI or C_E */
eref ex_l(eref e);   /* ADD, MUL: first; POW: base; FN: argument */
eref ex_r(eref e);   /* ADD, MUL: rest; POW: exponent */
int32_t ex_p(eref e);
int32_t ex_q(eref e);
int ex_has_x(eref e);

eref ex_num(int32_t p, int32_t q);
eref ex_int(int32_t n);
eref ex_x(void);
/* A parameter: a letter a..z other than x and e, a constant for differentiation and integration. */
eref ex_param(int letter);
int ex_param_letter(eref e); /* the letter, or 0 if e is not a parameter */
void ex_set_param(int letter, double v); /* its value for ex_eval; NaN until set, reset by ex_reset */
eref ex_pi(void);
eref ex_e(void);
eref ex_add(eref a, eref b);
eref ex_mul(eref a, eref b);
eref ex_pow(eref b, eref e);
eref ex_fn(int f, eref u);
eref ex_neg(eref a);
eref ex_sub(eref a, eref b);
eref ex_div(eref a, eref b);
eref ex_sqrt(eref a);
eref ex_powi(eref b, int32_t n);

int ex_is_num(eref e);
int ex_is_zero(eref e);
int ex_is_one(eref e);
int ex_is_int(eref e);
/* If e is c*pi (c rational, c may be 1) sets p and q and returns 1. */
int ex_pi_multiple(eref e, int32_t *p, int32_t *q);
/* Splits a term into numeric coefficient and the rest: c*rest, rest = 1 if e is a NUM. */
void ex_split_coef(eref e, int32_t *p, int32_t *q, eref *rest);

/* Terms of a sum / factors of a product into out[]; returns the count (at most cap). */
int ex_terms(eref e, eref *out, int cap);
int ex_factors(eref e, eref *out, int cap);

/* Exact int32 rationals without touching the sticky error flag; 0 on overflow. */
int ex_qadd(int32_t ap, int32_t aq, int32_t bp, int32_t bq, int32_t *rp, int32_t *rq);
int ex_qmul(int32_t ap, int32_t aq, int32_t bp, int32_t bq, int32_t *rp, int32_t *rq);
int32_t ex_gcd(int32_t a, int32_t b);

/* A second variable used only while substituting inside the integrator. */
eref ex_tvar(void);
int ex_is_x(eref e);    /* the variable x itself */
int ex_uses_x(eref e);  /* x occurs (the tvar does not count) */
eref ex_replace(eref e, eref from, eref to); /* every occurrence of the node `from` */
/* Reachable nodes of e, outermost (highest index) first, including e; returns the count. */
int ex_nodes(eref e, eref *out, int cap);
/* Integrate: an antiderivative, or error ERR_UNSUP and 0. Bounded recursion (depth <= 9). */
eref ex_integrate(eref f);
/* The methods the last ex_integrate used, innermost first: IL_* kinds, with the pieces they used. */
enum { IL_TABLE = 1, IL_POWER, IL_TRIGPOW, IL_RATIONAL, IL_INVSQRT, IL_EXPTRIG, IL_USUB, IL_PARTS, IL_EXPAND };
int ex_integ_log(int i, int *kind, eref *a, eref *b);
/* The derivative of node e from the last ex_diff (valid until the next rebuild pass). */
eref ex_diff_of(eref e);

/* Rebuild passes. Scratch arrays are shared, so do not nest them. */
eref ex_subst(eref e, eref repl); /* x := repl */
eref ex_expand(eref e);           /* distribute products over sums, integer powers up to 8 */
/* Numerator and denominator of a rational combination (sums combined, both expanded). */
void ex_together_nd(eref e, eref *n, eref *d);
eref ex_together(eref e); /* n / d from the above */
eref ex_tidy(eref e);     /* distribute a number over a lone sum: -2(a + b) -> -2a - 2b */

/* algebra.c: all return 0 and set ERR_UNSUP when the input is not a rational function of x. */
eref ex_factor(eref f);   /* factorise numerator and denominator over the rationals, cancelling */
eref ex_simplify(eref f); /* one fraction, cancelled, numerator and denominator expanded */
eref ex_pfrac(eref f);    /* partial fractions */

/* Numeric evaluation of the compiled root at x. */
int ex_compile(eref root);
double ex_eval(double x);
/* Constant (no x) numeric value of a node; 0 on failure. */
int ex_const_value(eref e, double *v);

/* Printing. mode 0: ASCII that ex_parse reads back. mode 1: glyph bytes for the font. */
int ex_print(eref e, char *buf, int cap, int mode);

/* Parse. Returns the root, or sets the error and returns 0. */
eref ex_parse(const char *s);
eref ex_parse_eq(const char *s); /* lhs=rhs as lhs - rhs */

/* d/dx. */
eref ex_diff(eref root);

#endif
