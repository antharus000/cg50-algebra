/*
 * integ: symbolic integration. Methods, tried in this order on each x-dependent product:
 *   table with a linear argument, powers of a linear base, trig powers (reduction formula),
 *   rational functions (division, rational roots, partial fractions), 1/sqrt(a - b x^2),
 *   exp * sin/cos, u-substitution (the inner function and its derivative divide out),
 *   integration by parts (LIATE).
 * Sums split term by term; constant factors come out. The recursion depth is capped (MAXD),
 * which is the only recursion in the engine apart from the guarded mul/pow pair in expr.c.
 */
#include "expr.h"
#include "poly.h"

#define MAXD 9
#define NCAND 14

static eref integ(eref f, int d);

/* What was done, for the step-by-step screen (innermost first). */
typedef struct {
    int kind;
    eref a, b;
} ilog_t;
static ilog_t ilog[8];
static int nlog;

static void note(int kind, eref a, eref b)
{
    if (nlog > 0 && ilog[nlog - 1].kind == kind && ilog[nlog - 1].a == a && ilog[nlog - 1].b == b)
        return;
    if (nlog < 8) {
        ilog[nlog].kind = kind;
        ilog[nlog].a = a;
        ilog[nlog].b = b;
        nlog++;
    }
}

int ex_integ_log(int i, int *kind, eref *a, eref *b)
{
    if (i < 0 || i >= nlog)
        return 0;
    *kind = ilog[i].kind;
    *a = ilog[i].a;
    *b = ilog[i].b;
    return 1;
}

static int fatal(void) { return ex_error() == ERR_POOL; }

/* A speculative step failed: drop a soft error (domain, overflow) so the next method can run. */
static int soft_fail(void)
{
    if (ex_error() == ERR_POOL)
        return 1;
    ex_clear_error();
    return 0;
}

/* u = a x + b with a != 0 constant: sets *a. */
static int linear(eref u, eref *a)
{
    eref du;
    if (!ex_has_x(u))
        return 0;
    du = ex_diff(u);
    if (ex_error() || !ex_is_num(du) || ex_is_zero(du))
        return 0;
    *a = du;
    return 1;
}

static eref ln_abs(eref u) { return ex_fn(F_LN, ex_fn(F_ABS, u)); }

/* Antiderivative of f(u) with respect to u; -1 if the table has none. */
static eref table_fn(int f, eref u)
{
    switch (f) {
    case F_SIN:
        return ex_neg(ex_fn(F_COS, u));
    case F_COS:
        return ex_fn(F_SIN, u);
    case F_TAN:
        return ex_neg(ln_abs(ex_fn(F_COS, u)));
    case F_EXP:
        return ex_fn(F_EXP, u);
    case F_LN:
        return ex_sub(ex_mul(u, ex_fn(F_LN, u)), u);
    case F_SINH:
        return ex_fn(F_COSH, u);
    case F_COSH:
        return ex_fn(F_SINH, u);
    case F_TANH:
        return ex_fn(F_LN, ex_fn(F_COSH, u));
    case F_ATAN:
        return ex_sub(ex_mul(u, ex_fn(F_ATAN, u)), ex_mul(ex_num(1, 2), ex_fn(F_LN, ex_add(1, ex_pow(u, ex_int(2))))));
    case F_ASIN:
        return ex_add(ex_mul(u, ex_fn(F_ASIN, u)), ex_sqrt(ex_sub(1, ex_pow(u, ex_int(2)))));
    case F_ACOS:
        return ex_sub(ex_mul(u, ex_fn(F_ACOS, u)), ex_sqrt(ex_sub(1, ex_pow(u, ex_int(2)))));
    default:
        return -1;
    }
}

/* Integral of f(u)^n du by the reduction formulas, n >= 2. */
static eref trig_pow(int f, eref u, int n)
{
    eref lo, hi, cur = 0;
    int k;
    lo = u;                       /* k = 0 */
    hi = table_fn(f, u);          /* k = 1 */
    if (f == F_TAN) {
        for (k = 2; k <= n; k++) {
            cur = ex_sub(ex_div(ex_powi(ex_fn(F_TAN, u), k - 1), ex_int(k - 1)), lo);
            lo = hi;
            hi = cur;
        }
        return cur;
    }
    for (k = 2; k <= n; k++) {
        eref s = ex_fn(F_SIN, u), c = ex_fn(F_COS, u), main;
        if (f == F_SIN)
            main = ex_neg(ex_mul(ex_powi(s, k - 1), c));
        else
            main = ex_mul(ex_powi(c, k - 1), s);
        cur = ex_div(ex_add(main, ex_mul(ex_int(k - 1), lo)), ex_int(k));
        lo = hi;
        hi = cur;
    }
    return cur;
}

/* g is a product with a polynomial-like look: no functions, only integer powers. */
static int polyish(eref g)
{
    eref nodes[80];
    int n = ex_nodes(g, nodes, 80), i;
    if (n >= 80)
        return 0;
    for (i = 0; i < n; i++) {
        int t = ex_type(nodes[i]);
        if (t == T_FN)
            return 0;
        if (t == T_POW && !ex_is_int(ex_r(nodes[i])))
            return 0;
        if (t == T_CONST)
            return 0;
    }
    return 1;
}

static eref integrate_poly(const poly *q)
{
    eref acc = 0;
    int k;
    for (k = 0; k <= q->deg; k++)
        if (q->p[k] != 0) {
            eref c = ex_mul(ex_num(q->p[k], q->q[k]), ex_num(1, k + 1));
            acc = ex_add(acc, ex_mul(c, ex_powi(ex_x(), k + 1)));
        }
    return acc;
}

/* Integral of (bx + c) / (quadratic) given as expression nodes. */
static eref quad_part(const poly *qd, eref B, eref C)
{
    eref p = ex_num(qd->p[2], qd->q[2]), q = ex_num(qd->p[1], qd->q[1]), r = ex_num(qd->p[0], qd->q[0]);
    eref Q = poly_to_expr(qd), delta, two_p, kc, res, i1, s, lin;
    two_p = ex_mul(ex_int(2), p);
    delta = ex_sub(ex_mul(ex_int(4), ex_mul(p, r)), ex_mul(q, q));
    kc = ex_sub(C, ex_div(ex_mul(B, q), two_p));
    lin = ex_add(ex_mul(two_p, ex_x()), q);
    if (ex_p(delta) > 0) {
        s = ex_sqrt(delta);
        i1 = ex_mul(ex_div(ex_int(2), s), ex_fn(F_ATAN, ex_div(lin, s)));
    } else {
        s = ex_sqrt(ex_neg(delta));
        i1 = ex_mul(ex_div(ex_int(1), s), ex_fn(F_LN, ex_fn(F_ABS, ex_div(ex_sub(lin, s), ex_add(lin, s)))));
    }
    res = ex_mul(ex_div(B, two_p), (ex_p(delta) > 0 && qd->p[2] > 0) ? ex_fn(F_LN, Q) : ln_abs(Q));
    return ex_add(res, ex_mul(kc, i1));
}

static eref integ_rational(eref g)
{
    eref fac[24], N = 1, D = 1, res;
    poly pn, pd;
    pfrac pf;
    int nf, i, j, idx = 0;

    if (!polyish(g))
        return -1;
    nf = ex_factors(g, fac, 24);
    for (i = 0; i < nf; i++) {
        if (ex_type(fac[i]) == T_POW && ex_is_int(ex_r(fac[i])) && ex_p(ex_r(fac[i])) < 0)
            D = ex_mul(D, ex_pow(ex_l(fac[i]), ex_int(-ex_p(ex_r(fac[i])))));
        else
            N = ex_mul(N, fac[i]);
    }
    N = ex_expand(N);
    D = ex_expand(D);
    if (ex_error() || !poly_from_expr(N, &pn) || !poly_from_expr(D, &pd))
        return -1;
    if (!poly_pfrac(&pn, &pd, &pf))
        return -1;
    res = integrate_poly(&pf.quo);
    for (i = 0; i < pf.fac.nroots; i++) {
        eref xr = ex_sub(ex_x(), ex_num(pf.fac.rp[i], pf.fac.rq[i]));
        for (j = 1; j <= pf.fac.mult[i]; j++, idx++) {
            eref A = ex_num(pf.ap[idx], pf.aq[idx]);
            if (j == 1)
                res = ex_add(res, ex_mul(A, ln_abs(xr)));
            else
                res = ex_add(res, ex_mul(ex_mul(A, ex_num(-1, j - 1)), ex_powi(xr, -(j - 1))));
        }
    }
    if (pf.has_quad)
        res = ex_add(res, quad_part(&pf.fac.rest, ex_num(pf.bp, pf.bq), ex_num(pf.cp, pf.cq)));
    return ex_error() ? -1 : res;
}

/* 1 / sqrt(r + c x^2): asin or ln forms. */
static eref inv_sqrt_quad(eref base)
{
    poly pq;
    eref b = ex_expand(base), r, c, k;
    if (ex_error() || !poly_from_expr(b, &pq) || pq.deg != 2 || pq.p[1] != 0 || pq.p[0] == 0)
        return -1;
    c = ex_num(pq.p[2], pq.q[2]);
    r = ex_num(pq.p[0], pq.q[0]);
    if (ex_p(r) <= 0)
        return -1;
    if (ex_p(c) < 0) {
        k = ex_sqrt(ex_neg(c)); /* (1/k) asin(k x / sqrt r) */
        return ex_mul(ex_div(1, k), ex_fn(F_ASIN, ex_div(ex_mul(k, ex_x()), ex_sqrt(r))));
    }
    k = ex_sqrt(c);
    return ex_mul(ex_div(1, k), ex_fn(F_LN, ex_fn(F_ABS, ex_add(ex_mul(k, ex_x()), ex_sqrt(base)))));
}

static eref exp_trig(eref g)
{
    eref fac[24], a, b, u1, u2, den, e1, e2;
    int nf = ex_factors(g, fac, 24), f2;
    if (nf != 2)
        return -1;
    if (ex_type(fac[0]) == T_FN && ex_fnid(fac[0]) == F_EXP) {
        e1 = fac[0];
        e2 = fac[1];
    } else if (ex_type(fac[1]) == T_FN && ex_fnid(fac[1]) == F_EXP) {
        e1 = fac[1];
        e2 = fac[0];
    } else {
        return -1;
    }
    if (ex_type(e2) != T_FN || (ex_fnid(e2) != F_SIN && ex_fnid(e2) != F_COS))
        return -1;
    f2 = ex_fnid(e2);
    u1 = ex_l(e1);
    u2 = ex_l(e2);
    if (!linear(u1, &a) || !linear(u2, &b))
        return -1;
    den = ex_add(ex_mul(a, a), ex_mul(b, b));
    if (f2 == F_SIN)
        return ex_div(ex_mul(e1, ex_sub(ex_mul(a, e2), ex_mul(b, ex_fn(F_COS, u2)))), den);
    return ex_div(ex_mul(e1, ex_add(ex_mul(a, e2), ex_mul(b, ex_fn(F_SIN, u2)))), den);
}

static int rank(eref f)
{
    switch (ex_type(f)) {
    case T_FN:
        switch (ex_fnid(f)) {
        case F_LN:
            return 0;
        case F_ASIN:
        case F_ACOS:
        case F_ATAN:
            return 1;
        case F_EXP:
            return 5;
        default:
            return 4;
        }
    case T_VAR:
        return 2;
    case T_POW:
        if (ex_is_x(ex_l(f)) && ex_type(ex_r(f)) == T_NUM)
            return 2;
        if (ex_type(ex_l(f)) == T_NUM)
            return 5;
        return 3;
    default:
        return 3;
    }
}

static eref by_parts(eref g, int d)
{
    eref fac[24], u, dv = 1, v, du, h, w;
    int nf = ex_factors(g, fac, 24), i, iu = 0, mark;
    for (i = 1; i < nf; i++)
        if (rank(fac[i]) < rank(fac[iu]))
            iu = i;
    u = fac[iu];
    for (i = 0; i < nf; i++)
        if (i != iu)
            dv = ex_mul(dv, fac[i]);
    mark = nlog;
    v = integ(dv, d + 1);
    if (v < 0) {
        nlog = mark;
        return -1;
    }
    du = ex_diff(u);
    h = ex_mul(v, du);
    if (ex_error())
        return -1;
    w = integ(h, d + 1);
    if (w < 0) {
        nlog = mark;
        return -1;
    }
    note(IL_PARTS, u, dv);
    return ex_sub(ex_mul(u, v), w);
}

static eref usub(eref g, int d)
{
    eref nodes[48], cand[NCAND], T = ex_tvar();
    int n = ex_nodes(g, nodes, 48), nc = 0, i;

    for (i = 0; i < n && nc < NCAND; i++) {
        eref u = nodes[i];
        int t = ex_type(u);
        if (u == g || !ex_has_x(u) || ex_is_x(u) || (t != T_FN && t != T_POW && t != T_ADD))
            continue;
        cand[nc++] = u;
    }
    for (i = 0; i < nc; i++) {
        eref u = cand[i], du, q, q2, q3, r;
        int mark;
        du = ex_diff(u);
        if (ex_error()) {
            if (soft_fail())
                return -1;
            continue;
        }
        if (ex_is_zero(du) || !ex_has_x(du))
            continue;
        q = ex_mul(g, ex_pow(du, ex_int(-1)));
        q2 = ex_replace(q, u, T);
        if (ex_error()) {
            if (soft_fail())
                return -1;
            continue;
        }
        if (ex_uses_x(q2))
            continue;
        q3 = ex_replace(q2, T, ex_x());
        mark = nlog;
        r = integ(q3, d + 1);
        if (r >= 0 && !ex_error()) {
            note(IL_USUB, u, du);
            return ex_subst(r, u);
        }
        nlog = mark;
        if (soft_fail())
            return -1;
    }
    return -1;
}

static eref integ_core(eref g, int d)
{
    int t = ex_type(g);
    eref a, r;

    if (ex_is_x(g))
        return ex_mul(ex_num(1, 2), ex_powi(ex_x(), 2));

    if (t == T_FN && linear(ex_l(g), &a)) {
        r = table_fn(ex_fnid(g), ex_l(g));
        if (r >= 0) {
            note(IL_TABLE, g, 0);
            return ex_div(r, a);
        }
    }
    if (t == T_POW) {
        eref b = ex_l(g), e = ex_r(g);
        if (ex_type(e) == T_NUM && linear(b, &a)) {
            note(IL_POWER, g, 0);
            if (ex_p(e) == -1 && ex_q(e) == 1)
                return ex_div(ln_abs(b), a);
            return ex_div(ex_pow(b, ex_add(e, 1)), ex_mul(a, ex_add(e, 1)));
        }
        if (ex_type(e) != T_NUM && ex_type(b) == T_NUM && linear(e, &a) && ex_p(b) > 0 && !ex_is_one(b)) {
            note(IL_TABLE, g, 0);
            return ex_div(g, ex_mul(a, ex_fn(F_LN, b)));
        }
        if (ex_type(e) == T_NUM && ex_is_int(e) && ex_p(e) >= 2 && ex_p(e) <= 8 && ex_type(b) == T_FN &&
            (ex_fnid(b) == F_SIN || ex_fnid(b) == F_COS || ex_fnid(b) == F_TAN) && linear(ex_l(b), &a)) {
            note(IL_TRIGPOW, g, 0);
            return ex_div(trig_pow(ex_fnid(b), ex_l(b), ex_p(e)), a);
        }
        if (ex_type(e) == T_NUM && ex_p(e) == -1 && ex_q(e) == 2) {
            r = inv_sqrt_quad(b);
            if (r >= 0) {
                note(IL_INVSQRT, g, 0);
                return r;
            }
            if (soft_fail())
                return -1;
        }
    }
    if (t == T_MUL || t == T_POW) {
        r = integ_rational(g);
        if (r >= 0) {
            note(IL_RATIONAL, g, 0);
            return r;
        }
        if (soft_fail())
            return -1;
        r = exp_trig(g);
        if (r >= 0) {
            note(IL_EXPTRIG, g, 0);
            return r;
        }
        if (soft_fail())
            return -1;
    }
    r = usub(g, d);
    if (r >= 0)
        return r;
    if (fatal())
        return -1;
    r = by_parts(g, d);
    if (r >= 0)
        return r;
    soft_fail();
    return -1;
}

static eref integ(eref f, int d)
{
    eref t[32], acc, r, fac[24], K = 1, H = 1;
    int n, i, nf;

    if (ex_error() || d > MAXD)
        return -1;
    if (!ex_has_x(f))
        return ex_mul(f, ex_x());
    if (ex_type(f) == T_ADD) {
        n = ex_terms(f, t, 32);
        acc = 0;
        for (i = 0; i < n; i++) {
            r = integ(t[i], d + 1);
            if (r < 0)
                return -1;
            acc = ex_add(acc, r);
        }
        return acc;
    }
    nf = ex_factors(f, fac, 24);
    for (i = 0; i < nf; i++) {
        if (!ex_has_x(fac[i]))
            K = ex_mul(K, fac[i]);
        else
            H = ex_mul(H, fac[i]);
    }
    if (K != 1) {
        r = integ(H, d + 1);
        return r < 0 ? -1 : ex_mul(K, r);
    }
    return integ_core(f, d);
}

eref ex_integrate(eref f)
{
    eref r;
    nlog = 0;
    r = integ(f, 0);
    if (r < 0 && !ex_error()) {
        eref e = ex_expand(f);
        if (!ex_error() && e != f) {
            nlog = 0;
            r = integ(e, 0);
            if (r >= 0)
                note(IL_EXPAND, e, 0);
        }
    }
    if (r < 0 || ex_error()) {
        if (!ex_error())
            ex_set_error(ERR_UNSUP);
        return 0;
    }
    r = ex_tidy(r);
    return ex_error() ? 0 : r;
}
