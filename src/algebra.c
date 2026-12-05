/*
 * algebra: factorise, simplify and partial fractions of rational functions of x with
 * rational coefficients, on top of poly.c. Anything else fails with ERR_UNSUP.
 */
#include "expr.h"
#include "poly.h"

/* f as a reduced fraction of polynomials; common rational roots cancelled, d's lead positive. */
static int ratfn(eref f, poly *pn, poly *pd)
{
    eref n, d;
    polyfac fn, fd;
    int i, j;

    ex_together_nd(f, &n, &d);
    if (ex_error())
        return 0;
    n = ex_expand(n);
    d = ex_expand(d);
    if (ex_error() || !poly_from_expr(n, pn) || !poly_from_expr(d, pd) || poly_is_zero(pd))
        return 0;
    if (poly_is_zero(pn)) {
        poly_zero(pd);
        pd->p[0] = 1;
        return 1;
    }
    if (!poly_factor(pn, &fn) || !poly_factor(pd, &fd))
        return 0;
    for (i = 0; i < fn.nroots; i++)
        for (j = 0; j < fd.nroots; j++)
            if (fn.rp[i] == fd.rp[j] && fn.rq[i] == fd.rq[j]) {
                int m = fn.mult[i] < fd.mult[j] ? fn.mult[i] : fd.mult[j], k;
                poly lin, q, r;
                poly_zero(&lin);
                lin.deg = 1;
                lin.p[0] = -fn.rp[i];
                lin.q[0] = fn.rq[i];
                lin.p[1] = 1;
                lin.q[1] = 1;
                for (k = 0; k < m; k++) {
                    if (!poly_divmod(pn, &lin, &q, &r) || !poly_is_zero(&r))
                        return 0;
                    *pn = q;
                    if (!poly_divmod(pd, &lin, &q, &r) || !poly_is_zero(&r))
                        return 0;
                    *pd = q;
                }
            }
    if (pd->p[pd->deg] < 0) {
        int k;
        for (k = 0; k <= pn->deg; k++)
            pn->p[k] = -pn->p[k];
        for (k = 0; k <= pd->deg; k++)
            pd->p[k] = -pd->p[k];
    }
    return 1;
}

/* Product form of a polynomial: constant * prod (q x - p)^m * rest. */
static eref factored(const poly *a)
{
    polyfac f;
    eref acc = 1;
    int32_t kp, kq, i;
    int m;

    if (!poly_factor(a, &f))
        return -1;
    kp = 1;
    kq = 1;
    if (f.rest.deg == 0) {
        kp = f.rest.p[0];
        kq = f.rest.q[0];
    }
    for (i = 0; i < f.nroots; i++) {
        /* (x - p/q) = (q x - p) / q */
        eref lin = ex_sub(ex_mul(ex_int(f.rq[i]), ex_x()), ex_int(f.rp[i]));
        for (m = 0; m < f.mult[i]; m++)
            if (!ex_qmul(kp, kq, 1, f.rq[i], &kp, &kq))
                return -1;
        acc = ex_mul(acc, ex_pow(lin, ex_int(f.mult[i])));
    }
    if (f.rest.deg >= 2) {
        /* pull out the content so the quadratic reads x^2 + ... when it can */
        eref q = poly_to_expr(&f.rest);
        acc = ex_mul(acc, q);
    }
    return ex_mul(ex_num(kp, kq), acc);
}

eref ex_factor(eref f)
{
    poly pn, pd;
    eref n, d;
    if (!ratfn(f, &pn, &pd)) {
        if (!ex_error())
            ex_set_error(ERR_UNSUP);
        return 0;
    }
    n = factored(&pn);
    d = factored(&pd);
    if (n < 0 || d < 0) {
        ex_set_error(ERR_UNSUP);
        return 0;
    }
    return ex_div(n, d);
}

eref ex_simplify(eref f)
{
    poly pn, pd;
    if (!ratfn(f, &pn, &pd)) {
        eref t;
        if (ex_error())
            return 0;
        t = ex_tidy(f);
        return t;
    }
    return ex_div(poly_to_expr(&pn), poly_to_expr(&pd));
}

eref ex_pfrac(eref f)
{
    poly pn, pd;
    pfrac pf;
    eref acc;
    int i, j, idx = 0;

    if (!ratfn(f, &pn, &pd) || !poly_pfrac(&pn, &pd, &pf)) {
        if (!ex_error())
            ex_set_error(ERR_UNSUP);
        return 0;
    }
    acc = poly_to_expr(&pf.quo);
    for (i = 0; i < pf.fac.nroots; i++) {
        eref xr = ex_sub(ex_x(), ex_num(pf.fac.rp[i], pf.fac.rq[i]));
        for (j = 1; j <= pf.fac.mult[i]; j++, idx++)
            acc = ex_add(acc, ex_div(ex_num(pf.ap[idx], pf.aq[idx]), ex_powi(xr, j)));
    }
    if (pf.has_quad) {
        eref lin = ex_add(ex_mul(ex_num(pf.bp, pf.bq), ex_x()), ex_num(pf.cp, pf.cq));
        acc = ex_add(acc, ex_div(lin, poly_to_expr(&pf.fac.rest)));
    }
    return ex_error() ? 0 : acc;
}
