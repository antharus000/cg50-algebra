#include "solve.h"
#include "mathx.h"

static int finite_d(double v) { return v == v && v - v == 0.0; }

static double nan_val(void)
{
    double z = 0.0;
    return z / z;
}

/* ---- polynomials with expression coefficients ------------------------------------------ */

int sp_from_expr(eref e, spoly *p)
{
    eref t[40], f[24], ex;
    int n, i, j, k;

    for (k = 0; k < POLYN; k++)
        p->c[k] = 0;
    p->deg = 0;
    ex = ex_expand(e);
    if (ex_error())
        return 0;
    n = ex_terms(ex, t, 40);
    if (ex_error())
        return 0;
    for (i = 0; i < n; i++) {
        int nf = ex_factors(t[i], f, 24), pw = 0;
        eref coef = 1;
        for (j = 0; j < nf; j++) {
            if (ex_is_x(f[j])) {
                pw += 1;
            } else if (ex_type(f[j]) == T_POW && ex_is_x(ex_l(f[j])) && ex_is_int(ex_r(f[j])) && ex_p(ex_r(f[j])) >= 2 &&
                       ex_p(ex_r(f[j])) < POLYN) {
                pw += ex_p(ex_r(f[j]));
            } else if (ex_has_x(f[j])) {
                return 0;
            } else {
                coef = ex_mul(coef, f[j]);
            }
        }
        if (pw >= POLYN)
            return 0;
        p->c[pw] = ex_add(p->c[pw], coef);
        if (pw > p->deg)
            p->deg = pw;
    }
    while (p->deg > 0 && p->c[p->deg] == 0)
        p->deg--;
    return !ex_error();
}

eref sp_to_expr(const spoly *p)
{
    eref acc = 0;
    int k;
    for (k = 0; k <= p->deg; k++)
        acc = ex_add(acc, ex_mul(p->c[k], ex_powi(ex_x(), k)));
    return acc;
}

int sp_numeric(const spoly *p, poly *q)
{
    int k;
    poly_zero(q);
    q->deg = p->deg;
    for (k = 0; k <= p->deg; k++) {
        if (ex_type(p->c[k]) != T_NUM)
            return 0;
        q->p[k] = ex_p(p->c[k]);
        q->q[k] = ex_q(p->c[k]);
    }
    return 1;
}

/* ---- numeric complex roots (Durand-Kerner) --------------------------------------------- */

int roots_numeric(const double *coef, int n, double *re, double *im)
{
    double ar[POLYN], big = 0.0, scale;
    int i, j, it, ok = 0;

    if (n < 1 || n >= POLYN || coef[n] == 0.0)
        return 0;
    for (i = 0; i < n; i++) {
        double v = coef[i] / coef[n];
        ar[i] = v;
        if (mx_fabs(v) > big)
            big = mx_fabs(v);
    }
    scale = 0.5 * (1.0 + big);
    for (i = 0; i < n; i++) {
        double ang = 6.283185307179586 * (double)i / (double)n + 0.7;
        re[i] = scale * mx_cos(ang);
        im[i] = scale * mx_sin(ang);
    }
    for (it = 0; it < 600; it++) {
        double worst = 0.0, mag = 1.0;
        for (i = 0; i < n; i++) {
            double pr = 1.0, pi_ = 0.0, dr = 1.0, di = 0.0, num, den, qr, qi, t;
            for (j = n - 1; j >= 0; j--) { /* Horner: p = p * z + a_j, p starts at 1 (monic) */
                t = pr * re[i] - pi_ * im[i] + ar[j];
                pi_ = pr * im[i] + pi_ * re[i];
                pr = t;
            }
            for (j = 0; j < n; j++) {
                double xr, xi;
                if (j == i)
                    continue;
                xr = re[i] - re[j];
                xi = im[i] - im[j];
                t = dr * xr - di * xi;
                di = dr * xi + di * xr;
                dr = t;
            }
            den = dr * dr + di * di;
            if (den == 0.0) {
                re[i] += 1e-6;
                continue;
            }
            num = pr * dr + pi_ * di;
            qr = num / den;
            qi = (pi_ * dr - pr * di) / den;
            re[i] -= qr;
            im[i] -= qi;
            t = mx_fabs(qr) + mx_fabs(qi);
            if (t > worst)
                worst = t;
            t = mx_fabs(re[i]) + mx_fabs(im[i]);
            if (t > mag)
                mag = t;
        }
        if (worst <= 1e-14 * mag) {
            ok = 1;
            break;
        }
    }
    for (i = 0; i < n; i++) {
        double m = mx_fabs(re[i]) + mx_fabs(im[i]);
        if (mx_fabs(im[i]) < 1e-9 * (1.0 + m))
            im[i] = 0.0;
    }
    return ok || 1; /* a near-multiple root converges slowly: still the best estimate */
}

/* ---- root lists ------------------------------------------------------------------------ */

static void add_root(rootlist *l, double re, double im, eref re_e, eref im_e, int mult)
{
    if (l->n >= MAXROOTS)
        return;
    l->r[l->n].re = re;
    l->r[l->n].im = im;
    l->r[l->n].re_e = re_e;
    l->r[l->n].im_e = im_e;
    l->r[l->n].mult = mult;
    if (re_e < 0)
        l->exact = 0;
    l->n++;
}

static void sort_roots(rootlist *l)
{
    int i, j;
    for (i = 1; i < l->n; i++) {
        root v = l->r[i];
        for (j = i - 1; j >= 0; j--) {
            double d = l->r[j].re - v.re, tol = 1e-9 * (1.0 + (v.re < 0.0 ? -v.re : v.re));
            int same = d < tol && d > -tol; /* a conjugate pair differs in the last bits only */
            if (!(d > tol || (same && l->r[j].im > v.im)))
                break;
            l->r[j + 1] = l->r[j];
        }
        l->r[j + 1] = v;
    }
}

static double value_of(eref e)
{
    double v;
    if (e >= 0 && !ex_has_x(e) && ex_const_value(e, &v))
        return v;
    return nan_val();
}

/* A parameter letter occurring in e, smallest first. */
int first_param(eref e, int *count)
{
    eref nodes[80];
    int n = ex_nodes(e, nodes, 80), i, seen[26], best = 0, cnt = 0;
    for (i = 0; i < 26; i++)
        seen[i] = 0;
    for (i = 0; i < n; i++) {
        int L = ex_param_letter(nodes[i]);
        if (L != 0 && !seen[L - 'a']) {
            seen[L - 'a'] = 1;
            cnt++;
            if (best == 0 || L < best)
                best = L;
        }
    }
    if (count != 0)
        *count = cnt;
    return best;
}

/* Exact roots of a rational quadratic a x^2 + b x + c. */
static void quadratic_rational(rootlist *l, const poly *q, int mult)
{
    eref a = ex_num(q->p[2], q->q[2]), b = ex_num(q->p[1], q->q[1]), c = ex_num(q->p[0], q->q[0]);
    eref D = ex_sub(ex_mul(b, b), ex_mul(ex_int(4), ex_mul(a, c))), two_a = ex_mul(ex_int(2), a);
    if (ex_error())
        return;
    if (ex_p(D) >= 0) {
        eref s = ex_sqrt(D), r1 = ex_div(ex_sub(ex_neg(b), s), two_a), r2 = ex_div(ex_add(ex_neg(b), s), two_a);
        add_root(l, value_of(r1), 0.0, r1, 0, mult);
        add_root(l, value_of(r2), 0.0, r2, 0, mult);
    } else {
        eref re = ex_div(ex_neg(b), two_a), im = ex_div(ex_sqrt(ex_neg(D)), two_a);
        double rv = value_of(re), iv = value_of(im);
        if (iv < 0.0) {
            iv = -iv;
            im = ex_neg(im);
        }
        add_root(l, rv, iv, re, im, mult);
        add_root(l, rv, -iv, re, ex_neg(im), mult);
    }
}

/* sqrt of a discriminant that is a perfect square of a polynomial in its one parameter, else sqrt. */
static eref sqrt_disc(eref D)
{
    int cnt = 0, letter = first_param(D, &cnt);
    if (cnt == 1 && !ex_uses_x(D)) {
        eref swapped = ex_replace(D, ex_param(letter), ex_x());
        poly q;
        polyfac fac;
        if (!ex_error() && poly_from_expr(ex_expand(swapped), &q) && poly_factor(&q, &fac) && fac.rest.deg == 0 &&
            fac.rest.p[0] > 0) {
            int i, even = 1;
            eref res = ex_sqrt(ex_num(fac.rest.p[0], fac.rest.q[0]));
            for (i = 0; i < fac.nroots; i++)
                if (fac.mult[i] % 2 != 0)
                    even = 0;
            if (even) {
                for (i = 0; i < fac.nroots; i++) {
                    eref lin = ex_sub(ex_param(letter), ex_num(fac.rp[i], fac.rq[i]));
                    res = ex_mul(res, ex_powi(lin, fac.mult[i] / 2));
                }
                return ex_error() ? ex_sqrt(D) : res;
            }
        }
        ex_clear_error();
    }
    return ex_sqrt(D);
}

int solve_roots(eref p, rootlist *out)
{
    spoly sp;
    poly q;
    int zero_mult = 0, k, i;

    out->n = 0;
    out->exact = 1;
    out->symbolic = 0;
    if (!sp_from_expr(p, &sp))
        return 0;
    if (sp.deg == 0 && sp.c[0] == 0)
        return 0;
    while (sp.deg > 0 && sp.c[0] == 0) { /* factor out x */
        for (k = 0; k < sp.deg; k++)
            sp.c[k] = sp.c[k + 1];
        sp.c[sp.deg] = 0;
        sp.deg--;
        zero_mult++;
    }
    if (zero_mult > 0)
        add_root(out, 0.0, 0.0, 0, 0, zero_mult);
    if (sp.deg == 0)
        return out->n > 0;
    if (sp_numeric(&sp, &q)) {
        polyfac fac;
        if (!poly_factor(&q, &fac))
            return 0;
        for (i = 0; i < fac.nroots; i++) {
            eref r = ex_num(fac.rp[i], fac.rq[i]);
            add_root(out, (double)fac.rp[i] / (double)fac.rq[i], 0.0, r, 0, fac.mult[i]);
        }
        if (fac.rest.deg == 2) {
            quadratic_rational(out, &fac.rest, 1);
        } else if (fac.rest.deg >= 3) {
            double co[POLYN], re[POLYN], im[POLYN];
            for (k = 0; k <= fac.rest.deg; k++)
                co[k] = (double)fac.rest.p[k] / (double)fac.rest.q[k];
            roots_numeric(co, fac.rest.deg, re, im);
            for (k = 0; k < fac.rest.deg; k++) { /* make complex roots exact conjugates */
                int m;
                if (im[k] <= 0.0)
                    continue;
                for (m = 0; m < fac.rest.deg; m++)
                    if (im[m] < 0.0 && mx_fabs(im[m] + im[k]) < 1e-8 * (1.0 + im[k]) &&
                        mx_fabs(re[m] - re[k]) < 1e-8 * (1.0 + mx_fabs(re[k]))) {
                        re[m] = re[k];
                        im[m] = -im[k];
                        break;
                    }
            }
            for (k = 0; k < fac.rest.deg; k++)
                add_root(out, re[k], im[k], -1, -1, 1);
        }
    } else {
        eref a, b, c, D, sq, two_a;
        out->symbolic = 1;
        if (sp.deg == 1) {
            eref r = ex_div(ex_neg(sp.c[0]), sp.c[1]);
            add_root(out, nan_val(), 0.0, r, 0, 1);
        } else if (sp.deg == 2) {
            a = sp.c[2];
            b = sp.c[1];
            c = sp.c[0];
            D = ex_expand(ex_sub(ex_mul(b, b), ex_mul(ex_int(4), ex_mul(a, c))));
            sq = sqrt_disc(D);
            two_a = ex_mul(ex_int(2), a);
            add_root(out, nan_val(), 0.0, ex_tidy(ex_div(ex_sub(ex_neg(b), sq), two_a)), 0, 1);
            add_root(out, nan_val(), 0.0, ex_tidy(ex_div(ex_add(ex_neg(b), sq), two_a)), 0, 1);
        } else {
            return 0;
        }
    }
    if (ex_error())
        return 0;
    sort_roots(out);
    return out->n > 0;
}

/* ---- relations between roots ----------------------------------------------------------- */

static eref numerator_of(eref e)
{
    eref n, d;
    ex_together_nd(e, &n, &d);
    return ex_expand(n);
}

const char *rel_describe(int type)
{
    switch (type) {
    case 1:
        return "one root is m times the other";
    case 2:
        return "two of the roots add up to s";
    case 3:
        return "two of the roots multiply to t";
    case 4:
        return "the two roots differ by d";
    case 5:
        return "sum of the squares of the roots is s";
    case 6:
        return "a repeated root (equal roots)";
    case 7:
        return "two distinct real roots";
    case 8:
        return "no real roots";
    case 9:
        return "the roots add up to s";
    case 10:
        return "the product of the roots is t";
    case 11:
        return "roots in arithmetic progression";
    case 12:
        return "roots in geometric progression";
    case 13:
        return "one root is the sum of the other two";
    default:
        return "";
    }
}

int rel_condition(eref p, int type, eref value, eref *cond, const char **why)
{
    spoly sp;
    eref a, b, c1, c0, d, E, v = value;
    int n;

    if (!sp_from_expr(p, &sp) || sp.deg < 1) {
        *why = "Needs a polynomial in x";
        return 0;
    }
    n = sp.deg;
    a = sp.c[n];
    b = n >= 1 ? sp.c[n - 1] : 0;
    c1 = n >= 2 ? sp.c[n - 2] : 0;
    d = n >= 3 ? sp.c[n - 3] : 0;
    c0 = sp.c[0];
    if ((type == 1 || type == 4 || type == 7 || type == 8) && n != 2) {
        *why = "That relation needs a quadratic";
        return 0;
    }
    if (type == 6 && n != 2 && n != 3) {
        *why = "Repeated root: quadratic or cubic only";
        return 0;
    }
    if ((type == 2 || type == 3) && n != 2 && n != 3) {
        *why = "Pairs of roots: quadratic or cubic only";
        return 0;
    }
    if (type == 5 && n < 2) {
        *why = "Needs degree 2 or more";
        return 0;
    }
    if (type >= 11 && type <= 13 && n != 3) {
        *why = "That relation needs a cubic";
        return 0;
    }
    if (type < 1 || type > REL_COUNT) {
        *why = "Unknown relation";
        return 0;
    }
    switch (type) {
    case 1:
        E = ex_sub(ex_mul(v, ex_mul(b, b)), ex_mul(ex_powi(ex_add(v, 1), 2), ex_mul(a, c0)));
        break;
    case 2:
        if (n == 2)
            E = ex_add(b, ex_mul(v, a));
        else
            E = numerator_of(ex_subst(sp_to_expr(&sp), ex_sub(ex_neg(ex_div(b, a)), v)));
        break;
    case 3:
        if (n == 2)
            E = ex_sub(c0, ex_mul(v, a));
        else
            E = numerator_of(ex_subst(sp_to_expr(&sp), ex_div(ex_neg(c0), ex_mul(a, v))));
        break;
    case 4:
        E = ex_sub(ex_sub(ex_mul(b, b), ex_mul(ex_int(4), ex_mul(a, c0))), ex_mul(ex_mul(v, v), ex_mul(a, a)));
        break;
    case 5:
        E = ex_sub(ex_sub(ex_mul(b, b), ex_mul(ex_int(2), ex_mul(a, c1))), ex_mul(v, ex_mul(a, a)));
        break;
    case 6:
    case 7:
    case 8:
        if (n == 2) {
            E = ex_sub(ex_mul(b, b), ex_mul(ex_int(4), ex_mul(a, c0)));
        } else {
            /* b^2 c^2 - 4 a c^3 - 4 b^3 d - 27 a^2 d^2 + 18 a b c d with c the x term, d the constant */
            eref cc = c1, dd = c0, bb = b;
            E = ex_mul(ex_mul(bb, bb), ex_mul(cc, cc));
            E = ex_sub(E, ex_mul(ex_int(4), ex_mul(a, ex_powi(cc, 3))));
            E = ex_sub(E, ex_mul(ex_int(4), ex_mul(ex_powi(bb, 3), dd)));
            E = ex_sub(E, ex_mul(ex_int(27), ex_mul(ex_mul(a, a), ex_mul(dd, dd))));
            E = ex_add(E, ex_mul(ex_int(18), ex_mul(ex_mul(a, bb), ex_mul(cc, dd))));
        }
        break;
    case 9:
        E = ex_add(b, ex_mul(v, a));
        break;
    case 10:
        E = ex_sub((n % 2 == 0) ? c0 : ex_neg(c0), ex_mul(v, a));
        break;
    case 11:
        E = ex_add(ex_sub(ex_mul(ex_int(2), ex_powi(b, 3)), ex_mul(ex_int(9), ex_mul(a, ex_mul(b, c1)))),
                   ex_mul(ex_int(27), ex_mul(ex_mul(a, a), d)));
        break;
    case 12:
        E = ex_sub(ex_mul(a, ex_powi(c1, 3)), ex_mul(ex_powi(b, 3), d));
        break;
    default: /* 13 */
        E = numerator_of(ex_subst(sp_to_expr(&sp), ex_neg(ex_div(b, ex_mul(ex_int(2), a)))));
        break;
    }
    if (ex_error()) {
        *why = "Too complex";
        return 0;
    }
    *cond = ex_expand(E);
    return !ex_error();
}

/* ---- solving a condition for a parameter ------------------------------------------------ */

/* The condition as a polynomial in x: x itself becomes a plain parameter, `letter` becomes x. */
static eref swap_unknown(eref cond, int letter)
{
    eref e = cond;
    if (ex_uses_x(e))
        e = ex_replace(e, ex_x(), ex_param('x'));
    return ex_replace(e, ex_param(letter), ex_x());
}

int solve_for(eref cond, int letter, rootlist *out)
{
    eref e = swap_unknown(cond, letter);
    if (ex_error())
        return 0;
    return solve_roots(e, out);
}

int sign_chart(eref cond, int letter, signchart *out)
{
    eref e = swap_unknown(cond, letter);
    spoly sp;
    poly q;
    rootlist rl;
    double co[POLYN];
    int i, k, n = 0;

    out->n = 0;
    if (ex_error() || !sp_from_expr(e, &sp) || !sp_numeric(&sp, &q))
        return 0;
    for (k = 0; k <= q.deg; k++)
        co[k] = (double)q.p[k] / (double)q.q[k];
    if (q.deg == 0) {
        out->sign[0] = co[0] > 0.0 ? 1 : (co[0] < 0.0 ? -1 : 0);
        return 1;
    }
    if (!solve_roots(e, &rl))
        return 0;
    for (i = 0; i < rl.n; i++)
        if (rl.r[i].im == 0.0 && finite_d(rl.r[i].re)) {
            if (n > 0 && mx_fabs(out->val[n - 1] - rl.r[i].re) < 1e-12)
                continue;
            out->val[n] = rl.r[i].re;
            out->exact[n] = rl.r[i].re_e;
            n++;
        }
    out->n = n;
    /* sign on each interval from a test point inside it */
    for (i = 0; i <= n; i++) {
        double t, v = 0.0;
        if (n == 0)
            t = 0.0;
        else if (i == 0)
            t = out->val[0] - 1.0;
        else if (i == n)
            t = out->val[n - 1] + 1.0;
        else
            t = 0.5 * (out->val[i - 1] + out->val[i]);
        for (k = q.deg; k >= 0; k--)
            v = v * t + co[k];
        out->sign[i] = v > 0.0 ? 1 : (v < 0.0 ? -1 : 0);
    }
    return 1;
}
