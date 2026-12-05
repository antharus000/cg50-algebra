#include "expr.h"
#include "mathx.h"

typedef struct {
    uint8_t t, f, d, pad;
    int32_t a, b;
} node;

#define HSIZE 1024
#define QLIM 1000000000.0
#define MAXF 96

static node pool[EX_POOL];
static int ncount;
static uint16_t htab[HSIZE];
static int16_t hnext[EX_POOL];
static int err_flag;
static int depth;

static uint8_t reach[EX_POOL];
static eref memo[EX_POOL];

/* ---- errors, pool ---------------------------------------------------------------------- */

void ex_set_error(int e)
{
    if (err_flag == ERR_NONE)
        err_flag = e;
}
int ex_error(void) { return err_flag; }
void ex_clear_error(void) { err_flag = ERR_NONE; }
int ex_count(void) { return ncount; }

static eref mk(int t, int f, int32_t a, int32_t b)
{
    uint32_t h = (uint32_t)t * 31u + (uint32_t)f * 131u + (uint32_t)a * 2654435761u + (uint32_t)b * 40503u;
    int i;
    node *n;

    h ^= h >> 15;
    h &= HSIZE - 1;
    for (i = htab[h]; i != 0; i = hnext[i - 1]) {
        n = &pool[i - 1];
        if (n->t == t && n->f == f && n->a == a && n->b == b)
            return (eref)(i - 1);
    }
    if (ncount >= EX_POOL) {
        ex_set_error(ERR_POOL);
        return 0;
    }
    n = &pool[ncount];
    n->t = (uint8_t)t;
    n->f = (uint8_t)f;
    n->pad = 0;
    n->a = a;
    n->b = b;
    n->d = 0;
    if (t == T_VAR)
        n->d = (uint8_t)(f < 2); /* x and the integrator's variable; parameters are constants */
    else if (t == T_ADD || t == T_MUL || t == T_POW)
        n->d = (uint8_t)(pool[a].d | pool[b].d);
    else if (t == T_FN)
        n->d = pool[a].d;
    hnext[ncount] = (int16_t)htab[h];
    htab[h] = (uint16_t)(ncount + 1);
    return (eref)(ncount++);
}

int ex_type(eref e) { return pool[e].t; }
int ex_fnid(eref e) { return pool[e].f; }
eref ex_l(eref e) { return (eref)pool[e].a; }
eref ex_r(eref e) { return (eref)pool[e].b; }
int32_t ex_p(eref e) { return pool[e].a; }
int32_t ex_q(eref e) { return pool[e].b; }
int ex_has_x(eref e) { return pool[e].d; }

/* ---- rationals ------------------------------------------------------------------------- */

static int32_t iabs32(int32_t a) { return a < 0 ? -a : a; }

static int32_t igcd(int32_t a, int32_t b)
{
    a = iabs32(a);
    b = iabs32(b);
    while (b != 0) {
        int32_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static void q_add(int32_t ap, int32_t aq, int32_t bp, int32_t bq, int32_t *rp, int32_t *rq)
{
    int32_t g = igcd(aq, bq), ad = aq / g, bd = bq / g, n, d;
    double n1 = (double)ap * (double)bd, n2 = (double)bp * (double)ad, dd = (double)aq * (double)bd;

    if (mx_fabs(n1) > QLIM || mx_fabs(n2) > QLIM || mx_fabs(n1 + n2) > QLIM || dd > QLIM) {
        ex_set_error(ERR_OVF);
        *rp = 0;
        *rq = 1;
        return;
    }
    n = ap * bd + bp * ad;
    d = aq * bd;
    g = igcd(n, d);
    if (g > 1) {
        n /= g;
        d /= g;
    }
    if (n == 0)
        d = 1;
    *rp = n;
    *rq = d;
}

static void q_mul(int32_t ap, int32_t aq, int32_t bp, int32_t bq, int32_t *rp, int32_t *rq)
{
    int32_t g1, g2, n, d;

    if (ap == 0 || bp == 0) {
        *rp = 0;
        *rq = 1;
        return;
    }
    g1 = igcd(ap, bq);
    g2 = igcd(bp, aq);
    ap /= g1;
    bq /= g1;
    bp /= g2;
    aq /= g2;
    if (mx_fabs((double)ap * (double)bp) > QLIM || (double)aq * (double)bq > QLIM) {
        ex_set_error(ERR_OVF);
        *rp = 0;
        *rq = 1;
        return;
    }
    n = ap * bp;
    d = aq * bq;
    *rp = n;
    *rq = d;
}

static void q_powi(int32_t p, int32_t q, int32_t n, int32_t *rp, int32_t *rq)
{
    int32_t cp = 1, cq = 1, i;
    if (n < 0) {
        if (p == 0) {
            ex_set_error(ERR_DOMAIN);
            *rp = 0;
            *rq = 1;
            return;
        }
        n = -n;
        i = p;
        p = q;
        q = i;
        if (q < 0) {
            p = -p;
            q = -q;
        }
    }
    if (q == 1 && (p == 1 || p == -1)) {
        *rp = (p == -1 && (n & 1)) ? -1 : 1;
        *rq = 1;
        return;
    }
    if (p == 0) {
        *rp = 0;
        *rq = 1;
        return;
    }
    if (n > 60) {
        ex_set_error(ERR_OVF);
        *rp = 0;
        *rq = 1;
        return;
    }
    for (i = 0; i < n; i++) {
        q_mul(cp, cq, p, q, &cp, &cq);
        if (err_flag)
            break;
    }
    *rp = cp;
    *rq = cq;
}

eref ex_num(int32_t p, int32_t q)
{
    int32_t g;
    if (q == 0) {
        ex_set_error(ERR_DOMAIN);
        return 0;
    }
    if (q < 0) {
        p = -p;
        q = -q;
    }
    g = igcd(p, q);
    if (g > 1) {
        p /= g;
        q /= g;
    }
    if (p == 0)
        q = 1;
    return mk(T_NUM, 0, p, q);
}
eref ex_int(int32_t n) { return ex_num(n, 1); }
eref ex_x(void) { return mk(T_VAR, 0, 0, 0); }
eref ex_param(int letter) { return mk(T_VAR, 2 + (letter - 'a'), 0, 0); }
int ex_param_letter(eref e) { return pool[e].t == T_VAR && pool[e].f >= 2 ? 'a' + (pool[e].f - 2) : 0; }

static double g_param[26];
void ex_set_param(int letter, double v) { g_param[letter - 'a'] = v; }
eref ex_pi(void) { return mk(T_CONST, C_PI, 0, 0); }
eref ex_e(void) { return mk(T_CONST, C_E, 0, 0); }

int ex_is_num(eref e) { return pool[e].t == T_NUM; }
int ex_is_zero(eref e) { return pool[e].t == T_NUM && pool[e].a == 0; }
int ex_is_one(eref e) { return pool[e].t == T_NUM && pool[e].a == 1 && pool[e].b == 1; }
int ex_is_int(eref e) { return pool[e].t == T_NUM && pool[e].b == 1; }

static int is_e(eref e) { return pool[e].t == T_CONST && pool[e].f == C_E; }

int ex_pi_multiple(eref e, int32_t *p, int32_t *q)
{
    if (pool[e].t == T_NUM && pool[e].a == 0) {
        *p = 0;
        *q = 1;
        return 1;
    }
    if (pool[e].t == T_CONST && pool[e].f == C_PI) {
        *p = 1;
        *q = 1;
        return 1;
    }
    if (pool[e].t == T_MUL && pool[pool[e].a].t == T_NUM && pool[pool[e].b].t == T_CONST &&
        pool[pool[e].b].f == C_PI) {
        *p = pool[pool[e].a].a;
        *q = pool[pool[e].a].b;
        return 1;
    }
    return 0;
}

void ex_split_coef(eref e, int32_t *p, int32_t *q, eref *rest)
{
    if (pool[e].t == T_NUM) {
        *p = pool[e].a;
        *q = pool[e].b;
        *rest = 1;
    } else if (pool[e].t == T_MUL && pool[pool[e].a].t == T_NUM) {
        *p = pool[pool[e].a].a;
        *q = pool[pool[e].a].b;
        *rest = (eref)pool[e].b;
    } else {
        *p = 1;
        *q = 1;
        *rest = e;
    }
}

/* ---- flatten, sort --------------------------------------------------------------------- */

static int flatten(int type, const eref *in, int nin, eref *out, int cap)
{
    eref st[64];
    int sp = 0, n = 0, i;
    for (i = 0; i < nin; i++) {
        if (sp >= 64) {
            ex_set_error(ERR_POOL);
            return n;
        }
        st[sp++] = in[i];
    }
    while (sp > 0) {
        eref e = st[--sp];
        if (pool[e].t == type) {
            if (sp + 2 > 64) {
                ex_set_error(ERR_POOL);
                return n;
            }
            st[sp++] = (eref)pool[e].b;
            st[sp++] = (eref)pool[e].a;
        } else {
            if (n >= cap) {
                ex_set_error(ERR_POOL);
                return n;
            }
            out[n++] = e;
        }
    }
    return n;
}

int ex_terms(eref e, eref *out, int cap) { return flatten(T_ADD, &e, 1, out, cap); }
int ex_factors(eref e, eref *out, int cap) { return flatten(T_MUL, &e, 1, out, cap); }

static void sort_refs(eref *a, int n)
{
    int i, j;
    for (i = 1; i < n; i++) {
        eref v = a[i];
        for (j = i - 1; j >= 0 && a[j] > v; j--)
            a[j + 1] = a[j];
        a[j + 1] = v;
    }
}

static eref chain(int type, const eref *f, int n)
{
    eref acc;
    int i;
    acc = f[n - 1];
    for (i = n - 2; i >= 0; i--)
        acc = mk(type, 0, f[i], acc);
    return acc;
}

/* f sorted, factors are neither NUM nor MUL; coefficient cp/cq first. */
static eref mul_chain(const eref *f, int n, int32_t cp, int32_t cq)
{
    eref acc;
    if (cp == 0)
        return 0;
    if (n == 0)
        return ex_num(cp, cq);
    acc = chain(T_MUL, f, n);
    if (cp == 1 && cq == 1)
        return acc;
    return mk(T_MUL, 0, ex_num(cp, cq), acc);
}

/* ---- sums ------------------------------------------------------------------------------ */

static eref add_list(const eref *in, int nin)
{
    eref t[MAXF], base[MAXF], out[MAXF];
    int32_t cp[MAXF], cq[MAXF];
    int32_t kp = 0, kq = 1;
    int nt, nb = 0, i, j, no = 0;

    nt = flatten(T_ADD, in, nin, t, MAXF);
    for (i = 0; i < nt && !err_flag; i++) {
        eref e = t[i], b;
        int32_t p, q;
        if (pool[e].t == T_NUM) {
            q_add(kp, kq, pool[e].a, pool[e].b, &kp, &kq);
            continue;
        }
        ex_split_coef(e, &p, &q, &b);
        for (j = 0; j < nb; j++)
            if (base[j] == b)
                break;
        if (j == nb) {
            base[nb] = b;
            cp[nb] = p;
            cq[nb] = q;
            nb++;
        } else {
            q_add(cp[j], cq[j], p, q, &cp[j], &cq[j]);
        }
    }
    if (err_flag)
        return 0;
    for (j = 0; j < nb; j++) {
        if (cp[j] == 0)
            continue;
        if (cp[j] == 1 && cq[j] == 1)
            out[no++] = base[j];
        else
            out[no++] = mk(T_MUL, 0, ex_num(cp[j], cq[j]), base[j]);
    }
    if (kp != 0)
        out[no++] = ex_num(kp, kq);
    if (no == 0)
        return 0;
    sort_refs(out, no);
    return chain(T_ADD, out, no);
}

eref ex_add(eref a, eref b)
{
    eref in[2];
    if (err_flag)
        return 0;
    in[0] = a;
    in[1] = b;
    return add_list(in, 2);
}

/* ---- powers of numbers ----------------------------------------------------------------- */

static int factorise(int32_t m, int32_t *pr, int *ex)
{
    int n = 0;
    int32_t f;
    for (f = 2; f <= 31623 && f * f <= m; f++) {
        if (m % f == 0) {
            int c = 0;
            while (m % f == 0) {
                m /= f;
                c++;
            }
            pr[n] = f;
            ex[n] = c;
            n++;
        }
    }
    if (m > 1) {
        pr[n] = m;
        ex[n] = 1;
        n++;
    }
    return n;
}

/*
 * pr^(a*r/s) with a >= 1: the integer part joins the coefficient, the fractional part
 * becomes a radical POW(pr, rem/s reduced).
 */
static void rad_add(int32_t pr, int32_t a, int32_t r, int32_t s, int32_t *cp, int32_t *cq, eref *fac, int *nf)
{
    double td = (double)a * (double)r;
    int32_t t, k, rem, g, kp, kq;

    if (mx_fabs(td) > 2e9) {
        ex_set_error(ERR_OVF);
        return;
    }
    t = a * r;
    k = t / s;
    rem = t - k * s;
    if (rem < 0) {
        rem += s;
        k--;
    }
    q_powi(pr, 1, k, &kp, &kq);
    q_mul(*cp, *cq, kp, kq, cp, cq);
    if (rem > 0) {
        g = igcd(rem, s);
        fac[(*nf)++] = mk(T_POW, 0, ex_num(pr, 1), ex_num(rem / g, s / g));
    }
}

static eref num_pow(int32_t bp, int32_t bq, int32_t ep, int32_t eq)
{
    int32_t pr[12], cp = 1, cq = 1, rp, rq;
    int ex[12], np, i, nf = 0, sign = 1;
    eref fac[24];

    if (eq == 1) {
        q_powi(bp, bq, ep, &rp, &rq);
        return err_flag ? 0 : ex_num(rp, rq);
    }
    if (bp < 0) {
        if (eq % 2 == 0) {
            ex_set_error(ERR_DOMAIN);
            return 0;
        }
        bp = -bp;
        if (ep % 2 != 0)
            sign = -1;
    }
    if (bp == 0) {
        if (ep > 0)
            return 0;
        ex_set_error(ERR_DOMAIN);
        return 0;
    }
    cp = sign;
    np = factorise(bp, pr, ex);
    for (i = 0; i < np; i++)
        rad_add(pr[i], ex[i], ep, eq, &cp, &cq, fac, &nf);
    np = factorise(bq, pr, ex);
    for (i = 0; i < np; i++)
        rad_add(pr[i], ex[i], -ep, eq, &cp, &cq, fac, &nf);
    if (err_flag)
        return 0;
    sort_refs(fac, nf);
    return mul_chain(fac, nf, cp, cq);
}

/* ---- products -------------------------------------------------------------------------- */

static eref mul_list(const eref *in, int nin)
{
    eref f[MAXF], nxt[MAXF], base[MAXF], ex[MAXF];
    int32_t cp = 1, cq = 1;
    int n, nb, nf, i, j, pass;

    n = flatten(T_MUL, in, nin, f, MAXF);
    for (pass = 0; pass < 4 && !err_flag; pass++) {
        int again = 0;
        nb = 0;
        for (i = 0; i < n; i++) {
            eref e = f[i], b, x;
            if (pool[e].t == T_NUM) {
                q_mul(cp, cq, pool[e].a, pool[e].b, &cp, &cq);
                if (cp == 0)
                    return 0;
                continue;
            }
            if (pool[e].t == T_POW) {
                b = (eref)pool[e].a;
                x = (eref)pool[e].b;
            } else if (pool[e].t == T_FN && pool[e].f == F_EXP) {
                b = ex_e();
                x = (eref)pool[e].a;
            } else {
                b = e;
                x = 1;
            }
            for (j = 0; j < nb; j++)
                if (base[j] == b)
                    break;
            if (j == nb) {
                base[nb] = b;
                ex[nb] = x;
                nb++;
            } else {
                ex[j] = ex_add(ex[j], x);
            }
        }
        nf = 0;
        for (j = 0; j < nb && !err_flag; j++) {
            eref r;
            if (ex_is_zero(ex[j]))
                continue;
            if (ex_is_one(ex[j]))
                r = base[j];
            else if (pool[base[j]].t == T_NUM && pool[ex[j]].t == T_NUM)
                r = num_pow(pool[base[j]].a, pool[base[j]].b, pool[ex[j]].a, pool[ex[j]].b);
            else
                r = ex_pow(base[j], ex[j]);
            if (pool[r].t == T_NUM) {
                q_mul(cp, cq, pool[r].a, pool[r].b, &cp, &cq);
                if (cp == 0)
                    return 0;
            } else {
                if (pool[r].t == T_MUL)
                    again = 1;
                nxt[nf++] = r;
            }
        }
        if (!again) {
            sort_refs(nxt, nf);
            if (err_flag)
                return 0;
            return mul_chain(nxt, nf, cp, cq);
        }
        n = flatten(T_MUL, nxt, nf, f, MAXF);
    }
    ex_set_error(ERR_UNSUP);
    return 0;
}

eref ex_mul(eref a, eref b)
{
    eref in[2];
    if (err_flag)
        return 0;
    in[0] = a;
    in[1] = b;
    return mul_list(in, 2);
}

eref ex_neg(eref a) { return ex_mul(ex_int(-1), a); }
eref ex_sub(eref a, eref b) { return ex_add(a, ex_neg(b)); }
eref ex_div(eref a, eref b) { return ex_mul(a, ex_pow(b, ex_int(-1))); }
eref ex_sqrt(eref a) { return ex_pow(a, ex_num(1, 2)); }
eref ex_powi(eref b, int32_t n) { return ex_pow(b, ex_int(n)); }

/* ---- powers ---------------------------------------------------------------------------- */

static eref pow_core(eref b, eref e)
{
    int bt = pool[b].t;

    if (pool[e].t == T_NUM) {
        int32_t ep = pool[e].a, eq = pool[e].b;
        if (ep == 0)
            return 1;
        if (ep == 1 && eq == 1)
            return b;
        if (bt == T_NUM)
            return num_pow(pool[b].a, pool[b].b, ep, eq);
        if (is_e(b))
            return ex_fn(F_EXP, e);
        if (bt == T_FN && pool[b].f == F_EXP)
            return ex_fn(F_EXP, ex_mul((eref)pool[b].a, e));
        if (eq == 1) {
            if (bt == T_POW)
                return ex_pow((eref)pool[b].a, ex_mul((eref)pool[b].b, e));
            if (bt == T_MUL) {
                eref f[MAXF], acc = 1;
                int n = ex_factors(b, f, MAXF), i;
                for (i = 0; i < n && !err_flag; i++)
                    acc = ex_mul(acc, ex_pow(f[i], e));
                return acc;
            }
            if (bt == T_FN && pool[b].f == F_ABS && ep % 2 == 0)
                return ex_pow((eref)pool[b].a, e);
        } else if (bt == T_MUL && pool[pool[b].a].t == T_NUM && pool[pool[b].a].a > 0) {
            eref c = (eref)pool[b].a, rest = (eref)pool[b].b;
            return ex_mul(ex_pow(c, e), ex_pow(rest, e));
        }
        return mk(T_POW, 0, b, e);
    }
    if (bt == T_NUM && pool[b].a == 1 && pool[b].b == 1)
        return 1;
    if (is_e(b))
        return ex_fn(F_EXP, e);
    if (bt == T_FN && pool[b].f == F_EXP)
        return ex_fn(F_EXP, ex_mul((eref)pool[b].a, e));
    return mk(T_POW, 0, b, e);
}

eref ex_pow(eref b, eref e)
{
    eref r;
    if (err_flag)
        return 0;
    if (depth > 6) {
        ex_set_error(ERR_UNSUP);
        return 0;
    }
    depth++;
    r = pow_core(b, e);
    depth--;
    return r;
}

/* ---- functions ------------------------------------------------------------------------- */

static eref ln_int(int32_t n)
{
    int32_t s;
    if (n == 1)
        return 0;
    for (s = 2; (double)s * (double)s <= (double)n; s++) {
        double v = (double)s * (double)s;
        int32_t k = 2;
        while (v < (double)n) {
            v *= (double)s;
            k++;
        }
        if (v == (double)n)
            return ex_mul(ex_int(k), mk(T_FN, F_LN, ex_int(s), 0));
    }
    return mk(T_FN, F_LN, ex_int(n), 0);
}

/* sin of k*pi/12 for k mod 24 in the supported set; returns -1 if not exact. */
static eref sin_k(int k)
{
    static const signed char kind[13] = {0, -1, 1, 2, 3, -1, 4, -1, 3, 2, 1, -1, 0};
    int sgn = 1, kd;
    eref v;

    k = ((k % 24) + 24) % 24;
    if (k > 12) {
        sgn = -1;
        k -= 12;
    }
    kd = kind[k];
    if (kd < 0)
        return -1;
    if (kd == 0)
        return 0;
    switch (kd) {
    case 1:
        v = ex_num(1, 2);
        break;
    case 2:
        v = ex_mul(ex_num(1, 2), ex_pow(ex_int(2), ex_num(1, 2)));
        break;
    case 3:
        v = ex_mul(ex_num(1, 2), ex_pow(ex_int(3), ex_num(1, 2)));
        break;
    default:
        v = 1;
        break;
    }
    return sgn < 0 ? ex_neg(v) : v;
}

static eref pi_frac(int32_t p, int32_t q) { return ex_mul(ex_num(p, q), ex_pi()); }

/* A product or sum of obviously positive things: numbers above 0, pi, e, exp, positive^anything. */
static int all_positive(eref u)
{
    eref t[16];
    int n, i;
    if (pool[u].t == T_ADD)
        n = flatten(T_ADD, &u, 1, t, 16);
    else
        n = flatten(T_MUL, &u, 1, t, 16);
    for (i = 0; i < n; i++) {
        eref q = t[i];
        int ok = 0;
        if (pool[q].t == T_NUM)
            ok = pool[q].a > 0;
        else if (pool[q].t == T_CONST)
            ok = 1;
        else if (pool[q].t == T_FN && pool[q].f == F_EXP)
            ok = 1;
        else if (pool[q].t == T_POW)
            ok = (pool[pool[q].a].t == T_NUM && pool[pool[q].a].a > 0) || pool[pool[q].a].t == T_CONST;
        if (!ok)
            return 0;
    }
    return n > 0;
}

static eref fn_core(int f, eref u)
{
    int ut = pool[u].t;
    int32_t cp, cq, pp, pq;
    eref rest;

    ex_split_coef(u, &cp, &cq, &rest);

    switch (f) {
    case F_EXP:
        if (ex_is_zero(u))
            return 1;
        if (ex_is_one(u))
            return ex_e();
        if (ut == T_FN && pool[u].f == F_LN)
            return (eref)pool[u].a;
        if (ut == T_MUL && pool[pool[u].a].t == T_NUM && pool[pool[u].b].t == T_FN && pool[pool[u].b].f == F_LN)
            return ex_pow((eref)pool[pool[u].b].a, (eref)pool[u].a);
        break;
    case F_LN:
        if (ex_is_one(u))
            return 0;
        if (is_e(u))
            return 1;
        if (ut == T_FN && pool[u].f == F_EXP)
            return (eref)pool[u].a;
        if (ut == T_NUM) {
            if (pool[u].a <= 0) {
                ex_set_error(ERR_DOMAIN);
                return 0;
            }
            if (pool[u].b == 1)
                return ln_int(pool[u].a);
            return ex_sub(ln_int(pool[u].a), ln_int(pool[u].b));
        }
        if (ut == T_POW && pool[pool[u].a].t == T_NUM && pool[pool[u].a].a > 0 && pool[pool[u].b].t != T_NUM)
            return ex_mul((eref)pool[u].b, ex_fn(F_LN, (eref)pool[u].a));
        break;
    case F_ABS:
        if (all_positive(u))
            return u;
        if (ut == T_NUM)
            return ex_num(iabs32(pool[u].a), pool[u].b);
        if (ut == T_FN && (pool[u].f == F_ABS || pool[u].f == F_EXP))
            return u;
        if (ut == T_POW && pool[pool[u].b].t == T_NUM && pool[pool[u].b].b == 1 && pool[pool[u].b].a % 2 == 0)
            return u;
        if (ut == T_MUL && pool[pool[u].a].t == T_NUM && (cp < 0 || (cp != 1 || cq != 1)))
            return ex_mul(ex_num(iabs32(cp), cq), ex_fn(F_ABS, rest));
        break;
    case F_SIN:
    case F_TAN:
    case F_ASIN:
    case F_ATAN:
    case F_SINH:
    case F_TANH:
        if (cp < 0 && !ex_is_zero(u))
            return ex_neg(ex_fn(f, ex_neg(u)));
        break;
    case F_COS:
    case F_COSH:
        if (cp < 0)
            return ex_fn(f, ex_neg(u));
        break;
    case F_ACOS:
        if (cp < 0 && !ex_is_zero(u))
            return ex_sub(ex_pi(), ex_fn(F_ACOS, ex_neg(u)));
        break;
    default:
        break;
    }

    /* Exact trigonometric values at multiples of pi/12 that have simple forms. */
    if (f == F_SIN || f == F_COS || f == F_TAN) {
        if (ex_pi_multiple(u, &pp, &pq) && mx_fabs((double)pp) < 1e7) {
            int32_t t = pp * 12;
            if (t % pq == 0) {
                int k = (int)((t / pq) % 24);
                eref s = sin_k(f == F_COS ? k + 6 : k);
                if (f == F_TAN) {
                    eref c = sin_k(k + 6);
                    if (s >= 0 && c >= 0) {
                        if (ex_is_zero(c)) {
                            ex_set_error(ERR_DOMAIN);
                            return 0;
                        }
                        return ex_div(s, c);
                    }
                } else if (s >= 0) {
                    return s;
                }
            }
        }
    }
    if (f == F_SIN || f == F_TAN || f == F_ASIN || f == F_ATAN || f == F_ACOS) {
        eref half = ex_num(1, 2), r2 = ex_mul(half, ex_pow(ex_int(2), half)), r3 = ex_mul(half, ex_pow(ex_int(3), half));
        if (f == F_ASIN) {
            if (ex_is_zero(u))
                return 0;
            if (u == half)
                return pi_frac(1, 6);
            if (u == r2)
                return pi_frac(1, 4);
            if (u == r3)
                return pi_frac(1, 3);
            if (ex_is_one(u))
                return pi_frac(1, 2);
        } else if (f == F_ACOS) {
            if (ex_is_one(u))
                return 0;
            if (u == r3)
                return pi_frac(1, 6);
            if (u == r2)
                return pi_frac(1, 4);
            if (u == half)
                return pi_frac(1, 3);
            if (ex_is_zero(u))
                return pi_frac(1, 2);
        } else if (f == F_ATAN) {
            if (ex_is_zero(u))
                return 0;
            if (ex_is_one(u))
                return pi_frac(1, 4);
            if (u == ex_mul(ex_num(1, 3), ex_pow(ex_int(3), half)))
                return pi_frac(1, 6);
            if (u == ex_pow(ex_int(3), half))
                return pi_frac(1, 3);
        } else if (ex_is_zero(u)) {
            return 0; /* sin 0, tan 0 */
        }
    }
    if ((f == F_SINH || f == F_TANH) && ex_is_zero(u))
        return 0;
    if (f == F_COSH && ex_is_zero(u))
        return 1;
    return mk(T_FN, f, u, 0);
}

eref ex_fn(int f, eref u)
{
    eref r;
    if (err_flag)
        return 0;
    if (depth > 6) {
        ex_set_error(ERR_UNSUP);
        return 0;
    }
    depth++;
    r = fn_core(f, u);
    depth--;
    return r;
}

/* ---- reach, substitution --------------------------------------------------------------- */

static void mark_reach(eref root)
{
    int i;
    for (i = 0; i <= root; i++)
        reach[i] = 0;
    reach[root] = 1;
    for (i = root; i >= 0; i--) {
        if (!reach[i])
            continue;
        switch (pool[i].t) {
        case T_ADD:
        case T_MUL:
        case T_POW:
            reach[pool[i].a] = 1;
            reach[pool[i].b] = 1;
            break;
        case T_FN:
            reach[pool[i].a] = 1;
            break;
        default:
            break;
        }
    }
}

eref ex_subst(eref root, eref repl)
{
    int i;
    mark_reach(root);
    for (i = 0; i <= root && !err_flag; i++) {
        node n;
        if (!reach[i])
            continue;
        n = pool[i];
        if (!n.d) {
            memo[i] = (eref)i;
            continue;
        }
        switch (n.t) {
        case T_VAR:
            memo[i] = repl;
            break;
        case T_ADD:
            memo[i] = ex_add(memo[n.a], memo[n.b]);
            break;
        case T_MUL:
            memo[i] = ex_mul(memo[n.a], memo[n.b]);
            break;
        case T_POW:
            memo[i] = ex_pow(memo[n.a], memo[n.b]);
            break;
        case T_FN:
            memo[i] = ex_fn(n.f, memo[n.a]);
            break;
        default:
            memo[i] = (eref)i;
            break;
        }
    }
    return err_flag ? 0 : memo[root];
}

/* ---- numeric evaluation ---------------------------------------------------------------- */

#define EVMAX 320 /* most nodes one evaluation can hold */
static eref evl[EVMAX];
static int16_t epos[EX_POOL]; /* node index -> position in evl */
static int nev;
static double val[EVMAX];

int ex_compile(eref root)
{
    int i, n = 0;
    mark_reach(root);
    for (i = 0; i <= root; i++)
        if (reach[i])
            n++;
    nev = 0;
    if (n > EVMAX)
        return 0; /* too big to evaluate: ex_eval then gives NaN */
    for (i = 0; i <= root; i++)
        if (reach[i]) {
            epos[i] = (int16_t)nev;
            evl[nev++] = (eref)i;
        }
    return nev;
}

static double nan_d(void)
{
    double z = 0.0;
    return z / z;
}

static double pow_d(double b, double e)
{
    int n;
    if (e == 0.0)
        return 1.0;
    if (e == 1.0)
        return b;
    if (e > -64.0 && e < 64.0 && e == (double)(int)e) {
        double r = 1.0, p = b;
        n = (int)e;
        if (n < 0) {
            if (b == 0.0)
                return nan_d();
            n = -n;
            p = 1.0 / b;
        }
        while (n > 0) {
            if (n & 1)
                r *= p;
            p *= p;
            n >>= 1;
        }
        return r;
    }
    if (b > 0.0)
        return mx_exp(e * mx_ln(b));
    if (b == 0.0)
        return e > 0.0 ? 0.0 : nan_d();
    {
        int q;
        for (q = 3; q <= 9; q += 2) {
            double t = e * (double)q, r;
            if (!(t > -1e9 && t < 1e9))
                continue;
            r = (double)(long)(t + (t < 0 ? -0.5 : 0.5));
            if (mx_fabs(t - r) < 1e-9) {
                double m = mx_exp(e * mx_ln(-b));
                return (((long)r) % 2 != 0) ? -m : m;
            }
        }
    }
    return nan_d();
}

static double fn_d(int f, double x)
{
    double s, c, a, b;
    switch (f) {
    case F_SIN:
        return mx_sin(x);
    case F_COS:
        return mx_cos(x);
    case F_TAN:
        s = mx_sin(x);
        c = mx_cos(x);
        return s / c;
    case F_LN:
        return mx_ln(x);
    case F_EXP:
        return mx_exp(x);
    case F_ASIN:
        if (x > 1.0 || x < -1.0)
            return nan_d();
        return mx_atan2(x, mx_sqrt(1.0 - x * x));
    case F_ACOS:
        if (x > 1.0 || x < -1.0)
            return nan_d();
        return mx_atan2(mx_sqrt(1.0 - x * x), x);
    case F_ATAN:
        return mx_atan2(x, 1.0);
    case F_SINH:
        a = mx_exp(x);
        b = mx_exp(-x);
        return 0.5 * (a - b);
    case F_COSH:
        a = mx_exp(x);
        b = mx_exp(-x);
        return 0.5 * (a + b);
    case F_TANH:
        a = mx_exp(x);
        b = mx_exp(-x);
        return (a - b) / (a + b);
    case F_ABS:
        return mx_fabs(x);
    default:
        return nan_d();
    }
}

double ex_eval(double x)
{
    int k;
    if (nev == 0)
        return nan_d();
    for (k = 0; k < nev; k++) {
        node *n = &pool[evl[k]];
        switch (n->t) {
        case T_NUM:
            val[k] = (double)n->a / (double)n->b;
            break;
        case T_VAR:
            val[k] = n->f < 2 ? x : g_param[n->f - 2];
            break;
        case T_CONST:
            val[k] = n->f == C_PI ? MX_PI : 2.71828182845904523536;
            break;
        case T_ADD:
            val[k] = val[epos[n->a]] + val[epos[n->b]];
            break;
        case T_MUL:
            val[k] = val[epos[n->a]] * val[epos[n->b]];
            break;
        case T_POW:
            val[k] = pow_d(val[epos[n->a]], val[epos[n->b]]);
            break;
        default:
            val[k] = fn_d(n->f, val[epos[n->a]]);
            break;
        }
    }
    return val[nev - 1];
}

int ex_const_value(eref e, double *v)
{
    if (pool[e].d)
        return 0;
    if (ex_compile(e) == 0)
        return 0;
    *v = ex_eval(0.0);
    return *v == *v;
}

void ex_reset(void)
{
    int i;
    double z = 0.0;
    for (i = 0; i < 26; i++)
        g_param[i] = z / z; /* NaN until a caller sets it */
    for (i = 0; i < HSIZE; i++)
        htab[i] = 0;
    ncount = 0;
    err_flag = ERR_NONE;
    depth = 0;
    mk(T_NUM, 0, 0, 1); /* node 0 */
    mk(T_NUM, 0, 1, 1); /* node 1 */
}

/* ---- differentiation ------------------------------------------------------------------- */

eref ex_diff(eref root)
{
    int i;
    mark_reach(root);
    for (i = 0; i <= root && !err_flag; i++) {
        node n;
        eref u, du, r;
        if (!reach[i])
            continue;
        n = pool[i];
        if (!n.d) {
            memo[i] = 0;
            continue;
        }
        switch (n.t) {
        case T_VAR:
            memo[i] = 1;
            break;
        case T_ADD:
            memo[i] = ex_add(memo[n.a], memo[n.b]);
            break;
        case T_MUL:
            memo[i] = ex_add(ex_mul(memo[n.a], (eref)n.b), ex_mul((eref)n.a, memo[n.b]));
            break;
        case T_POW: {
            eref b = (eref)n.a, e = (eref)n.b, db = memo[b], de = memo[e];
            if (de == 0)
                r = ex_mul(ex_mul(e, ex_pow(b, ex_sub(e, 1))), db);
            else if (db == 0)
                r = ex_mul(ex_mul((eref)i, ex_fn(F_LN, b)), de);
            else
                r = ex_mul((eref)i, ex_add(ex_mul(de, ex_fn(F_LN, b)), ex_div(ex_mul(e, db), b)));
            memo[i] = r;
            break;
        }
        default: /* T_FN */
            u = (eref)n.a;
            du = memo[u];
            switch (n.f) {
            case F_SIN:
                r = ex_fn(F_COS, u);
                break;
            case F_COS:
                r = ex_neg(ex_fn(F_SIN, u));
                break;
            case F_TAN:
                r = ex_add(1, ex_pow((eref)i, ex_int(2)));
                break;
            case F_LN:
                r = ex_pow(u, ex_int(-1));
                break;
            case F_EXP:
                r = (eref)i;
                break;
            case F_ASIN:
                r = ex_pow(ex_sub(1, ex_pow(u, ex_int(2))), ex_num(-1, 2));
                break;
            case F_ACOS:
                r = ex_neg(ex_pow(ex_sub(1, ex_pow(u, ex_int(2))), ex_num(-1, 2)));
                break;
            case F_ATAN:
                r = ex_pow(ex_add(1, ex_pow(u, ex_int(2))), ex_int(-1));
                break;
            case F_SINH:
                r = ex_fn(F_COSH, u);
                break;
            case F_COSH:
                r = ex_fn(F_SINH, u);
                break;
            case F_TANH:
                r = ex_sub(1, ex_pow((eref)i, ex_int(2)));
                break;
            default: /* abs */
                r = ex_mul(u, ex_pow((eref)i, ex_int(-1)));
                break;
            }
            memo[i] = ex_mul(r, du);
            break;
        }
    }
    return err_flag ? 0 : memo[root];
}

/* ---- expansion ------------------------------------------------------------------------- */

static eref expand_mul(eref a, eref b)
{
    eref ta[48], tb[48], acc = 0;
    int na, nb, i, j;

    if (pool[a].t != T_ADD && pool[b].t != T_ADD)
        return ex_mul(a, b);
    na = ex_terms(a, ta, 48);
    nb = ex_terms(b, tb, 48);
    if (na * nb > 600) {
        ex_set_error(ERR_POOL);
        return 0;
    }
    for (i = 0; i < na && !err_flag; i++)
        for (j = 0; j < nb && !err_flag; j++)
            acc = ex_add(acc, ex_mul(ta[i], tb[j]));
    return acc;
}

eref ex_expand(eref root)
{
    int i;
    mark_reach(root);
    for (i = 0; i <= root && !err_flag; i++) {
        node n;
        if (!reach[i])
            continue;
        n = pool[i];
        switch (n.t) {
        case T_ADD:
            memo[i] = ex_add(memo[n.a], memo[n.b]);
            break;
        case T_MUL:
            memo[i] = expand_mul(memo[n.a], memo[n.b]);
            break;
        case T_POW: {
            eref b = memo[n.a], e = memo[n.b];
            if (pool[b].t == T_ADD && pool[e].t == T_NUM && pool[e].b == 1 && pool[e].a >= 2 && pool[e].a <= 8) {
                eref acc = b;
                int k;
                for (k = 1; k < pool[e].a && !err_flag; k++)
                    acc = expand_mul(acc, b);
                memo[i] = acc;
            } else {
                memo[i] = ex_pow(b, e);
            }
            break;
        }
        case T_FN:
            memo[i] = ex_fn(n.f, memo[n.a]);
            break;
        default:
            memo[i] = (eref)i;
            break;
        }
    }
    return err_flag ? 0 : memo[root];
}

/* ---- helpers for the integrator -------------------------------------------------------- */

int ex_qadd(int32_t ap, int32_t aq, int32_t bp, int32_t bq, int32_t *rp, int32_t *rq)
{
    int old = err_flag, bad;
    err_flag = ERR_NONE;
    q_add(ap, aq, bp, bq, rp, rq);
    bad = err_flag;
    err_flag = old;
    return bad == ERR_NONE;
}

int ex_qmul(int32_t ap, int32_t aq, int32_t bp, int32_t bq, int32_t *rp, int32_t *rq)
{
    int old = err_flag, bad;
    err_flag = ERR_NONE;
    q_mul(ap, aq, bp, bq, rp, rq);
    bad = err_flag;
    err_flag = old;
    return bad == ERR_NONE;
}

int32_t ex_gcd(int32_t a, int32_t b) { return igcd(a, b); }

eref ex_tvar(void) { return mk(T_VAR, 1, 0, 0); }
int ex_is_x(eref e) { return pool[e].t == T_VAR && pool[e].f == 0; }

int ex_uses_x(eref root)
{
    int i;
    mark_reach(root);
    for (i = 0; i <= root; i++)
        if (reach[i] && pool[i].t == T_VAR && pool[i].f == 0)
            return 1;
    return 0;
}

eref ex_replace(eref root, eref from, eref to)
{
    int i;
    mark_reach(root);
    for (i = 0; i <= root && !err_flag; i++) {
        node n;
        if (!reach[i])
            continue;
        if (i == from) {
            memo[i] = to;
            continue;
        }
        n = pool[i];
        switch (n.t) {
        case T_ADD:
        case T_MUL:
        case T_POW:
            if (memo[n.a] == n.a && memo[n.b] == n.b)
                memo[i] = (eref)i;
            else if (n.t == T_ADD)
                memo[i] = ex_add(memo[n.a], memo[n.b]);
            else if (n.t == T_MUL)
                memo[i] = ex_mul(memo[n.a], memo[n.b]);
            else
                memo[i] = ex_pow(memo[n.a], memo[n.b]);
            break;
        case T_FN:
            memo[i] = memo[n.a] == n.a ? (eref)i : ex_fn(n.f, memo[n.a]);
            break;
        default:
            memo[i] = (eref)i;
            break;
        }
    }
    return err_flag ? 0 : memo[root];
}

int ex_nodes(eref root, eref *out, int cap)
{
    int i, n = 0;
    mark_reach(root);
    for (i = root; i >= 0 && n < cap; i--)
        if (reach[i])
            out[n++] = (eref)i;
    return n;
}

/* ---- together, tidy -------------------------------------------------------------------- */

static eref memoD[EX_POOL];

void ex_together_nd(eref root, eref *num, eref *den)
{
    int i;
    mark_reach(root);
    for (i = 0; i <= root && !err_flag; i++) {
        node n;
        eref n1, d1, n2, d2;
        if (!reach[i])
            continue;
        n = pool[i];
        memo[i] = (eref)i;
        memoD[i] = 1;
        switch (n.t) {
        case T_ADD:
            n1 = memo[n.a];
            d1 = memoD[n.a];
            n2 = memo[n.b];
            d2 = memoD[n.b];
            if (d1 == d2) {
                memo[i] = ex_add(n1, n2);
                memoD[i] = d1;
            } else {
                memo[i] = ex_add(expand_mul(n1, d2), expand_mul(n2, d1));
                memoD[i] = expand_mul(d1, d2);
            }
            break;
        case T_MUL:
            memo[i] = expand_mul(memo[n.a], memo[n.b]);
            memoD[i] = expand_mul(memoD[n.a], memoD[n.b]);
            break;
        case T_POW:
            if (pool[n.b].t == T_NUM && pool[n.b].b == 1 && pool[n.b].a != 0 && pool[n.b].a >= -8 && pool[n.b].a <= 8) {
                int32_t k = pool[n.b].a, m = k < 0 ? -k : k, j;
                eref a = memo[n.a], b = memoD[n.a], pa = a, pb = b;
                for (j = 1; j < m && !err_flag; j++) {
                    pa = expand_mul(pa, a);
                    pb = expand_mul(pb, b);
                }
                if (k > 0) {
                    memo[i] = pa;
                    memoD[i] = pb;
                } else {
                    memo[i] = pb;
                    memoD[i] = pa;
                }
            }
            break;
        default:
            break;
        }
    }
    if (err_flag) {
        *num = 0;
        *den = 1;
        return;
    }
    *num = memo[root];
    *den = memoD[root];
}

eref ex_together(eref e)
{
    eref n, d;
    ex_together_nd(e, &n, &d);
    return err_flag ? 0 : ex_div(n, d);
}

eref ex_tidy(eref root)
{
    int i;
    mark_reach(root);
    for (i = 0; i <= root && !err_flag; i++) {
        node n;
        if (!reach[i])
            continue;
        n = pool[i];
        switch (n.t) {
        case T_ADD:
            memo[i] = ex_add(memo[n.a], memo[n.b]);
            break;
        case T_MUL:
            if (pool[memo[n.a]].t == T_NUM && pool[memo[n.b]].t == T_ADD) {
                eref t[40], acc = 0;
                int nt = ex_terms(memo[n.b], t, 40), k;
                for (k = 0; k < nt && !err_flag; k++)
                    acc = ex_add(acc, ex_mul(memo[n.a], t[k]));
                memo[i] = acc;
            } else {
                memo[i] = ex_mul(memo[n.a], memo[n.b]);
            }
            break;
        case T_POW:
            memo[i] = ex_pow(memo[n.a], memo[n.b]);
            break;
        case T_FN:
            memo[i] = ex_fn(n.f, memo[n.a]);
            break;
        default:
            memo[i] = (eref)i;
            break;
        }
    }
    return err_flag ? 0 : memo[root];
}

eref ex_diff_of(eref e) { return memo[e]; }
