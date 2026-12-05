#include "poly.h"
#include "mathx.h"

void poly_zero(poly *a)
{
    int i;
    for (i = 0; i < POLYN; i++) {
        a->p[i] = 0;
        a->q[i] = 1;
    }
    a->deg = 0;
}

int poly_is_zero(const poly *a) { return a->deg == 0 && a->p[0] == 0; }

static void trim(poly *a)
{
    while (a->deg > 0 && a->p[a->deg] == 0)
        a->deg--;
}

static int qdiv(int32_t ap, int32_t aq, int32_t bp, int32_t bq, int32_t *rp, int32_t *rq)
{
    if (bp == 0)
        return 0;
    if (bp < 0) {
        bp = -bp;
        ap = -ap;
    }
    return ex_qmul(ap, aq, bq, bp, rp, rq);
}

int poly_from_expr(eref e, poly *out)
{
    eref t[24];
    int n, i;
    poly_zero(out);
    n = ex_terms(e, t, 24);
    if (ex_error())
        return 0;
    for (i = 0; i < n; i++) {
        int32_t cp, cq;
        eref rest;
        int k;
        ex_split_coef(t[i], &cp, &cq, &rest);
        if (rest == 1) {
            k = 0;
        } else if (ex_is_x(rest)) {
            k = 1;
        } else if (ex_type(rest) == T_POW && ex_is_x(ex_l(rest)) && ex_is_int(ex_r(rest)) && ex_p(ex_r(rest)) >= 2 &&
                   ex_p(ex_r(rest)) < POLYN) {
            k = ex_p(ex_r(rest));
        } else {
            return 0;
        }
        if (!ex_qadd(out->p[k], out->q[k], cp, cq, &out->p[k], &out->q[k]))
            return 0;
        if (k > out->deg)
            out->deg = k;
    }
    trim(out);
    return 1;
}

eref poly_to_expr(const poly *a)
{
    eref acc = 0;
    int k;
    for (k = 0; k <= a->deg; k++)
        if (a->p[k] != 0)
            acc = ex_add(acc, ex_mul(ex_num(a->p[k], a->q[k]), ex_powi(ex_x(), k)));
    return acc;
}

int poly_mul(const poly *a, const poly *b, poly *out)
{
    int i, j;
    poly_zero(out);
    if (a->deg + b->deg >= POLYN)
        return 0;
    out->deg = a->deg + b->deg;
    for (i = 0; i <= a->deg; i++)
        for (j = 0; j <= b->deg; j++) {
            int32_t mp, mq;
            if (a->p[i] == 0 || b->p[j] == 0)
                continue;
            if (!ex_qmul(a->p[i], a->q[i], b->p[j], b->q[j], &mp, &mq))
                return 0;
            if (!ex_qadd(out->p[i + j], out->q[i + j], mp, mq, &out->p[i + j], &out->q[i + j]))
                return 0;
        }
    trim(out);
    return 1;
}

int poly_divmod(const poly *n, const poly *d, poly *quo, poly *rem)
{
    int guard;
    if (poly_is_zero(d))
        return 0;
    *rem = *n;
    poly_zero(quo);
    for (guard = 0; guard < POLYN + 1; guard++) {
        int k, i;
        int32_t cp, cq;
        if (poly_is_zero(rem) || rem->deg < d->deg)
            break;
        k = rem->deg - d->deg;
        if (!qdiv(rem->p[rem->deg], rem->q[rem->deg], d->p[d->deg], d->q[d->deg], &cp, &cq))
            return 0;
        quo->p[k] = cp;
        quo->q[k] = cq;
        if (k > quo->deg)
            quo->deg = k;
        for (i = 0; i <= d->deg; i++) {
            int32_t mp, mq;
            if (d->p[i] == 0)
                continue;
            if (!ex_qmul(cp, cq, d->p[i], d->q[i], &mp, &mq))
                return 0;
            if (!ex_qadd(rem->p[i + k], rem->q[i + k], -mp, mq, &rem->p[i + k], &rem->q[i + k]))
                return 0;
        }
        rem->p[rem->deg] = 0;
        rem->q[rem->deg] = 1;
        trim(rem);
        if (rem->deg == 0 && rem->p[0] == 0)
            break;
    }
    trim(quo);
    return 1;
}

/* ---- rational roots -------------------------------------------------------------------- */

static int root_test(const int32_t *c, int deg, int32_t n, int32_t m)
{
    int32_t vp = 0, vq = 1;
    int i;
    for (i = deg; i >= 0; i--) {
        if (!ex_qmul(vp, vq, n, m, &vp, &vq))
            return 0;
        if (!ex_qadd(vp, vq, c[i], 1, &vp, &vq))
            return 0;
    }
    return vp == 0;
}

int poly_find_root(const poly *a, int32_t *rp, int32_t *rq)
{
    int32_t c[POLYN], lcm = 1, i, n, m;
    int d;
    if (a->deg == 0)
        return 0;
    if (a->p[0] == 0) {
        *rp = 0;
        *rq = 1;
        return 1;
    }
    for (i = 0; i <= a->deg; i++) {
        int32_t g = ex_gcd(lcm, a->q[i]);
        double t = (double)(lcm / g) * (double)a->q[i];
        if (t > 1e9)
            return 0;
        lcm = (int32_t)t;
    }
    for (i = 0; i <= a->deg; i++) {
        double t = (double)a->p[i] * (double)(lcm / a->q[i]);
        if (t > 1e9 || t < -1e9)
            return 0;
        c[i] = (int32_t)t;
    }
    {
        int32_t c0 = c[0] < 0 ? -c[0] : c[0], cd = c[a->deg] < 0 ? -c[a->deg] : c[a->deg];
        int32_t dn[400], dm[400];
        int nn = 0, nm = 0;
        for (d = 1; (double)d * (double)d <= (double)c0 && nn < 398; d++)
            if (c0 % d == 0) {
                dn[nn++] = d;
                if (d != c0 / d)
                    dn[nn++] = c0 / d;
            }
        for (d = 1; (double)d * (double)d <= (double)cd && nm < 398; d++)
            if (cd % d == 0) {
                dm[nm++] = d;
                if (d != cd / d)
                    dm[nm++] = cd / d;
            }
        for (i = 0; i < nn; i++)
            for (m = 0; m < nm; m++) {
                int32_t g = ex_gcd(dn[i], dm[m]);
                int sgn;
                if (g != 1)
                    continue;
                for (sgn = 1; sgn >= -1; sgn -= 2) {
                    n = sgn * dn[i];
                    /* a double check first keeps the exact test rare */
                    {
                        double r = (double)n / (double)dm[m], v = 0.0, sc = 0.0, pw = 1.0;
                        int k;
                        for (k = 0; k <= a->deg; k++) {
                            v += (double)c[k] * pw;
                            sc += mx_fabs((double)c[k] * pw);
                            pw *= r;
                        }
                        if (mx_fabs(v) > 1e-6 * sc)
                            continue;
                    }
                    if (root_test(c, a->deg, n, dm[m])) {
                        *rp = n;
                        *rq = dm[m];
                        return 1;
                    }
                }
            }
    }
    return 0;
}

int poly_factor(const poly *a, polyfac *out)
{
    poly cur = *a, lin, quo, rem;
    int guard;
    out->nroots = 0;
    for (guard = 0; guard < POLYN; guard++) {
        int32_t rp, rq;
        int j;
        if (cur.deg == 0 || !poly_find_root(&cur, &rp, &rq))
            break;
        poly_zero(&lin);
        lin.deg = 1;
        lin.p[0] = -rp;
        lin.q[0] = rq;
        lin.p[1] = 1;
        lin.q[1] = 1;
        if (!poly_divmod(&cur, &lin, &quo, &rem) || !poly_is_zero(&rem))
            return 0;
        cur = quo;
        for (j = 0; j < out->nroots; j++)
            if (out->rp[j] == rp && out->rq[j] == rq)
                break;
        if (j == out->nroots) {
            out->rp[j] = rp;
            out->rq[j] = rq;
            out->mult[j] = 0;
            out->nroots++;
        }
        out->mult[j]++;
    }
    out->rest = cur;
    return 1;
}

/* ---- partial fractions ----------------------------------------------------------------- */

/* Solves M x = b for n unknowns by Gauss-Jordan with rationals; a is n x (n+1) augmented. */
static int solve(int n, int32_t mp[POLYN][POLYN + 1], int32_t mq[POLYN][POLYN + 1])
{
    int col, row, r, c;
    for (col = 0; col < n; col++) {
        int piv = -1;
        for (row = col; row < n; row++)
            if (mp[row][col] != 0) {
                piv = row;
                break;
            }
        if (piv < 0)
            return 0;
        if (piv != col)
            for (c = 0; c <= n; c++) {
                int32_t tp = mp[piv][c], tq = mq[piv][c];
                mp[piv][c] = mp[col][c];
                mq[piv][c] = mq[col][c];
                mp[col][c] = tp;
                mq[col][c] = tq;
            }
        for (r = 0; r < n; r++) {
            int32_t fp, fq;
            if (r == col || mp[r][col] == 0)
                continue;
            if (!qdiv(mp[r][col], mq[r][col], mp[col][col], mq[col][col], &fp, &fq))
                return 0;
            for (c = col; c <= n; c++) {
                int32_t tp, tq;
                if (!ex_qmul(fp, fq, mp[col][c], mq[col][c], &tp, &tq))
                    return 0;
                if (!ex_qadd(mp[r][c], mq[r][c], -tp, tq, &mp[r][c], &mq[r][c]))
                    return 0;
            }
        }
    }
    for (row = 0; row < n; row++) {
        int32_t xp, xq;
        if (!qdiv(mp[row][n], mq[row][n], mp[row][row], mq[row][row], &xp, &xq))
            return 0;
        mp[row][n] = xp;
        mq[row][n] = xq;
    }
    return 1;
}

int poly_pfrac(const poly *n, const poly *d, pfrac *out)
{
    poly rem, basis[POLYN], lin, lpow, quo, r2;
    int32_t mp[POLYN][POLYN + 1], mq[POLYN][POLYN + 1];
    int unk = 0, i, j, k, row;

    if (poly_is_zero(d))
        return 0;
    if (!poly_divmod(n, d, &out->quo, &rem))
        return 0;
    if (!poly_factor(d, &out->fac))
        return 0;
    if (out->fac.rest.deg != 0 && out->fac.rest.deg != 2)
        return 0;
    out->has_quad = out->fac.rest.deg == 2;
    out->nA = 0;
    for (i = 0; i < POLYN; i++) {
        out->ap[i] = 0;
        out->aq[i] = 1;
    }
    out->bp = out->cp = 0;
    out->bq = out->cq = 1;
    if (poly_is_zero(&rem))
        return 1;
    /* basis[u] = D / (x - r_i)^j, then D / rest times x and 1 */
    for (i = 0; i < out->fac.nroots; i++) {
        poly_zero(&lin);
        lin.deg = 1;
        lin.p[0] = -out->fac.rp[i];
        lin.q[0] = out->fac.rq[i];
        lin.p[1] = 1;
        lin.q[1] = 1;
        lpow = lin;
        for (j = 1; j <= out->fac.mult[i]; j++) {
            if (j > 1 && !poly_mul(&lpow, &lin, &r2))
                return 0;
            if (j > 1)
                lpow = r2;
            if (unk >= POLYN || !poly_divmod(d, &lpow, &basis[unk], &r2) || !poly_is_zero(&r2))
                return 0;
            unk++;
        }
    }
    out->nA = unk;
    if (out->has_quad) {
        poly xp;
        if (!poly_divmod(d, &out->fac.rest, &quo, &r2) || !poly_is_zero(&r2))
            return 0;
        poly_zero(&xp);
        xp.deg = 1;
        xp.p[1] = 1;
        if (unk + 2 > POLYN || !poly_mul(&quo, &xp, &basis[unk]))
            return 0;
        basis[unk + 1] = quo;
        unk += 2;
    }
    if (unk != d->deg)
        return 0;
    for (row = 0; row < unk; row++)
        for (k = 0; k <= unk; k++) {
            mp[row][k] = 0;
            mq[row][k] = 1;
        }
    for (k = 0; k < unk; k++)
        for (row = 0; row <= basis[k].deg && row < unk; row++) {
            mp[row][k] = basis[k].p[row];
            mq[row][k] = basis[k].q[row];
        }
    for (row = 0; row <= rem.deg && row < unk; row++) {
        mp[row][unk] = rem.p[row];
        mq[row][unk] = rem.q[row];
    }
    if (!solve(unk, mp, mq))
        return 0;
    for (k = 0; k < out->nA; k++) {
        out->ap[k] = mp[k][unk];
        out->aq[k] = mq[k][unk];
    }
    if (out->has_quad) {
        out->bp = mp[out->nA][unk];
        out->bq = mq[out->nA][unk];
        out->cp = mp[out->nA + 1][unk];
        out->cq = mq[out->nA + 1][unk];
    }
    return 1;
}
