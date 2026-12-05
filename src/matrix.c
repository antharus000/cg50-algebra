#include "matrix.h"

static eref det_perm(eref a[MAT_MAX][MAT_MAX], int n)
{
    int perm[MAT_MAX], i, j;
    eref acc = 0;

    if (n == 0)
        return 1;
    for (i = 0; i < n; i++)
        perm[i] = i;
    for (;;) {
        int inv = 0, t;
        eref term;
        for (i = 0; i < n; i++)
            for (j = i + 1; j < n; j++)
                if (perm[i] > perm[j])
                    inv++;
        term = (inv & 1) ? ex_int(-1) : (eref)1;
        for (i = 0; i < n && term != 0; i++)
            term = ex_mul(term, a[i][perm[i]]);
        acc = ex_add(acc, ex_expand(term)); /* expanding each term keeps the pool small */
        if (ex_error())
            return 0;
        i = n - 2; /* next permutation in lexicographic order */
        while (i >= 0 && perm[i] > perm[i + 1])
            i--;
        if (i < 0)
            break;
        j = n - 1;
        while (perm[j] < perm[i])
            j--;
        t = perm[i];
        perm[i] = perm[j];
        perm[j] = t;
        for (j = i + 1, t = n - 1; j < t; j++, t--) {
            int s = perm[j];
            perm[j] = perm[t];
            perm[t] = s;
        }
    }
    return ex_expand(acc);
}

/* 4 x 4: expand along the first row, so each 3 x 3 minor is expanded before it is multiplied up
 * (far fewer nodes than 24 products of four sums). Smaller sizes use the permutation sum. */
static eref det_of(eref a[MAT_MAX][MAT_MAX], int n)
{
    eref sub[MAT_MAX][MAT_MAX], acc = 0, d, t;
    int j, r, c;

    if (n < 4)
        return det_perm(a, n);
    for (j = 0; j < 4; j++) {
        if (a[0][j] == 0)
            continue;
        for (r = 1; r < 4; r++) {
            int cc = 0;
            for (c = 0; c < 4; c++)
                if (c != j)
                    sub[r - 1][cc++] = a[r][c];
        }
        d = det_perm(sub, 3);
        if (ex_error())
            return 0;
        t = ex_expand(ex_mul(a[0][j], d));
        acc = ex_add(acc, (j & 1) ? ex_neg(t) : t);
    }
    return ex_error() ? 0 : ex_expand(acc);
}

eref mat_det(const matrix *m)
{
    eref a[MAT_MAX][MAT_MAX];
    int i, j;
    for (i = 0; i < m->n; i++)
        for (j = 0; j < m->n; j++)
            a[i][j] = m->a[i][j];
    return det_of(a, m->n);
}

int mat_adjugate(const matrix *m, matrix *adj)
{
    int n = m->n, i, j, r, c;
    eref sub[MAT_MAX][MAT_MAX];

    adj->n = n;
    if (n == 1) {
        adj->a[0][0] = 1;
        return 1;
    }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            int rr = 0;
            eref d;
            for (r = 0; r < n; r++) {
                int cc = 0;
                if (r == i)
                    continue;
                for (c = 0; c < n; c++) {
                    if (c == j)
                        continue;
                    sub[rr][cc++] = m->a[r][c];
                }
                rr++;
            }
            d = det_of(sub, n - 1);
            if (ex_error())
                return 0;
            adj->a[j][i] = ((i + j) & 1) ? ex_expand(ex_neg(d)) : d; /* transpose of the cofactors */
        }
    return !ex_error();
}

eref mat_charpoly(const matrix *m)
{
    eref b[MAT_MAX][MAT_MAX], d;
    int i, j;
    for (i = 0; i < m->n; i++)
        for (j = 0; j < m->n; j++)
            b[i][j] = i == j ? ex_sub(ex_x(), m->a[i][j]) : ex_neg(m->a[i][j]); /* xI - A */
    d = det_of(b, m->n);
    return d;
}
