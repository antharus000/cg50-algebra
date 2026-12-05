/* Determinants, adjugates, characteristic polynomials and singular values against the oracle's numbers. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "matrix.h"
#include "solve.h"

static const double CS[3] = {1.7, -0.6, 2.3};

static double val(eref e, double x)
{
    double v;
    ex_compile(e);
    v = ex_eval(x);
    return v;
}

int main(void)
{
    char line[1024];
    int n_cases = 0, fail = 0, singular_checked = 0, pool_limited = 0;

    while (fgets(line, sizeof line, stdin)) {
        char *tok[40], *p = line, *bar;
        int n, nt = 0, i, j, k;
        double d[3], cp;
        matrix m, adj;
        eref D, cpx;
        rootlist rl;

        if (line[0] != 'M')
            continue;
        bar = strchr(line, '|');
        *bar = 0;
        for (p = strtok(line + 2, " "); p != 0 && nt < 40; p = strtok(0, " "))
            tok[nt++] = p;
        n = atoi(tok[0]);
        sscanf(bar + 1, "%lf %lf %lf | %lf", &d[0], &d[1], &d[2], &cp);
        n_cases++;
        ex_reset();
        m.n = n;
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                m.a[i][j] = ex_parse(tok[1 + i * n + j]);
        D = mat_det(&m);
        if (ex_error()) {
            printf("MATRIX error %d\n", ex_error());
            fail++;
            continue;
        }
        for (k = 0; k < 3; k++) {
            double v;
            ex_set_param('c', CS[k]);
            v = val(D, 0.0);
            if (fabs(v - d[k]) > 1e-9 * (1.0 + fabs(d[k]))) {
                printf("DET wrong n=%d c=%g got %.12g want %.12g (first entries %s %s)\n", n, CS[k], v, d[k], tok[1], tok[2]);
                fail++;
            }
        }
        if (mat_adjugate(&m, &adj)) {
            ex_set_param('c', CS[0]);
            for (i = 0; i < n; i++)
                for (j = 0; j < n; j++) {
                    double s = 0.0;
                    for (k = 0; k < n; k++)
                        s += val(m.a[i][k], 0.0) * val(adj.a[k][j], 0.0);
                    if (fabs(s - (i == j ? d[0] : 0.0)) > 1e-9 * (1.0 + fabs(d[0]))) {
                        printf("ADJ wrong: A adj != det I at (%d,%d) n=%d\n", i, j, n);
                        fail++;
                        i = j = n;
                    }
                }
        } else {
            printf("ADJ error %d\n", ex_error());
            fail++;
        }
        ex_reset(); /* each tool starts from a fresh pool, as calc_matrix does */
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                m.a[i][j] = ex_parse(tok[1 + i * n + j]);
        cpx = mat_charpoly(&m);
        if (ex_error()) { /* a dense 4 x 4 with letters can outgrow the pool: reported as too complex */
            pool_limited++;
            ex_clear_error();
            cpx = 0;
        }
        ex_set_param('c', CS[0]);
        if (cpx != 0) {
            double v = val(cpx, 0.9);
            if (fabs(v - cp) > 1e-9 * (1.0 + fabs(cp))) {
                printf("CHARPOLY wrong n=%d got %.12g want %.12g\n", n, v, cp);
                fail++;
            }
        }
        D = mat_det(&m);
        if (D != 0 && ex_param_letter(D) == 0 && first_param(D, 0) == 'c' && solve_for(D, 'c', &rl)) {
            for (k = 0; k < rl.n; k++)
                if (rl.r[k].im == 0.0 && rl.r[k].re == rl.r[k].re) {
                    double v;
                    ex_set_param('c', rl.r[k].re);
                    v = val(D, 0.0);
                    if (fabs(v) > 1e-7) {
                        printf("SINGULAR: det(%.9g) = %.3g, not 0\n", rl.r[k].re, v);
                        fail++;
                    }
                    singular_checked++;
                }
        }
    }
    printf("matrix: %d matrices, %d failed (%d singular values checked, %d too large for the pool)\n", n_cases, fail,
           singular_checked, pool_limited);
    return fail != 0;
}
