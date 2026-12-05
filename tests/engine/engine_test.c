/* Reads gen_cases.py output on stdin, checks ident and mx_ln/mx_exp, prints a summary. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ident.h"
#include "mathx.h"

static int rel_ok(double got, double want, double tol)
{
    double d = fabs(got - want);
    return d <= tol * fabs(want) || d <= 1e-300;
}

int main(void)
{
    char line[256];
    int ncase = 0, fail = 0, ident_n = 0, ident_exact = 0, ident_alt = 0, neg_n = 0, neg_hit = 0;

    while (fgets(line, sizeof line, stdin)) {
        if (line[0] == 'I') {
            int digits, kind, p, q, n, r, cost;
            double v;
            ident got;
            sscanf(line + 2, "%d %lf %d %d %d %d %d %d", &digits, &v, &kind, &p, &q, &n, &r, &cost);
            ncase++;
            ident_n++;
            if (!ident_find(v, digits, &got)) {
                fail++;
                printf("MISS  %s", line);
                continue;
            }
            if (got.kind == kind && got.p == p && got.q == q && got.n == n && got.r == r) {
                ident_exact++;
            } else if (got.cost <= cost && rel_ok(ident_value(&got), v, 6e-10)) {
                ident_alt++;
            } else {
                char a[64];
                ident_ascii(&got, a, sizeof a);
                fail++;
                printf("WRONG %s      got kind %d '%s' cost %d (want cost %d)\n", line, got.kind, a, got.cost, cost);
            }
        } else if (line[0] == 'N') {
            int digits;
            double v;
            ident got;
            sscanf(line + 2, "%d %lf", &digits, &v);
            neg_n++;
            if (ident_find(v, digits, &got))
                neg_hit++;
        } else if (line[0] == 'M') {
            double x, ln_want, ex_want;
            char a[64], b[64];
            sscanf(line + 2, "%lf %63s %63s", &x, a, b);
            ncase++;
            if (strcmp(a, "nan") == 0) {
                if (mx_ln(x) == mx_ln(x)) {
                    fail++;
                    printf("LN NaN expected for %.17g\n", x);
                }
            } else {
                ln_want = atof(a);
                if (!rel_ok(mx_ln(x), ln_want, 2e-15) && fabs(mx_ln(x) - ln_want) > 4e-16) {
                    fail++;
                    printf("LN %.17g got %.17g want %.17g\n", x, mx_ln(x), ln_want);
                }
            }
            ex_want = atof(b);
            if (ex_want >= 0.0 && x < 700.0 && x > -700.0 && !rel_ok(mx_exp(x), ex_want, 4e-15)) {
                fail++;
                printf("EXP %.17g got %.17g want %.17g\n", x, mx_exp(x), ex_want);
            }
        }
    }
    if (neg_n > 0 && neg_hit * 50 > neg_n) {
        fail++;
        printf("FALSE POSITIVES %d of %d random decimals\n", neg_hit, neg_n);
    }
    printf("engine: %d cases, %d failed (ident %d: %d exact, %d equal-or-simpler; random hits %d/%d)\n", ncase, fail,
           ident_n, ident_exact, ident_alt, neg_hit, neg_n);
    return fail != 0;
}
