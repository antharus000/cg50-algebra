/*
 * solve.c against itself and brute force. R lines: every root found must satisfy the polynomial and
 * their number must equal the degree. C lines "C poly type value letter": the condition on the unknown must
 * have real solutions whose polynomial really has the relation (checked with independent numeric roots).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "solve.h"

typedef struct { double re, im; } cx;

static cx cmul(cx a, cx b) { cx r = {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; return r; }
static double cabs_(cx a) { return sqrt(a.re * a.re + a.im * a.im); }
static cx csub(cx a, cx b) { cx r = {a.re - b.re, a.im - b.im}; return r; }
static cx cadd(cx a, cx b) { cx r = {a.re + b.re, a.im + b.im}; return r; }

static int near(cx a, cx b, double tol) { return cabs_(csub(a, b)) <= tol * (1.0 + cabs_(b)); }

static int check_roots(const char *text, int *nfail)
{
    eref p;
    rootlist rl;
    spoly sp;
    poly q;
    int i, count = 0, k;
    static const double kv[2] = {1.7, 2.3};
    int symbolic = strchr(text, 'k') != 0, trial;

    ex_reset();
    p = ex_parse(text);
    if (ex_error() || !solve_roots(p, &rl)) {
        printf("ROOTS fail: %s (err %d)\n", text, ex_error());
        (*nfail)++;
        return 0;
    }
    if (!sp_from_expr(p, &sp)) {
        printf("ROOTS not polynomial %s\n", text);
        (*nfail)++;
        return 0;
    }
    for (i = 0; i < rl.n; i++)
        count += rl.r[i].mult;
    if (!rl.symbolic && sp_numeric(&sp, &q)) {
        int need = sp.deg;
        if (count != need) {
            printf("ROOTS count %d != degree %d: %s\n", count, need, text);
            (*nfail)++;
        }
        for (i = 0; i < rl.n; i++) {
            cx z = {rl.r[i].re, rl.r[i].im}, acc = {0, 0};
            double scale = 0.0;
            for (k = q.deg; k >= 0; k--) {
                cx c = {(double)q.p[k] / (double)q.q[k], 0};
                acc = cadd(cmul(acc, z), c);
                scale += fabs(c.re) * pow(cabs_(z), k);
            }
            if (cabs_(acc) > 1e-8 * (1.0 + scale)) {
                printf("ROOTS residual %.3g at %.9g%+.9gi for %s\n", cabs_(acc), z.re, z.im, text);
                (*nfail)++;
            }
            if (rl.r[i].re_e >= 0) {
                double v;
                if (!ex_const_value(rl.r[i].re_e, &v) || fabs(v - z.re) > 1e-9 * (1.0 + fabs(v))) {
                    printf("ROOTS exact/numeric mismatch for %s\n", text);
                    (*nfail)++;
                }
            }
        }
    } else if (symbolic) {
        for (trial = 0; trial < 2; trial++) {
            ex_set_param('k', kv[trial]);
            for (i = 0; i < rl.n; i++) {
                double v, r;
                if (!ex_const_value(rl.r[i].re_e, &v))
                    continue; /* complex for this k */
                ex_compile(p);
                r = ex_eval(v);
                if (fabs(r) > 1e-8 * (1.0 + fabs(v) * fabs(v) + fabs(v))) {
                    printf("ROOTS symbolic residual %.3g at k=%g x=%g for %s\n", r, kv[trial], v, text);
                    (*nfail)++;
                }
            }
        }
    }
    return 1;
}

/* numeric roots of the polynomial text with k = kval */
static int numeric_roots(const char *text, double kval, cx *z)
{
    eref p;
    spoly sp;
    double co[POLYN], re[POLYN], im[POLYN];
    int k, i;
    ex_reset();
    p = ex_parse(text);
    if (!sp_from_expr(p, &sp))
        return -1;
    for (k = 0; k <= sp.deg; k++) {
        double v = 0.0;
        if (sp.c[k] != 0) {
            ex_set_param('k', kval);
            if (!ex_const_value(sp.c[k], &v))
                return -1;
        }
        co[k] = v;
    }
    if (co[sp.deg] == 0.0)
        return -1;
    roots_numeric(co, sp.deg, re, im);
    for (i = 0; i < sp.deg; i++) {
        z[i].re = re[i];
        z[i].im = im[i];
    }
    return sp.deg;
}

static int relation_holds(int type, const cx *z, int n, double val, double tol)
{
    int i, j, k;
    cx v = {val, 0}, s = {0, 0}, pr = {1, 0};
    for (i = 0; i < n; i++) {
        s = cadd(s, z[i]);
        pr = cmul(pr, z[i]);
    }
    switch (type) {
    case 1:
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                if (i != j && near(z[i], cmul(v, z[j]), tol))
                    return 1;
        return 0;
    case 2:
        for (i = 0; i < n; i++)
            for (j = i + 1; j < n; j++)
                if (near(cadd(z[i], z[j]), v, tol))
                    return 1;
        return 0;
    case 3:
        for (i = 0; i < n; i++)
            for (j = i + 1; j < n; j++)
                if (near(cmul(z[i], z[j]), v, tol))
                    return 1;
        return 0;
    case 4:
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                if (i != j && near(csub(z[i], z[j]), v, tol))
                    return 1;
        return 0;
    case 5: {
        cx t = {0, 0};
        for (i = 0; i < n; i++)
            t = cadd(t, cmul(z[i], z[i]));
        return near(t, v, tol);
    }
    case 6:
        for (i = 0; i < n; i++)
            for (j = i + 1; j < n; j++)
                if (near(z[i], z[j], 1e-4))
                    return 1;
        return 0;
    case 9:
        return near(s, v, tol);
    case 10:
        return near(pr, v, tol);
    case 11:
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++)
                for (k = 0; k < 3; k++)
                    if (i != j && j != k && i != k && near(cadd(z[i], z[k]), cmul((cx){2, 0}, z[j]), tol))
                        return 1;
        return 0;
    case 12:
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++)
                for (k = 0; k < 3; k++)
                    if (i != j && j != k && i != k && near(cmul(z[i], z[k]), cmul(z[j], z[j]), tol))
                        return 1;
        return 0;
    case 13:
        for (i = 0; i < 3; i++) {
            cx o = {0, 0};
            for (j = 0; j < 3; j++)
                if (j != i)
                    o = cadd(o, z[j]);
            if (near(z[i], o, tol))
                return 1;
        }
        return 0;
    default:
        return 1;
    }
}

static void check_condition(const char *text, int type, const char *valtext, int letter, int *nfail, int *nsol)
{
    eref p, value, cond;
    rootlist rl;
    const char *why = "";
    int i;
    double val = 0.0;

    ex_reset();
    p = ex_parse(text);
    value = ex_parse(valtext);
    if (ex_error() || !rel_condition(p, type, value, &cond, &why)) {
        printf("COND fail %s type %d: %s (err %d)\n", text, type, why, ex_error());
        (*nfail)++;
        return;
    }
    ex_const_value(value, &val);
    if (cond == 0) { /* identically true: every value of the unknown works */
        (*nsol)++;
        return;
    }
    if (!solve_for(cond, letter, &rl)) {
        /* no real solution is a legitimate answer only if the condition is a nonzero constant */
        printf("COND no solutions for %s type %d (err %d)\n", text, type, ex_error());
        (*nfail)++;
        return;
    }
    for (i = 0; i < rl.n; i++) {
        cx z[POLYN];
        int n;
        double kval = rl.r[i].re;
        if (rl.r[i].im != 0.0 || kval != kval)
            continue;
        n = numeric_roots(text, kval, z);
        if (n < 0 || !relation_holds(type, z, n, val, 1e-5)) {
            printf("COND relation fails: %s type %d value %s at k=%.9g\n", text, type, valtext, kval);
            (*nfail)++;
        } else {
            (*nsol)++;
        }
    }
}

int main(void)
{
    char line[256], poly_text[128], valtext[64];
    int nfail = 0, n = 0, nsol = 0;

    while (fgets(line, sizeof line, stdin)) {
        size_t len = strlen(line);
        while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r'))
            line[--len] = 0;
        if (len < 3)
            continue;
        n++;
        if (line[0] == 'R') {
            check_roots(line + 2, &nfail);
        } else if (line[0] == 'C') {
            int type;
            char letter;
            if (sscanf(line + 2, "%127s %d %63s %c", poly_text, &type, valtext, &letter) == 4)
                check_condition(poly_text, type, valtext, letter, &nfail, &nsol);
        }
    }
    printf("solve: %d cases, %d failed (%d condition solutions verified)\n", n, nfail, nsol);
    return nfail != 0;
}
