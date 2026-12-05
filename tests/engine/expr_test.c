/*
 * Reads gen_expr.py and gen_integ.py output on stdin.
 *   T lines: parse, eval, diff, expand, print and re-parse against Python's values.
 *   I lines: the antiderivative must differentiate back to the integrand.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "expr.h"

static int close_to(double got, double want, double tol)
{
    double d = fabs(got - want);
    return d <= tol * (1.0 + fabs(want));
}

static int n_int = 0, f_int = 0;

static void integ_case(char *line, int verbose)
{
    char expr[1024], pbuf[2048];
    char *q = line + 2, *sp = strchr(q, ' ');
    size_t len = (size_t)(sp - q);
    int ni, k, bad = 0;
    double ix[8], ifv[8];
    eref f, F, dF;

    memcpy(expr, q, len);
    expr[len] = 0;
    ni = (int)strtol(sp + 1, &q, 10);
    for (k = 0; k < ni; k++) {
        ix[k] = strtod(q, &q);
        ifv[k] = strtod(q, &q);
    }
    n_int++;
    ex_reset();
    f = ex_parse(expr);
    F = ex_integrate(f);
    if (ex_error()) {
        printf("INTEG fails (err %d): %s\n", ex_error(), expr);
        f_int++;
        return;
    }
    ex_print(F, pbuf, sizeof pbuf, 0);
    dF = ex_diff(F);
    ex_compile(dF);
    for (k = 0; k < ni && !bad; k++) {
        double v = ex_eval(ix[k]);
        if (!close_to(v, ifv[k], 1e-7)) {
            printf("INTEG wrong: %s at %g: dF/dx = %.12g want %.12g\n   F = %s\n", expr, ix[k], v, ifv[k], pbuf);
            bad = 1;
        }
    }
    f_int += bad;
    if (verbose)
        printf("%s\n   = %s\n", expr, pbuf);
}

static int n_alg = 0, f_alg = 0;

/* A <op> <expr> <n> (x f)*n: the tool's result must equal the expression numerically. */
static void alg_case(char *line, int verbose)
{
    char op[16], expr[512], pbuf[2048];
    char *q = line + 2, *sp = strchr(q, ' ');
    int ni, k, bad = 0;
    double ix[8], ifv[8];
    eref f, r;

    memcpy(op, q, (size_t)(sp - q));
    op[sp - q] = 0;
    q = sp + 1;
    sp = strchr(q, ' ');
    memcpy(expr, q, (size_t)(sp - q));
    expr[sp - q] = 0;
    ni = (int)strtol(sp + 1, &q, 10);
    for (k = 0; k < ni; k++) {
        ix[k] = strtod(q, &q);
        ifv[k] = strtod(q, &q);
    }
    n_alg++;
    ex_reset();
    f = ex_parse(expr);
    if (strcmp(op, "factor") == 0)
        r = ex_factor(f);
    else if (strcmp(op, "simplify") == 0)
        r = ex_simplify(f);
    else if (strcmp(op, "pfrac") == 0)
        r = ex_pfrac(f);
    else if (strcmp(op, "together") == 0)
        r = ex_together(f);
    else
        r = ex_expand(f);
    if (ex_error()) {
        printf("ALG %s fails (err %d): %s\n", op, ex_error(), expr);
        f_alg++;
        return;
    }
    ex_print(r, pbuf, sizeof pbuf, 0);
    ex_compile(r);
    for (k = 0; k < ni && !bad; k++) {
        double v = ex_eval(ix[k]);
        if (!close_to(v, ifv[k], 1e-8)) {
            printf("ALG %s wrong: %s at %g: got %.12g want %.12g\n   -> %s\n", op, expr, ix[k], v, ifv[k], pbuf);
            bad = 1;
        }
    }
    f_alg += bad;
    if (verbose)
        printf("%s %s\n   -> %s\n", op, expr, pbuf);
}

int main(int argc, char **argv)
{
    char line[2048], expr[1024], pbuf[2048];
    int n = 0, fail = 0, verbose = argc > 1 && argv[1][0] == 'v';

    while (fgets(line, sizeof line, stdin)) {
        int npts, k;
        double xs[8], fs[8], ds[8];
        char *p;
        eref f, df, ex, f2;

        if (line[0] == 'I') {
            integ_case(line, verbose);
            continue;
        }
        if (line[0] == 'A') {
            alg_case(line, verbose);
            continue;
        }
        if (line[0] != 'T')
            continue;
        p = line + 2;
        {
            char *sp = strchr(p, ' ');
            size_t len = (size_t)(sp - p);
            memcpy(expr, p, len);
            expr[len] = 0;
            p = sp + 1;
        }
        npts = (int)strtol(p, &p, 10);
        for (k = 0; k < npts; k++) {
            xs[k] = strtod(p, &p);
            fs[k] = strtod(p, &p);
            ds[k] = strtod(p, &p);
        }
        n++;
        ex_reset();
        ex_set_param('k', 1.3);
        f = ex_parse(expr);
        if (ex_error()) {
            printf("PARSE %s (err %d)\n", expr, ex_error());
            fail++;
            continue;
        }
        ex_print(f, pbuf, sizeof pbuf, 0);
        /* Printed text must parse back to the identical canonical node. */
        f2 = ex_parse(pbuf);
        if (ex_error() || f2 != f) {
            printf("ROUNDTRIP %s\n   printed %s (err %d)\n", expr, pbuf, ex_error());
            fail++;
            continue;
        }
        ex_compile(f);
        for (k = 0; k < npts; k++) {
            double v = ex_eval(xs[k]);
            if (!close_to(v, fs[k], 1e-9)) {
                printf("EVAL %s at %g: got %.12g want %.12g (printed %s)\n", expr, xs[k], v, fs[k], pbuf);
                fail++;
                break;
            }
        }
        df = ex_diff(f);
        if (ex_error()) {
            if (ex_error() != ERR_POOL && ex_error() != ERR_OVF) {
                printf("DIFF error %d on %s\n", ex_error(), expr);
                fail++;
            }
            continue;
        }
        ex_compile(df);
        for (k = 0; k < npts; k++) {
            double v = ex_eval(xs[k]);
            if (!close_to(v, ds[k], 1e-6)) {
                ex_print(df, pbuf, sizeof pbuf, 0);
                printf("DIFF %s at %g: got %.12g want %.12g\n   d = %s\n", expr, xs[k], v, ds[k], pbuf);
                fail++;
                break;
            }
        }
        ex = ex_expand(f);
        if (!ex_error()) {
            ex_compile(ex);
            for (k = 0; k < npts; k++) {
                double v = ex_eval(xs[k]);
                if (!close_to(v, fs[k], 1e-9)) {
                    ex_print(ex, pbuf, sizeof pbuf, 0);
                    printf("EXPAND %s at %g: got %.12g want %.12g\n   expanded = %s\n", expr, xs[k], v, fs[k], pbuf);
                    fail++;
                    break;
                }
            }
        }
        if (verbose) {
            ex_print(f, pbuf, sizeof pbuf, 0);
            printf("%s\n   -> %s\n", expr, pbuf);
            ex_print(df, pbuf, sizeof pbuf, 0);
            printf("   d/dx = %s\n", pbuf);
        }
    }
    printf("expr: %d expressions, %d failed; integrals: %d, %d failed; algebra: %d, %d failed\n", n, fail, n_int,
           f_int, n_alg, f_alg);
    return fail != 0 || f_int != 0 || f_alg != 0;
}
