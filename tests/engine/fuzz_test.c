/* Random and hostile inputs through every operation: nothing may trap (UBSan is on) or hang. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "calc.h"

static unsigned long long g_state = 88172645463325252ULL;

static unsigned rnd(void)
{
    g_state ^= g_state << 13;
    g_state ^= g_state >> 7;
    g_state ^= g_state << 17;
    return (unsigned)(g_state >> 20);
}

static const char *const PIECES[] = {"x", "x", "x", "2", "3", "10", "0", "1", "1/2", "0.5", "pi", "e", "+", "-", "*", "/", "^", "^", "(",
                                     ")", "(", ")", "sin(", "cos(", "tan(", "ln(", "exp(", "sqrt(", "abs(", "asin(", "atan(",
                                     "log(", "sinh(", "x^2", "x^3", "1/x", "e^x", "e^(", "123456789", "0.000001", " ", "x^x",
                                     "99999999", "2^(", "(x+1)", "(x-1)", "x^(1/2)", "sin(x)", "cos(x)", "ln(x)"};
#define NPIECES ((int)(sizeof PIECES / sizeof PIECES[0]))

int main(int argc, char **argv)
{
    int trace = argc > 1 && argv[1][0] == 't';
    int iters = argc > 2 ? atoi(argv[2]) : 2500;
    static calc_result r;
    char expr[96], a[24], b[24];
    int i, op, total = 0, ok = 0;

    for (i = 0; i < iters; i++) {
        int n = (int)(rnd() % 9) + 1, k;
        expr[0] = 0;
        for (k = 0; k < n; k++) {
            const char *p = PIECES[rnd() % NPIECES];
            if (strlen(expr) + strlen(p) < sizeof expr - 1)
                strcat(expr, p);
        }
        strcpy(a, (rnd() & 1) ? "0" : ((rnd() & 1) ? "1" : "-2"));
        strcpy(b, (rnd() & 1) ? "2" : ((rnd() & 1) ? "pi" : "5"));
        for (op = 0; op < OP_COUNT; op++) {
            if (op == OP_EXACT && (rnd() % 3) != 0)
                continue;
            if (trace) {
                printf("op %d expr '%s' a %s b %s\n", op, op == OP_EXACT ? "1.2345678" : expr, a, b);
                fflush(stdout);
            }
            calc_run(op, op == OP_EXACT ? "1.2345678" : expr, (rnd() & 1) ? "x^2" : "", a, b, (int)(rnd() % 6), &r);
            total++;
            if (r.ok)
                ok++;
        }
        {
            /* a random matrix with letters, through every matrix tool */
            const char *cells[16];
            static char store[16][12];
            static const char *const ENT[] = {"0", "1", "2", "-3", "c", "2c", "c+1", "c^2", "x", "k", "3-c", "1/2", "pi", "0.5", "(c-1)(c+1)"};
            int mn = (int)(rnd() % 3) + 2, e;
            for (e = 0; e < mn * mn; e++) {
                strcpy(store[e], ENT[rnd() % (sizeof ENT / sizeof ENT[0])]);
                cells[e] = store[e];
            }
            for (op = OP_MDET; op <= OP_MEIG; op++) {
                calc_matrix(op, mn, cells, (rnd() & 1) ? "c" : "", &r);
                total++;
                if (r.ok)
                    ok++;
            }
        }
    }
    printf("fuzz: %d runs, %d produced a result, no trap\n", total, ok);
    return 0;
}
