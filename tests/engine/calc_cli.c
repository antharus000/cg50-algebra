/* Probe for calc.c: each stdin line is "op|expr|expr2|a|b|n" (op is the OP_ number). */
#include <stdio.h>
#include <string.h>
#include "calc.h"

static void show(const char *s)
{
    for (; *s; s++) {
        unsigned char c = (unsigned char)*s;
        if (c == 0x80) fputs("sqrt", stdout);
        else if (c == 0x81) fputs("*", stdout);
        else if (c == 0x82) fputs("pi", stdout);
        else if (c == 0x8D) fputs("^2", stdout);
        else putchar(c);
    }
}

int main(int argc, char **argv)
{
    static calc_result r;
    char line[512], *f[6];
    int verbose = argc > 1 && argv[1][0] == 'v';
    while (fgets(line, sizeof line, stdin)) {
        int i, nf = 0;
        char *p = line;
        size_t n = strlen(line);
        while (n > 0 && (line[n - 1] == '\n' || line[n - 1] == '\r')) line[--n] = 0;
        if (n == 0) continue;
        f[nf++] = p;
        for (; *p && nf < 6; p++) if (*p == '|') { *p = 0; f[nf++] = p + 1; }
        while (nf < 6) f[nf++] = p;
        calc_run(f[0][0] - 'A', f[1], f[2], f[3], f[4], f[5][0] ? f[5][0] - '0' : 0, &r);
        printf("[%s] %s%s%s\n", calc_op_name(f[0][0] - 'A'), f[1], f[3][0] ? " @ " : "", f[3]);
        for (i = 0; i < r.nlines; i++) { fputs("   ", stdout); show(r.line[i]); putchar('\n'); }
        if (verbose) for (i = 0; i < r.nsteps; i++) { fputs("   . ", stdout); show(r.step[i]); putchar('\n'); }
    }
    return 0;
}
