/* Regression: each calc_cases.txt line "op|expr|expr2|a|b|n|expected" must have its expected text in some output line. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "calc.h"

static void ascii(const char *s, char *out)
{
    for (; *s; s++) {
        unsigned char c = (unsigned char)*s;
        if (c == 0x80) { strcpy(out, "sqrt"); out += 4; }
        else if (c == 0x81) *out++ = '*';
        else if (c == 0x82) { strcpy(out, "pi"); out += 2; }
        else if (c == 0x8D) { strcpy(out, "^2"); out += 2; }
        else *out++ = (char)c;
    }
    *out = 0;
}

int main(void)
{
    static calc_result r;
    char line[512], text[CALC_LEN * 2], *f[7];
    int n = 0, fail = 0;
    while (fgets(line, sizeof line, stdin)) {
        int i, nf = 0, found = 0;
        char *p = line;
        size_t len = strlen(line);
        while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) line[--len] = 0;
        if (len == 0) continue;
        f[nf++] = p;
        for (; *p && nf < 7; p++) if (*p == '|') { *p = 0; f[nf++] = p + 1; }
        while (nf < 7) f[nf++] = p;
        if (calc_is_matrix(f[0][0] - 'A')) {
            /* matrix line: op|cells separated by ;|n|unknown||| expected */
            const char *cells[16];
            int nc = 0;
            char *q = f[1];
            cells[nc++] = q;
            for (; *q && nc < 16; q++) if (*q == ';') { *q = 0; cells[nc++] = q + 1; }
            calc_matrix(f[0][0] - 'A', atoi(f[2]), cells, f[3], &r);
        } else {
            calc_run(f[0][0] - 'A', f[1], f[2], f[3], f[4], atoi(f[5]), &r);
        }
        n++;
        for (i = 0; i < r.nlines && !found; i++) {
            ascii(r.line[i], text);
            if (strstr(text, f[6]) != 0) found = 1;
        }
        if (!found) {
            fail++;
            printf("CALC %s | %s | %s..%s: expected '%s', got:\n", calc_op_name(f[0][0] - 'A'), f[1], f[3], f[4], f[6]);
            for (i = 0; i < r.nlines; i++) { ascii(r.line[i], text); printf("     %s\n", text); }
        }
    }
    printf("calc: %d cases, %d failed\n", n, fail);
    return fail != 0;
}
