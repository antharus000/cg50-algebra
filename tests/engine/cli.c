/* Manual probe: each stdin line is "<op> <expression>" with op one of p (print), d (diff), e (expand). */
#include <stdio.h>
#include <string.h>
#include "expr.h"

int main(void)
{
    char line[512], out[1024];
    while (fgets(line, sizeof line, stdin)) {
        eref f, r;
        size_t n = strlen(line);
        while (n > 0 && (line[n - 1] == '\n' || line[n - 1] == '\r'))
            line[--n] = '\0';
        if (n < 3)
            continue;
        ex_reset();
        f = ex_parse(line + 2);
        r = f;
        if (!ex_error()) {
            if (line[0] == 'd')
                r = ex_diff(f);
            else if (line[0] == 'e')
                r = ex_expand(f);
        }
        if (ex_error()) {
            printf("%s\n   error %d\n", line, ex_error());
            continue;
        }
        ex_print(r, out, sizeof out, 0);
        printf("%s\n   = %s\n", line, out);
    }
    return 0;
}
