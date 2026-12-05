/*
 * parse: infix text to an expression, by shunting-yard with explicit stacks (no recursion).
 * Reads: numbers, x, pi (or byte 0x82), e, + - * / ^ (and 0x81, 0x8B for *), 0x8D for ^2,
 * parentheses (unclosed ones are closed at the end), implicit multiplication, and the functions
 * sin cos tan asin acos atan sinh cosh tanh ln log (base 10) sqrt (or byte 0x80) abs exp.
 */
#include "expr.h"

#define STK 48

typedef struct {
    char op; /* + - * / ^ N(negate) ( F(function) */
    int fn;  /* F: function id, or -1 sqrt, -2 log10 */
    int pw;  /* F: sin^2(x) style power, 0 for none */
} opent;

static const struct {
    const char *name;
    int fn;
} FUNCS[] = {{"asin", F_ASIN}, {"acos", F_ACOS}, {"atan", F_ATAN}, {"sinh", F_SINH}, {"cosh", F_COSH},
             {"tanh", F_TANH}, {"sqrt", -1},     {"sin", F_SIN},   {"cos", F_COS},   {"tan", F_TAN},
             {"abs", F_ABS},   {"exp", F_EXP},   {"log", -2},      {"ln", F_LN}};
#define NFUNCS (int)(sizeof FUNCS / sizeof FUNCS[0])

static int prec(char op)
{
    switch (op) {
    case '+':
    case '-':
        return 1;
    case '*':
    case '/':
        return 2;
    case 'N':
        return 3;
    case '^':
        return 4;
    default:
        return 0;
    }
}

static int starts_with(const char *s, const char *name)
{
    while (*name != '\0') {
        if (*s != *name)
            return 0;
        s++;
        name++;
    }
    return 1;
}

static int apply_top(eref *vals, int *nv, opent *ops, int *no)
{
    opent o = ops[--*no];
    if (o.op == 'N' || o.op == 'F') {
        eref a;
        if (*nv < 1) {
            ex_set_error(ERR_SYNTAX);
            return 0;
        }
        a = vals[*nv - 1];
        if (o.op == 'N')
            a = ex_neg(a);
        else if (o.fn == -1)
            a = ex_sqrt(a);
        else if (o.fn == -2)
            a = ex_div(ex_fn(F_LN, a), ex_fn(F_LN, ex_int(10)));
        else
            a = ex_fn(o.fn, a);
        if (o.op == 'F' && o.pw > 1)
            a = ex_pow(a, ex_int(o.pw));
        vals[*nv - 1] = a;
        return 1;
    }
    if (o.op == '(' || *nv < 2) {
        ex_set_error(ERR_SYNTAX);
        return 0;
    }
    {
        eref b = vals[--*nv], a = vals[*nv - 1];
        switch (o.op) {
        case '+':
            a = ex_add(a, b);
            break;
        case '-':
            a = ex_sub(a, b);
            break;
        case '*':
            a = ex_mul(a, b);
            break;
        case '/':
            a = ex_div(a, b);
            break;
        default:
            a = ex_pow(a, b);
            break;
        }
        vals[*nv - 1] = a;
    }
    return 1;
}

eref ex_parse(const char *s)
{
    eref vals[STK];
    opent ops[STK];
    int nv = 0, no = 0, prev_value = 0, ok = 1, i;

#define PUSHV(v)                                                                                                       \
    do {                                                                                                               \
        if (nv >= STK) {                                                                                               \
            ex_set_error(ERR_UNSUP);                                                                                   \
            return 0;                                                                                                  \
        }                                                                                                              \
        vals[nv++] = (v);                                                                                              \
    } while (0)
#define PUSHO(c, f)                                                                                                    \
    do {                                                                                                               \
        if (no >= STK) {                                                                                               \
            ex_set_error(ERR_UNSUP);                                                                                   \
            return 0;                                                                                                  \
        }                                                                                                              \
        ops[no].op = (c);                                                                                              \
        ops[no].fn = (f);                                                                                              \
        no++;                                                                                                          \
    } while (0)

    if (s == 0) {
        ex_set_error(ERR_SYNTAX);
        return 0;
    }
    for (i = 0; s[i] != '\0' && ok;) {
        unsigned char c = (unsigned char)s[i];

        if (c == ' ') {
            i++;
            continue;
        }
        /* Apply operators of higher or equal precedence before a binary operator. */
#define BINARY(o)                                                                                                      \
    do {                                                                                                               \
        char op_ = (o);                                                                                                \
        while (no > 0 && ops[no - 1].op != '(' && ops[no - 1].op != 'F' &&                                             \
               (prec(ops[no - 1].op) > prec(op_) || (prec(ops[no - 1].op) == prec(op_) && op_ != '^'))) {              \
            if (!apply_top(vals, &nv, ops, &no))                                                                       \
                return 0;                                                                                              \
        }                                                                                                              \
        PUSHO(op_, 0);                                                                                                 \
    } while (0)

        if ((c >= '0' && c <= '9') || c == '.') {
            int32_t p = 0, q = 1;
            int digits = 0, seen_dot = 0;
            if (prev_value)
                BINARY('*');
            while ((s[i] >= '0' && s[i] <= '9') || s[i] == '.') {
                if (s[i] == '.') {
                    if (seen_dot) {
                        ex_set_error(ERR_SYNTAX);
                        return 0;
                    }
                    seen_dot = 1;
                } else {
                    if (digits >= 9) {
                        ex_set_error(ERR_OVF);
                        return 0;
                    }
                    p = p * 10 + (s[i] - '0');
                    if (seen_dot)
                        q *= 10;
                    digits++;
                }
                i++;
            }
            if (digits == 0) {
                ex_set_error(ERR_SYNTAX);
                return 0;
            }
            PUSHV(ex_num(p, q));
            prev_value = 1;
            continue;
        }
        if (c == 'x' || c == 'X') {
            if (prev_value)
                BINARY('*');
            PUSHV(ex_x());
            prev_value = 1;
            i++;
            continue;
        }
        if (c == 0x82 || (c == 'p' && s[i + 1] == 'i')) {
            if (prev_value)
                BINARY('*');
            PUSHV(ex_pi());
            prev_value = 1;
            i += c == 0x82 ? 1 : 2;
            continue;
        }
        if (c == 0x80 || c == 'a' || c == 'c' || c == 'e' || c == 'l' || c == 's' || c == 't') {
            int f = -1, len = 1, pw = 0;
            if (c != 0x80) {
                int found;
                for (found = 0; found < NFUNCS; found++)
                    if (starts_with(s + i, FUNCS[found].name))
                        break;
                if (found == NFUNCS) {
                    if (prev_value)
                        BINARY('*');
                    PUSHV(c == 'e' ? ex_e() : ex_param((int)c));
                    prev_value = 1;
                    i++;
                    continue;
                }
                f = FUNCS[found].fn;
                len = 0;
                while (FUNCS[found].name[len] != 0)
                    len++;
            }
            if (prev_value)
                BINARY('*');
            i += len;
            while (s[i] == ' ')
                i++;
            if (s[i] == '^') {
                i++;
                while (s[i] >= '0' && s[i] <= '9' && pw < 100)
                    pw = pw * 10 + (s[i++] - '0');
            }
            if (s[i] != '(') {
                ex_set_error(ERR_SYNTAX);
                return 0;
            }
            PUSHO('F', f);
            ops[no - 1].pw = pw;
            PUSHO('(', 0);
            i++;
            prev_value = 0;
            continue;
        }
        if ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z')) {
            /* any other letter is a parameter, written in lower case */
            if (prev_value)
                BINARY('*');
            PUSHV(ex_param(c >= 'A' && c <= 'Z' ? (int)c + 32 : (int)c));
            prev_value = 1;
            i++;
            continue;
        }
        switch (c) {
        case '(':
            if (prev_value)
                BINARY('*');
            PUSHO('(', 0);
            prev_value = 0;
            break;
        case ')': {
            while (no > 0 && ops[no - 1].op != '(') {
                if (!apply_top(vals, &nv, ops, &no))
                    return 0;
            }
            if (no == 0) {
                ex_set_error(ERR_SYNTAX);
                return 0;
            }
            no--; /* the '(' */
            if (no > 0 && ops[no - 1].op == 'F') {
                if (!apply_top(vals, &nv, ops, &no))
                    return 0;
            }
            prev_value = 1;
            break;
        }
        case '+':
        case '-':
            if (prev_value) {
                BINARY((char)c);
                prev_value = 0;
            } else if (c == '-') {
                PUSHO('N', 0);
            } /* a unary plus does nothing */
            break;
        case '*':
        case 0x81:
        case 0x8B:
        case '/':
        case '^':
            if (!prev_value) {
                ex_set_error(ERR_SYNTAX);
                return 0;
            }
            BINARY(c == '/' ? '/' : (c == '^' ? '^' : '*'));
            prev_value = 0;
            break;
        case 0x8D: /* squared */
            if (!prev_value || nv == 0) {
                ex_set_error(ERR_SYNTAX);
                return 0;
            }
            vals[nv - 1] = ex_pow(vals[nv - 1], ex_int(2));
            break;
        default:
            ex_set_error(ERR_SYNTAX);
            return 0;
        }
        i++;
    }
    if (!prev_value) {
        ex_set_error(ERR_SYNTAX);
        return 0;
    }
    while (no > 0) {
        if (ops[no - 1].op == '(') {
            no--; /* close an unclosed parenthesis */
            if (no > 0 && ops[no - 1].op == 'F' && !apply_top(vals, &nv, ops, &no))
                return 0;
            continue;
        }
        if (!apply_top(vals, &nv, ops, &no))
            return 0;
    }
    if (nv != 1 || ex_error()) {
        if (!ex_error())
            ex_set_error(ERR_SYNTAX);
        return 0;
    }
    return vals[0];
}

/* "lhs=rhs" parses as lhs - rhs; text without = is just the expression. */
eref ex_parse_eq(const char *s)
{
    char left[64 + 1];
    int i = 0;
    while (s != 0 && s[i] != 0 && s[i] != '=' && i < 64) {
        left[i] = s[i];
        i++;
    }
    left[i] = 0;
    if (s == 0 || s[i] != '=')
        return ex_parse(s);
    {
        eref l = ex_parse(left), r;
        if (ex_error())
            return 0;
        r = ex_parse(s + i + 1);
        return ex_error() ? 0 : ex_sub(l, r);
    }
}
