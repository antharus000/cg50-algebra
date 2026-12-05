/*
 * exprint: expression to text with an explicit work stack (no recursion).
 * Mode 0 is ASCII that ex_parse reads back; mode 1 uses the font's symbols (root, pi, dot,
 * squared). Sums print by descending power of x; products with negative powers print as fractions.
 */
#include "expr.h"

#define SEQ 200
#define STACK 320

#define PF_ABS 1   /* print the magnitude, the sign is already written */
#define PF_RECIP 2 /* print base^|exponent| (a factor of a denominator) */

typedef struct {
    int16_t node; /* -1: literal char or radicand */
    uint8_t ctx;  /* minimum natural precedence that avoids parentheses */
    uint8_t flags;
    char lit;      /* nonzero: emit this byte */
    int32_t val;   /* node == -2: print sqrt(val) */
} item;

static item stk[STACK];
static int sp;
static int g_mode;
static int g_fail;

static const char *FN_NAME[F_COUNT] = {"sin", "cos", "tan", "ln", "exp", "asin", "acos", "atan", "sinh", "cosh", "tanh", "abs"};

static void put_lit(item *seq, int *n, char c)
{
    if (*n >= SEQ) {
        g_fail = 1;
        return;
    }
    seq[*n].node = -1;
    seq[*n].lit = c;
    seq[*n].ctx = 0;
    seq[*n].flags = 0;
    seq[*n].val = 0;
    (*n)++;
}

static void put_str(item *seq, int *n, const char *s)
{
    while (*s != '\0')
        put_lit(seq, n, *s++);
}

static void put_uint(item *seq, int *n, int32_t v)
{
    char tmp[12];
    int t = 0;
    if (v < 0)
        v = -v;
    if (v == 0)
        tmp[t++] = '0';
    while (v > 0) {
        tmp[t++] = (char)('0' + v % 10);
        v /= 10;
    }
    while (t > 0)
        put_lit(seq, n, tmp[--t]);
}

static void put_node(item *seq, int *n, eref e, int ctx, int flags)
{
    if (*n >= SEQ) {
        g_fail = 1;
        return;
    }
    seq[*n].node = e;
    seq[*n].ctx = (uint8_t)ctx;
    seq[*n].flags = (uint8_t)flags;
    seq[*n].lit = 0;
    seq[*n].val = 0;
    (*n)++;
}

static void put_sqrt_val(item *seq, int *n, int32_t v)
{
    if (*n >= SEQ) {
        g_fail = 1;
        return;
    }
    seq[*n].node = -2;
    seq[*n].val = v;
    seq[*n].lit = 0;
    seq[*n].ctx = 0;
    seq[*n].flags = 0;
    (*n)++;
}

static void push_seq(const item *seq, int n)
{
    int i;
    for (i = n - 1; i >= 0; i--) {
        if (sp >= STACK) {
            g_fail = 1;
            return;
        }
        stk[sp++] = seq[i];
    }
}

static int is_atom(eref e)
{
    int t = ex_type(e);
    if (t == T_VAR || t == T_CONST)
        return 1;
    if (t == T_NUM)
        return ex_q(e) == 1 && ex_p(e) >= 0;
    return 0;
}

static int neg_exp(eref e) /* POW with a negative numeric exponent */
{
    return ex_type(e) == T_POW && ex_type(ex_r(e)) == T_NUM && ex_p(ex_r(e)) < 0;
}

static int is_sqrt(eref e) { return ex_type(e) == T_POW && ex_type(ex_r(e)) == T_NUM && ex_p(ex_r(e)) == 1 && ex_q(ex_r(e)) == 2; }

static int is_neg_term(eref e)
{
    int32_t p, q;
    eref rest;
    if (ex_type(e) != T_NUM && ex_type(e) != T_MUL)
        return 0;
    ex_split_coef(e, &p, &q, &rest);
    return p < 0;
}

/* Natural precedence: 1 sum or signed, 2 product or fraction, 3 power, 5 atom. */
static int natural(eref e, int flags)
{
    switch (ex_type(e)) {
    case T_NUM:
        if (ex_p(e) < 0 && !(flags & PF_ABS))
            return 1;
        return ex_q(e) == 1 ? 5 : 2;
    case T_VAR:
    case T_CONST:
    case T_FN:
        return 5;
    case T_ADD:
        return 1;
    case T_MUL:
        if (is_neg_term(e) && !(flags & PF_ABS))
            return 1;
        return 2;
    default:
        if (neg_exp(e) && !(flags & PF_RECIP))
            return 2;
        if (is_sqrt(e))
            return 5;
        if (ex_type(ex_l(e)) == T_FN && ex_type(ex_r(e)) == T_NUM && ex_q(ex_r(e)) == 1 && ex_p(ex_r(e)) > 1)
            return 5; /* sin^2(x) */
        return 3;
    }
}

static int term_key(eref e)
{
    eref f[24];
    int n, i, key = -1000, has_x = ex_has_x(e);
    if (!has_x)
        return -1000;
    n = ex_factors(e, f, 24);
    key = 0;
    for (i = 0; i < n; i++) {
        if (ex_is_x(f[i])) {
            if (12 > key)
                key = 12;
        } else if (ex_type(f[i]) == T_POW && ex_is_x(ex_l(f[i])) && ex_type(ex_r(f[i])) == T_NUM) {
            double kd = (double)ex_p(ex_r(f[i])) * 12.0 / (double)ex_q(ex_r(f[i]));
            int32_t k = kd > 1000.0 ? 1000 : (kd < -1000.0 ? -1000 : (int32_t)kd);
            if (k > key || key == 0)
                key = k;
        }
    }
    return key;
}

static void expand_item(const item *it)
{
    item seq[SEQ];
    int n = 0, ctx = it->ctx, fl = it->flags;
    eref e = it->node;
    int paren = natural(e, fl) < ctx;

    if (it->node == -1) {
        return; /* literals are handled by the caller */
    }
    if (paren)
        put_lit(seq, &n, '(');

    switch (ex_type(e)) {
    case T_NUM:
        if (ex_p(e) < 0 && !(fl & PF_ABS))
            put_lit(seq, &n, '-');
        put_uint(seq, &n, ex_p(e));
        if (ex_q(e) != 1) {
            put_lit(seq, &n, '/');
            put_uint(seq, &n, ex_q(e));
        }
        break;
    case T_VAR:
        put_lit(seq, &n, ex_is_x(e) ? 'x' : (char)ex_param_letter(e));
        break;
    case T_CONST:
        if (ex_fnid(e) == C_PI) {
            if (g_mode)
                put_lit(seq, &n, (char)0x82);
            else
                put_str(seq, &n, "pi");
        } else {
            put_lit(seq, &n, 'e');
        }
        break;
    case T_ADD: {
        eref t[40];
        int nt = ex_terms(e, t, 40), i, j;
        int key[40];
        for (i = 0; i < nt; i++)
            key[i] = term_key(t[i]);
        for (i = 1; i < nt; i++) { /* descending key, stable by ref */
            eref v = t[i];
            int kv = key[i];
            for (j = i - 1; j >= 0 && (key[j] < kv || (key[j] == kv && t[j] > v)); j--) {
                t[j + 1] = t[j];
                key[j + 1] = key[j];
            }
            t[j + 1] = v;
            key[j + 1] = kv;
        }
        for (i = 0; i < nt; i++) {
            if (i == 0) {
                put_node(seq, &n, t[i], 1, 0);
            } else {
                put_lit(seq, &n, ' ');
                put_lit(seq, &n, is_neg_term(t[i]) ? '-' : '+');
                put_lit(seq, &n, ' ');
                put_node(seq, &n, t[i], 2, is_neg_term(t[i]) ? PF_ABS : 0);
            }
        }
        break;
    }
    case T_MUL:
    case T_POW:
        if (ex_type(e) == T_POW && !neg_exp(e)) {
            eref b = ex_l(e), x = ex_r(e);
            int32_t ep = 0, eq = 1;
            if (ex_type(x) == T_NUM) {
                ep = ex_p(x);
                eq = ex_q(x);
            }
            if (is_sqrt(e)) {
                if (g_mode) {
                    put_lit(seq, &n, (char)0x80);
                    if (is_atom(b)) {
                        put_node(seq, &n, b, 0, 0);
                    } else {
                        put_lit(seq, &n, '(');
                        put_node(seq, &n, b, 0, 0);
                        put_lit(seq, &n, ')');
                    }
                } else {
                    put_str(seq, &n, "sqrt(");
                    put_node(seq, &n, b, 0, 0);
                    put_lit(seq, &n, ')');
                }
            } else if (ex_type(b) == T_FN && ex_type(x) == T_NUM && eq == 1 && ep > 1) {
                put_str(seq, &n, FN_NAME[ex_fnid(b)]);
                put_lit(seq, &n, '^');
                put_uint(seq, &n, ep);
                put_lit(seq, &n, '(');
                put_node(seq, &n, ex_l(b), 0, 0);
                put_lit(seq, &n, ')');
            } else if (g_mode && eq == 1 && ep == 2 && is_atom(b)) {
                put_node(seq, &n, b, 4, 0);
                put_lit(seq, &n, (char)0x8D);
            } else {
                put_node(seq, &n, b, 4, 0);
                put_lit(seq, &n, '^');
                if (is_atom(x)) {
                    put_node(seq, &n, x, 0, 0);
                } else {
                    put_lit(seq, &n, '(');
                    put_node(seq, &n, x, 0, 0);
                    put_lit(seq, &n, ')');
                }
            }
        } else {
            /* A product or fraction: numerator factors, denominator factors, coefficient. */
            eref f[40], num[40], den[40];
            int nf, nn = 0, nd = 0, i, neg = 0;
            int32_t cp = 1, cq = 1, rad = 1;
            eref radf[8];
            int nrad = 0;
            nf = ex_factors(e, f, 40);
            for (i = 0; i < nf; i++) {
                if (ex_type(f[i]) == T_NUM) {
                    cp = ex_p(f[i]);
                    cq = ex_q(f[i]);
                } else if (neg_exp(f[i])) {
                    den[nd++] = f[i];
                } else if (is_sqrt(f[i]) && ex_type(ex_l(f[i])) == T_NUM && ex_q(ex_l(f[i])) == 1 && nrad < 8 &&
                           (double)rad * (double)ex_p(ex_l(f[i])) < 1e6) {
                    rad *= ex_p(ex_l(f[i]));
                    radf[nrad++] = f[i];
                } else {
                    num[nn++] = f[i];
                }
            }
            if (cp < 0 && !(fl & PF_ABS))
                neg = 1;
            if (neg)
                put_lit(seq, &n, '-');
            {
                int have = 0, with_den, fi;
                int32_t ac = cp < 0 ? -cp : cp;
                int prev_fn = 0;
                with_den = (cq != 1 || nd > 0);
                if (ac != 1 || (nn == 0 && nrad == 0)) {
                    put_uint(seq, &n, ac);
                    have = 1;
                }
                if (nrad >= 2) {
                    if (have && !g_mode)
                        put_lit(seq, &n, '*');
                    put_sqrt_val(seq, &n, rad);
                    have = 1;
                    prev_fn = 1;
                } else if (nrad == 1) {
                    num[nn++] = radf[0];
                }
                for (fi = 0; fi < nn; fi++) {
                    int is_fn = ex_type(num[fi]) == T_FN;
                    if (have) {
                        if (!g_mode)
                            put_lit(seq, &n, '*');
                        else if (prev_fn || is_fn)
                            put_lit(seq, &n, ' ');
                    }
                    put_node(seq, &n, num[fi], 2, 0);
                    have = 1;
                    prev_fn = is_fn;
                }
                if (with_den) {
                    int cnt = nd + (cq != 1 ? 1 : 0);
                    put_lit(seq, &n, '/');
                    if (cnt > 1)
                        put_lit(seq, &n, '(');
                    if (cq != 1) {
                        put_uint(seq, &n, cq);
                    }
                    for (i = 0; i < nd; i++) {
                        if (cq != 1 || i > 0) {
                            if (!g_mode)
                                put_lit(seq, &n, '*');
                        }
                        put_node(seq, &n, den[i], cnt > 1 ? 2 : 3, PF_RECIP);
                    }
                    if (cnt > 1)
                        put_lit(seq, &n, ')');
                }
            }
        }
        break;
    default: /* T_FN */
        if (ex_fnid(e) == F_EXP) {
            eref a = ex_l(e);
            put_str(seq, &n, "e^");
            if (is_atom(a)) {
                put_node(seq, &n, a, 0, 0);
            } else {
                put_lit(seq, &n, '(');
                put_node(seq, &n, a, 0, 0);
                put_lit(seq, &n, ')');
            }
        } else if (ex_fnid(e) == F_ABS && g_mode) {
            put_lit(seq, &n, '|');
            put_node(seq, &n, ex_l(e), 0, 0);
            put_lit(seq, &n, '|');
        } else {
            put_str(seq, &n, FN_NAME[ex_fnid(e)]);
            put_lit(seq, &n, '(');
            put_node(seq, &n, ex_l(e), 0, 0);
            put_lit(seq, &n, ')');
        }
        break;
    }
    if (paren)
        put_lit(seq, &n, ')');
    push_seq(seq, n);
}

/* A POW printed as a denominator factor: base^|exp| (exponent 1 prints the base alone). */
static void expand_recip(const item *it)
{
    eref e = it->node;
    eref b = ex_l(e);
    int32_t ep = ex_p(ex_r(e)), eq = ex_q(ex_r(e));
    item seq[SEQ];
    int n = 0;
    if (ep < 0)
        ep = -ep;
    if (ep == 1 && eq == 1) {
        put_node(seq, &n, b, it->ctx < 2 ? 2 : it->ctx, 0);
    } else if (ep == 1 && eq == 2) {
        if (g_mode) {
            put_lit(seq, &n, (char)0x80);
            if (is_atom(b)) {
                put_node(seq, &n, b, 0, 0);
            } else {
                put_lit(seq, &n, '(');
                put_node(seq, &n, b, 0, 0);
                put_lit(seq, &n, ')');
            }
        } else {
            put_str(seq, &n, "sqrt(");
            put_node(seq, &n, b, 0, 0);
            put_lit(seq, &n, ')');
        }
    } else if (ex_type(b) == T_FN && eq == 1) {
        put_str(seq, &n, FN_NAME[ex_fnid(b)]);
        put_lit(seq, &n, '^');
        put_uint(seq, &n, ep);
        put_lit(seq, &n, '(');
        put_node(seq, &n, ex_l(b), 0, 0);
        put_lit(seq, &n, ')');
    } else if (g_mode && eq == 1 && ep == 2 && is_atom(b)) {
        put_node(seq, &n, b, 4, 0);
        put_lit(seq, &n, (char)0x8D);
    } else {
        put_node(seq, &n, b, 4, 0);
        put_lit(seq, &n, '^');
        if (eq == 1) {
            put_uint(seq, &n, ep);
        } else {
            put_lit(seq, &n, '(');
            put_uint(seq, &n, ep);
            put_lit(seq, &n, '/');
            put_uint(seq, &n, eq);
            put_lit(seq, &n, ')');
        }
    }
    push_seq(seq, n);
}

int ex_print(eref root, char *buf, int cap, int mode)
{
    int len = 0;
    item first;

    g_mode = mode;
    g_fail = 0;
    sp = 0;
    first.node = root;
    first.ctx = 0;
    first.flags = 0;
    first.lit = 0;
    first.val = 0;
    stk[sp++] = first;
    while (sp > 0 && !g_fail) {
        item it = stk[--sp];
        if (it.node == -1) {
            if (len < cap - 1)
                buf[len++] = it.lit;
        } else if (it.node == -2) {
            item seq[24];
            int n = 0;
            if (g_mode) {
                put_lit(seq, &n, (char)0x80);
                put_uint(seq, &n, it.val);
            } else {
                put_str(seq, &n, "sqrt(");
                put_uint(seq, &n, it.val);
                put_lit(seq, &n, ')');
            }
            push_seq(seq, n);
        } else if ((it.flags & PF_RECIP) != 0 && ex_type(it.node) == T_POW) {
            expand_recip(&it);
        } else {
            expand_item(&it);
        }
    }
    if (g_fail && len + 3 < cap) {
        buf[len++] = '.';
        buf[len++] = '.';
        buf[len++] = '.';
    }
    buf[len] = '\0';
    return len;
}
