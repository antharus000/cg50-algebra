#include "calc.h"
#include "expr.h"
#include "ident.h"
#include "mathx.h"
#include "rational.h"

/* ---- small text builder (no libc) ------------------------------------------------------ */

typedef struct {
    char *buf;
    int len;
} lb;

static void lb_init(lb *b, char *buf)
{
    b->buf = buf;
    b->len = 0;
    buf[0] = '\0';
}

static void lb_s(lb *b, const char *s)
{
    while (*s != '\0' && b->len < CALC_LEN - 1)
        b->buf[b->len++] = *s++;
    b->buf[b->len] = '\0';
}

static void lb_e(lb *b, eref e)
{
    b->len += ex_print(e, b->buf + b->len, CALC_LEN - b->len, 1);
}

static void lb_i(lb *b, int v)
{
    char t[12];
    int n = 0;
    if (v < 0) {
        lb_s(b, "-");
        v = -v;
    }
    if (v == 0)
        t[n++] = '0';
    while (v > 0) {
        t[n++] = (char)('0' + v % 10);
        v /= 10;
    }
    while (n > 0) {
        char c[2];
        c[0] = t[--n];
        c[1] = '\0';
        lb_s(b, c);
    }
}

static void lb_d(lb *b, double v)
{
    char t[RAT_DEC_BUF];
    if (v != v) {
        lb_s(b, "undefined");
        return;
    }
    if (v - v != 0.0 || v > 1e300 || v < -1e300) {
        lb_s(b, v < 0.0 ? "-infinity" : "infinity");
        return;
    }
    if (v < 0.0)
        lb_s(b, "-");
    if (rat_double_dec_str(v, 10, t) == 0) {
        lb_s(b, "?");
        return;
    }
    lb_s(b, t);
}

static char *new_line(calc_result *r, lb *b)
{
    char *p;
    if (r->nlines >= CALC_LINES)
        return 0;
    p = r->line[r->nlines++];
    lb_init(b, p);
    return p;
}

static void line_s(calc_result *r, const char *s)
{
    lb b;
    if (new_line(r, &b))
        lb_s(&b, s);
}

static void line_pre_e(calc_result *r, const char *pre, eref e)
{
    lb b;
    if (new_line(r, &b)) {
        lb_s(&b, pre);
        lb_e(&b, e);
    }
}

static void line_pre_d(calc_result *r, const char *pre, double v)
{
    lb b;
    if (new_line(r, &b)) {
        lb_s(&b, pre);
        lb_d(&b, v);
    }
}

static void step_start(calc_result *r, lb *b)
{
    if (r->nsteps >= CALC_STEPS) {
        static char sink[CALC_LEN];
        lb_init(b, sink);
        return;
    }
    lb_init(b, r->step[r->nsteps++]);
}

static void step_s(calc_result *r, const char *s)
{
    lb b;
    step_start(r, &b);
    lb_s(&b, s);
}

static void step_pre_e(calc_result *r, const char *pre, eref e)
{
    lb b;
    step_start(r, &b);
    lb_s(&b, pre);
    lb_e(&b, e);
}

static void step_pre_e2(calc_result *r, const char *p1, eref e1, const char *p2, eref e2)
{
    lb b;
    step_start(r, &b);
    lb_s(&b, p1);
    lb_e(&b, e1);
    lb_s(&b, p2);
    lb_e(&b, e2);
}

static void fail_msg(calc_result *r, const char *msg)
{
    r->ok = 0;
    r->nlines = 0;
    line_s(r, msg);
}

static void fail_err(calc_result *r)
{
    switch (ex_error()) {
    case ERR_POOL:
        fail_msg(r, "Too complex: out of memory");
        break;
    case ERR_OVF:
        fail_msg(r, "A number got too large");
        break;
    case ERR_DOMAIN:
        fail_msg(r, "Not defined there");
        break;
    case ERR_SYNTAX:
        fail_msg(r, "Syntax error");
        break;
    default:
        fail_msg(r, "Cannot do that one");
        break;
    }
}

/* ---- numeric helpers ------------------------------------------------------------------- */

static int finite(double v) { return v == v && v - v == 0.0; }

/* Composite Simpson over [a, b] of the compiled function, n even. */
static double simpson(double a, double b, int n)
{
    double h = (b - a) / (double)n, s = ex_eval(a) + ex_eval(b);
    int i;
    for (i = 1; i < n; i++)
        s += ex_eval(a + h * (double)i) * ((i & 1) ? 4.0 : 2.0);
    return s * h / 3.0;
}

/* Sign changes of the compiled function on [lo, hi]. */
static int root_scan(double lo, double hi, double *roots, int max)
{
    enum { N = 400 };
    double h = (hi - lo) / (double)N, x0 = lo, f0 = ex_eval(lo);
    int i, n = 0;

    for (i = 1; i <= N && n < max; i++) {
        double x1 = lo + h * (double)i, f1 = ex_eval(x1);
        if (finite(f0) && finite(f1)) {
            if (f0 == 0.0) {
                if (n == 0 || x0 - roots[n - 1] > 1e-9)
                    roots[n++] = x0;
            } else if ((f0 < 0.0) != (f1 < 0.0) && f1 != 0.0) {
                double a = x0, b = x1, fa = f0;
                int k;
                for (k = 0; k < 60; k++) {
                    double m = 0.5 * (a + b), fm = ex_eval(m);
                    if ((fm < 0.0) == (fa < 0.0)) {
                        a = m;
                        fa = fm;
                    } else {
                        b = m;
                    }
                }
                {
                    double r = 0.5 * (a + b);
                    double fr = ex_eval(r);
                    /* a jump (pole) is not a root */
                    if (finite(fr) && mx_fabs(fr) < 1e-3)
                        roots[n++] = r;
                }
            }
        }
        x0 = x1;
        f0 = f1;
    }
    if (finite(f0) && f0 == 0.0 && n < max && (n == 0 || hi - roots[n - 1] > 1e-9))
        roots[n++] = hi;
    return n;
}

/* The compiled function is finite on a coarse grid of the open interval (no pole inside). */
static int no_pole(double a, double b)
{
    int i;
    for (i = 1; i < 120; i++) {
        double v = ex_eval(a + (b - a) * (double)i / 120.0);
        if (!finite(v) || v > 1e9 || v < -1e9)
            return 0;
    }
    return 1;
}

static eref id_expr(const ident *id)
{
    eref c = ex_num(id->p, id->q);
    switch (id->kind) {
    case ID_RAT:
        return c;
    case ID_SURD:
        return ex_mul(c, ex_sqrt(ex_int(id->n)));
    case ID_PI:
        return ex_mul(c, ex_pi());
    case ID_PI2:
        return ex_mul(c, ex_powi(ex_pi(), 2));
    case ID_E:
        return ex_mul(c, ex_e());
    case ID_LN:
        return ex_mul(c, ex_fn(F_LN, ex_int(id->n)));
    case ID_EXP:
        return ex_fn(F_EXP, c);
    case ID_SURD2:
        return ex_div(ex_add(ex_int(id->p), ex_mul(ex_int(id->q), ex_sqrt(ex_int(id->n)))), ex_int(id->r));
    default:
        return 0;
    }
}

/* Constant expression from text, with its value. */
static eref parse_const(const char *s, double *v)
{
    eref e;
    if (s == 0 || s[0] == '\0') {
        ex_set_error(ERR_SYNTAX);
        return 0;
    }
    e = ex_parse(s);
    if (ex_error())
        return 0;
    if (ex_has_x(e) || !ex_const_value(e, v)) {
        ex_set_error(ERR_DOMAIN);
        return 0;
    }
    return e;
}

/* ---- operations ------------------------------------------------------------------------ */

static void diff_steps(calc_result *r, eref f)
{
    eref nodes[40];
    int n = ex_nodes(f, nodes, 40), i, shown = 0;
    for (i = 0; i < n && shown < 7; i++) {
        eref e = nodes[i];
        int t = ex_type(e);
        if (!ex_has_x(e))
            continue;
        if (t == T_MUL) {
            eref l = ex_l(e), rest = ex_r(e);
            if (ex_has_x(l) && ex_has_x(rest)) {
                step_pre_e2(r, "Product rule: u = ", l, ", v = ", rest);
                step_pre_e2(r, "  u' = ", ex_diff_of(l), ", v' = ", ex_diff_of(rest));
                shown++;
            }
        } else if (t == T_POW && !ex_is_x(ex_l(e)) && ex_has_x(ex_l(e)) && !ex_has_x(ex_r(e))) {
            step_pre_e2(r, "Chain rule: u = ", ex_l(e), ", u' = ", ex_diff_of(ex_l(e)));
            shown++;
        } else if (t == T_FN && !ex_is_x(ex_l(e))) {
            step_pre_e2(r, "Chain rule: u = ", ex_l(e), ", u' = ", ex_diff_of(ex_l(e)));
            shown++;
        }
    }
    if (shown == 0)
        step_s(r, "Differentiate term by term with the power rule and standard derivatives.");
}

static void op_diff(calc_result *r, eref f, int order)
{
    eref d = f;
    int k;
    lb b;
    if (order < 1)
        order = 1;
    if (order > 4)
        order = 4;
    for (k = 0; k < order; k++) {
        d = ex_diff(d);
        if (ex_error()) {
            fail_err(r);
            return;
        }
        if (k == 0 && order == 1)
            diff_steps(r, f);
        d = ex_tidy(d);
    }
    if (!new_line(r, &b))
        return;
    lb_s(&b, order == 1 ? "f'(x) = " : order == 2 ? "f''(x) = " : order == 3 ? "f'''(x) = " : "f''''(x) = ");
    lb_e(&b, d);
}

static void integ_steps(calc_result *r, eref f)
{
    int i, kind;
    eref a, b;
    int count = 0;
    while (ex_integ_log(count, &kind, &a, &b))
        count++;
    for (i = count - 1; i >= 0; i--) {
        ex_integ_log(i, &kind, &a, &b);
        switch (kind) {
        case IL_TABLE:
            step_pre_e(r, "Standard integral of ", a);
            break;
        case IL_POWER:
            step_pre_e(r, "Power rule with a linear base: ", a);
            break;
        case IL_TRIGPOW:
            step_pre_e(r, "Reduction formula for ", a);
            break;
        case IL_RATIONAL:
            step_s(r, "Rational function: divide, then use partial fractions.");
            break;
        case IL_INVSQRT:
            step_s(r, "Standard form 1/sqrt(a^2 - x^2) gives arcsin.");
            break;
        case IL_EXPTRIG:
            step_s(r, "e^x with sin or cos: by parts twice, solve for the integral.");
            break;
        case IL_USUB:
            step_pre_e2(r, "Substitute u = ", a, ", du = ", b);
            step_s(r, "  then integrate in u and put u back.");
            break;
        case IL_PARTS:
            step_pre_e2(r, "By parts: u = ", a, ", dv = ", b);
            step_s(r, "  uv - integral of v du.");
            break;
        case IL_EXPAND:
            step_pre_e(r, "Expand first: ", a);
            break;
        default:
            break;
        }
    }
    (void)f;
    step_s(r, "Add the constant of integration C.");
}

static void op_integ(calc_result *r, eref f)
{
    eref F = ex_integrate(f);
    lb b;
    if (ex_error()) {
        if (ex_error() == ERR_UNSUP)
            fail_msg(r, "No closed form found");
        else
            fail_err(r);
        return;
    }
    integ_steps(r, f);
    if (new_line(r, &b)) {
        lb_s(&b, "F(x) = ");
        lb_e(&b, F);
        lb_s(&b, " + C");
    }
}

/* Definite integral of f from a to b: exact when possible. Fills lines; returns the value. */
static int definite(calc_result *r, eref f, eref A, eref B, double a, double b, double *value, int show_antideriv)
{
    eref F, FA, FB, val;
    lb l;

    ex_compile(f);
    if (!no_pole(a, b)) {
        fail_msg(r, "Improper: f is undefined or unbounded on the interval");
        return 0;
    }
    F = ex_integrate(f);
    if (ex_error()) {
        if (ex_error() == ERR_UNSUP) {
            ex_clear_error();
            ex_compile(f);
            *value = simpson(a, b, 400);
            if (!finite(*value)) {
                fail_msg(r, "Improper integral: not defined at a limit");
                return 0;
            }
            line_s(r, "No closed form: numerical value");
            line_pre_d(r, "= ", *value);
            return 1;
        }
        fail_err(r);
        return 0;
    }
    if (show_antideriv)
        line_pre_e(r, "F(x) = ", F);
    FB = ex_subst(F, B);
    FA = ex_subst(F, A);
    val = ex_error() ? 0 : ex_sub(FB, FA);
    if (!ex_error())
        val = ex_tidy(val);
    if (ex_error()) {
        ex_clear_error();
        ex_compile(f);
        *value = simpson(a, b, 400);
        if (!finite(*value)) {
            fail_msg(r, "Improper integral: not defined at a limit");
            return 0;
        }
        line_s(r, "Limits do not evaluate exactly: numerical value");
        line_pre_d(r, "= ", *value);
        return 1;
    }
    if (!ex_const_value(val, value)) {
        fail_msg(r, "Not defined at a limit");
        return 0;
    }
    if (new_line(r, &l)) {
        lb_s(&l, "= ");
        lb_e(&l, val);
    }
    if (!(ex_type(val) == T_NUM && ex_q(val) == 1))
        line_pre_d(r, "= ", *value);
    return 1;
}

static void op_defint(calc_result *r, eref f, const char *pa, const char *pb)
{
    double a, b, v;
    eref A, B;
    A = parse_const(pa, &a);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    B = parse_const(pb, &b);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    if (a > b) {
        fail_msg(r, "Lower limit must be below upper limit");
        return;
    }
    if (definite(r, f, A, B, a, b, &v, 1)) {
        step_s(r, "Integrate, then evaluate F(upper) - F(lower).");
    } else if (r->nlines == 0) {
        fail_msg(r, "Cannot do that one");
    }
}

/* A typed decimal: optional sign, digits, point, and E exponent. */
static int parse_decimal(const char *s, double *v)
{
    double m = 0.0, scale = 1.0;
    int neg = 0, seen_dot = 0, any = 0, ex = 0, exneg = 0;

    while (*s == ' ')
        s++;
    if (*s == '-' || *s == '+')
        neg = *s++ == '-';
    for (; (*s >= '0' && *s <= '9') || *s == '.'; s++) {
        if (*s == '.') {
            if (seen_dot)
                return 0;
            seen_dot = 1;
        } else {
            m = m * 10.0 + (double)(*s - '0');
            if (seen_dot)
                scale *= 10.0;
            any = 1;
        }
    }
    if (!any)
        return 0;
    if (*s == 'E' || *s == 'e') {
        s++;
        if (*s == '-' || *s == '+')
            exneg = *s++ == '-';
        for (; *s >= '0' && *s <= '9'; s++)
            ex = ex * 10 + (*s - '0');
        if (ex > 300)
            return 0;
    }
    m /= scale;
    while (ex-- > 0)
        m = exneg ? m / 10.0 : m * 10.0;
    *v = neg ? -m : m;
    return *s == 0;
}

static void op_exact(calc_result *r, const char *text)
{
    const char *p;
    int digits = 0, started = 0;
    double v;
    ident id;
    lb b;

    if (!parse_decimal(text, &v)) {
        fail_msg(r, "Type a decimal number");
        return;
    }
    for (p = text; *p != '\0'; p++) {
        if (*p >= '0' && *p <= '9') {
            if (*p != '0')
                started = 1;
            if (started)
                digits++;
        } else if (*p == 'E' || *p == 'e') {
            break;
        }
    }
    if (digits < 3)
        digits = 3;
    line_pre_d(r, "Decimal: ", v);
    if (ident_find(v, digits, &id)) {
        eref x = id_expr(&id);
        if (new_line(r, &b)) {
            lb_s(&b, "Exact:   ");
            lb_e(&b, x);
        }
        if (!ex_error() && ex_const_value(x, &v))
            line_pre_d(r, "Check:   ", v);
        step_s(r, "Tried fractions, roots a/b sqrt(n), multiples of pi and e, logs, e^(a/b).");
        step_s(r, "The simplest form that matches all the digits typed is shown.");
    } else {
        line_s(r, "No simple exact form found.");
        step_s(r, "Type more digits (up to 12) for a better chance.");
    }
}

static void op_stat(calc_result *r, eref f, const char *pa, const char *pb)
{
    double lo = -10.0, hi = 10.0, roots[8], dummy;
    eref fp, fpp, ep;
    int n, i;

    if (pa != 0 && pa[0] != '\0') {
        ep = parse_const(pa, &lo);
        (void)ep;
    }
    if (pb != 0 && pb[0] != '\0') {
        ep = parse_const(pb, &hi);
        (void)ep;
    }
    if (ex_error()) {
        fail_err(r);
        return;
    }
    if (!(lo < hi)) {
        fail_msg(r, "Window: low must be below high");
        return;
    }
    fp = ex_diff(f);
    fpp = ex_error() ? 0 : ex_diff(fp);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    {
        lb b;
        if (new_line(r, &b)) {
            lb_s(&b, "f'(x) = ");
            lb_e(&b, ex_tidy(fp));
        }
    }
    ex_compile(fp);
    n = root_scan(lo, hi, roots, 8);
    if (n == 0) {
        line_s(r, "No stationary points in the window.");
        return;
    }
    for (i = 0; i < n; i++) {
        double x = roots[i], y, s2;
        const char *kind;
        ident id;
        lb b;
        ex_compile(fpp);
        s2 = ex_eval(x);
        ex_compile(f);
        y = ex_eval(x);
        kind = s2 > 1e-7 ? "minimum" : (s2 < -1e-7 ? "maximum" : "stationary (f'' = 0)");
        if (!new_line(r, &b))
            break;
        lb_s(&b, "x = ");
        if (ident_find(x, 9, &id)) {
            eref X = id_expr(&id), Y;
            lb_e(&b, X);
            Y = ex_subst(f, X);
            lb_s(&b, ", y = ");
            if (!ex_error() && ex_const_value(Y, &dummy) && mx_fabs(dummy - y) < 1e-6 * (1.0 + mx_fabs(y))) {
                lb_e(&b, Y);
            } else {
                ex_clear_error();
                lb_d(&b, y);
            }
        } else {
            lb_d(&b, x);
            lb_s(&b, ", y = ");
            lb_d(&b, y);
        }
        if (new_line(r, &b)) {
            lb_s(&b, "   ");
            lb_s(&b, kind);
        }
    }
    step_s(r, "Solve f'(x) = 0 (found by scanning the window), then check the sign of f''.");
    step_s(r, "f'' > 0: minimum. f'' < 0: maximum.");
}

static void op_tangent(calc_result *r, eref f, const char *pa)
{
    double a;
    eref A, y0, m, fp, tang, norm;
    lb b;

    A = parse_const(pa, &a);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    fp = ex_diff(f);
    y0 = ex_error() ? 0 : ex_subst(f, A);
    m = ex_error() ? 0 : ex_subst(fp, A);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    line_pre_e(r, "Point: y = ", y0);
    line_pre_e(r, "Gradient: ", m);
    tang = ex_expand(ex_add(ex_mul(m, ex_sub(ex_x(), A)), y0));
    if (ex_error()) {
        fail_err(r);
        return;
    }
    if (new_line(r, &b)) {
        lb_s(&b, "Tangent: y = ");
        lb_e(&b, tang);
    }
    if (ex_is_zero(m)) {
        if (new_line(r, &b)) {
            lb_s(&b, "Normal: x = ");
            lb_e(&b, A);
        }
    } else {
        norm = ex_expand(ex_add(ex_mul(ex_div(ex_int(-1), m), ex_sub(ex_x(), A)), y0));
        if (new_line(r, &b)) {
            lb_s(&b, "Normal: y = ");
            lb_e(&b, norm);
        }
    }
    step_s(r, "Gradient m = f'(a). Tangent: y - f(a) = m(x - a).");
    step_s(r, "Normal gradient is -1/m.");
}

static void op_eval(calc_result *r, eref f, const char *pa)
{
    double a, v;
    eref A, y;
    A = parse_const(pa, &a);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    y = ex_subst(f, A);
    if (ex_error() || !ex_const_value(y, &v)) {
        fail_msg(r, "Not defined at that value");
        return;
    }
    line_pre_e(r, "f(a) = ", y);
    line_pre_d(r, "     = ", v);
}

static void op_limit(calc_result *r, eref f, const char *pa)
{
    double a = 0.0, v;
    int inf = 0, it;
    eref A = 0, N, D;
    lb b;

    if (pa != 0 && (pa[0] == 'i' || (pa[0] == '-' && pa[1] == 'i'))) {
        inf = pa[0] == '-' ? -1 : 1;
    } else {
        A = parse_const(pa, &a);
        if (ex_error()) {
            fail_err(r);
            return;
        }
    }
    if (!inf) {
        eref n2, d2;
        ex_together_nd(f, &N, &D);
        if (!ex_error()) {
            n2 = N;
            d2 = D;
            for (it = 0; it < 5 && !ex_error(); it++) {
                eref nv = ex_subst(n2, A), dv = ex_subst(d2, A);
                if (ex_error())
                    break;
                if (!ex_is_zero(dv)) {
                    eref val = ex_div(nv, dv);
                    if (!ex_error() && ex_const_value(val, &v)) {
                        if (new_line(r, &b)) {
                            lb_s(&b, "limit = ");
                            lb_e(&b, val);
                        }
                        line_pre_d(r, "      = ", v);
                        if (it > 0)
                            step_s(r, "0/0 form: used l'Hopital's rule (differentiate top and bottom).");
                        else
                            step_s(r, "Substitute the value: the function is continuous there.");
                        return;
                    }
                    break;
                }
                if (!ex_is_zero(nv))
                    break; /* k/0: infinite or one-sided, look numerically */
                n2 = ex_diff(n2);
                d2 = ex_error() ? 0 : ex_diff(d2);
            }
        }
        ex_clear_error();
    }
    /* numerical look from both sides (or at large |x|) */
    {
        static const double H[3] = {1e-3, 1e-5, 1e-7};
        double lv[3], rv[3];
        int k;
        ex_compile(f);
        for (k = 0; k < 3; k++) {
            if (inf) {
                double x = (double)inf * (k == 0 ? 1e3 : (k == 1 ? 1e5 : 1e7));
                lv[k] = rv[k] = ex_eval(x);
            } else {
                lv[k] = ex_eval(a - H[k]);
                rv[k] = ex_eval(a + H[k]);
            }
        }
        if (!finite(lv[2]) || !finite(rv[2])) {
            fail_msg(r, "Limit does not exist (undefined nearby)");
            return;
        }
        if (mx_fabs(lv[2]) > 1e5 || mx_fabs(rv[2]) > 1e5) {
            if (!inf && ((lv[2] > 0.0) != (rv[2] > 0.0))) {
                line_s(r, "Does not exist: one side goes to +infinity, the other to -infinity.");
            } else {
                line_s(r, rv[2] > 0.0 ? "limit = +infinity" : "limit = -infinity");
            }
            return;
        }
        if (mx_fabs(lv[2] - rv[2]) > 1e-3 * (1.0 + mx_fabs(lv[2]))) {
            line_s(r, "Does not exist: the two sides disagree.");
            line_pre_d(r, "from the left  ~ ", lv[2]);
            line_pre_d(r, "from the right ~ ", rv[2]);
            return;
        }
        if (mx_fabs(lv[2] - lv[1]) > 1e-3 * (1.0 + mx_fabs(lv[2])) && !inf) {
            line_s(r, "No clear limit (values do not settle).");
            return;
        }
        v = 0.5 * (lv[2] + rv[2]);
        {
            ident id;
            if (mx_fabs(v) < 1e-9)
                v = 0.0;
            if (v != 0.0 && ident_find(v, 6, &id)) {
                eref x = id_expr(&id);
                if (!ex_error() && new_line(r, &b)) {
                    lb_s(&b, "limit = ");
                    lb_e(&b, x);
                    lb_s(&b, " (from numbers)");
                }
                ex_clear_error();
            } else {
                line_pre_d(r, "limit ~ ", v);
            }
        }
        step_s(r, "Evaluated close to the point from both sides (numerical).");
    }
}

static void op_series(calc_result *r, eref f, const char *pa, int n)
{
    double a = 0.0;
    eref A = 0, g = f, acc = 0, xma;
    int k;
    int32_t fact = 1;
    lb b;

    if (pa != 0 && pa[0] != '\0') {
        A = parse_const(pa, &a);
        if (ex_error()) {
            fail_err(r);
            return;
        }
    }
    if (n < 1)
        n = 5;
    if (n > 8)
        n = 8;
    xma = ex_sub(ex_x(), A);
    for (k = 0; k <= n; k++) {
        eref val = ex_subst(g, A), c;
        if (k > 0)
            fact *= k;
        if (ex_error()) {
            ex_clear_error();
            line_s(r, k == 0 ? "Not defined at that point." : "(stopped: a derivative is undefined there)");
            break;
        }
        c = ex_mul(val, ex_num(1, fact));
        if (!ex_error()) {
            acc = ex_add(acc, ex_mul(c, ex_powi(xma, k)));
        }
        if (ex_error()) {
            ex_clear_error();
            break;
        }
        {
            lb sb;
            step_start(r, &sb);
            lb_s(&sb, "coefficient of (x-a)^");
            lb_i(&sb, k);
            lb_s(&sb, " = ");
            lb_e(&sb, c);
        }
        if (k < n) {
            g = ex_diff(g);
            if (ex_error()) {
                ex_clear_error();
                break;
            }
        }
    }
    if (acc == 0 && r->nlines == 0)
        line_s(r, "Series is zero to this order.");
    else if (acc != 0) {
        if (new_line(r, &b)) {
            lb_s(&b, "f(x) ~ ");
            lb_e(&b, acc);
            lb_s(&b, " + ...");
        }
    }
}

static void op_area(calc_result *r, eref f, const char *expr2, const char *pa, const char *pb)
{
    double a, b, roots[8], pts[10], total = 0.0, v;
    eref A, B, h = f, F;
    int nr, np, i;
    lb l;

    A = parse_const(pa, &a);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    B = parse_const(pb, &b);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    if (!(a < b)) {
        fail_msg(r, "Lower limit must be below upper limit");
        return;
    }
    if (expr2 != 0 && expr2[0] != '\0') {
        eref g = ex_parse(expr2);
        if (ex_error()) {
            fail_err(r);
            return;
        }
        h = ex_sub(f, g);
        line_pre_e(r, "f - g = ", h);
    }
    ex_compile(h);
    if (!no_pole(a, b)) {
        fail_msg(r, "Improper: undefined or unbounded on the interval");
        return;
    }
    nr = root_scan(a, b, roots, 8);
    pts[0] = a;
    np = 1;
    for (i = 0; i < nr; i++)
        if (roots[i] > a + 1e-9 && roots[i] < b - 1e-9)
            pts[np++] = roots[i];
    pts[np++] = b;
    F = ex_integrate(h);
    if (ex_error()) {
        ex_clear_error();
        ex_compile(h);
        for (i = 0; i + 1 < np; i++) {
            double s = simpson(pts[i], pts[i + 1], 200);
            total += s < 0.0 ? -s : s;
        }
        if (!finite(total)) {
            fail_msg(r, "Improper: not defined at a limit");
            return;
        }
        line_s(r, "No closed form: numerical area");
        line_pre_d(r, "Area = ", total);
        return;
    }
    if (np == 2) {
        eref val = ex_sub(ex_subst(F, B), ex_subst(F, A));
        if (!ex_error() && ex_const_value(val, &v)) {
            if (v < 0.0) {
                val = ex_neg(val);
                v = -v;
            }
            val = ex_tidy(val);
            if (new_line(r, &l)) {
                lb_s(&l, "Area = ");
                lb_e(&l, val);
            }
            line_pre_d(r, "     = ", v);
            step_s(r, "Area = absolute value of the definite integral (no sign change).");
            return;
        }
        ex_clear_error();
    }
    ex_compile(F);
    for (i = 0; i + 1 < np; i++) {
        double s = ex_eval(pts[i + 1]) - ex_eval(pts[i]);
        total += s < 0.0 ? -s : s;
    }
    line_s(r, "The curve crosses the axis, so each part is counted positive.");
    line_pre_d(r, "Area = ", total);
    step_s(r, "Split at the roots of f, integrate each part, add the absolute values.");
}

static void op_volume(calc_result *r, eref f, const char *pa, const char *pb)
{
    double a, b, v;
    eref A, B, F, g, val;
    lb l;

    A = parse_const(pa, &a);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    B = parse_const(pb, &b);
    if (ex_error()) {
        fail_err(r);
        return;
    }
    if (!(a < b)) {
        fail_msg(r, "Lower limit must be below upper limit");
        return;
    }
    g = ex_powi(f, 2);
    ex_compile(g);
    if (!no_pole(a, b)) {
        fail_msg(r, "Improper: undefined or unbounded on the interval");
        return;
    }
    F = ex_integrate(g);
    if (ex_error()) {
        ex_clear_error();
        ex_compile(g);
        v = MX_PI * simpson(a, b, 400);
        if (!finite(v)) {
            fail_msg(r, "Improper: not defined at a limit");
            return;
        }
        line_s(r, "No closed form: numerical volume");
        line_pre_d(r, "V = ", v);
        return;
    }
    val = ex_mul(ex_pi(), ex_sub(ex_subst(F, B), ex_subst(F, A)));
    if (ex_error() || !ex_const_value(val, &v)) {
        fail_msg(r, "Cannot evaluate at the limits");
        return;
    }
    val = ex_tidy(val);
    if (new_line(r, &l)) {
        lb_s(&l, "V = ");
        lb_e(&l, val);
    }
    line_pre_d(r, "  = ", v);
    step_s(r, "Volume about the x-axis: V = pi * integral of y^2 dx.");
}

static void op_algebra(calc_result *r, int op, eref f)
{
    eref res;
    switch (op) {
    case OP_EXPAND:
        res = ex_expand(f);
        break;
    case OP_FACTOR:
        res = ex_factor(f);
        break;
    case OP_PFRAC:
        res = ex_pfrac(f);
        break;
    default:
        res = ex_simplify(f);
        break;
    }
    if (ex_error()) {
        if (ex_error() == ERR_UNSUP)
            fail_msg(r, op == OP_EXPAND ? "Cannot expand that" : "Needs a rational function of x");
        else
            fail_err(r);
        return;
    }
    line_pre_e(r, "= ", res);
    if (op == OP_FACTOR)
        step_s(r, "Rational roots by the rational root theorem; common factors cancel.");
    else if (op == OP_PFRAC)
        step_s(r, "Divide if improper, factor the denominator, solve for the numerators.");
    else if (op == OP_EXPAND)
        step_s(r, "Multiply out brackets and collect like terms.");
    else
        step_s(r, "Combine over a common denominator and cancel.");
}

const char *calc_op_name(int op)
{
    static const char *const names[OP_COUNT] = {"Differentiate", "Integrate",   "Definite integral", "Exact value",
                                                "Stationary pts", "Tangent/normal", "Limit",         "Series",
                                                "Area",           "Volume of rev.", "Expand",        "Factorise",
                                                "Partial fractions", "Simplify",    "Evaluate f(a)"};
    return op >= 0 && op < OP_COUNT ? names[op] : "";
}

int calc_op_inputs(int op)
{
    switch (op) {
    case OP_DIFF:
        return 8;
    case OP_DEFINT:
    case OP_VOLUME:
        return 2 | 4;
    case OP_AREA:
        return 1 | 2 | 4;
    case OP_STAT:
        return 2 | 4;
    case OP_TANGENT:
    case OP_LIMIT:
    case OP_EVAL:
        return 2;
    case OP_SERIES:
        return 2 | 8;
    default:
        return 0;
    }
}

void calc_run(int op, const char *expr, const char *expr2, const char *pa, const char *pb, int n, calc_result *out)
{
    eref f;
    out->ok = 1;
    out->nlines = 0;
    out->nsteps = 0;
    ex_reset();
    if (op == OP_EXACT) {
        op_exact(out, expr);
        if (ex_error() && out->nlines == 0)
            fail_err(out);
        return;
    }
    f = ex_parse(expr);
    if (ex_error()) {
        fail_err(out);
        return;
    }
    switch (op) {
    case OP_DIFF:
        op_diff(out, f, n);
        break;
    case OP_INTEG:
        op_integ(out, f);
        break;
    case OP_DEFINT:
        op_defint(out, f, pa, pb);
        break;
    case OP_STAT:
        op_stat(out, f, pa, pb);
        break;
    case OP_TANGENT:
        op_tangent(out, f, pa);
        break;
    case OP_LIMIT:
        op_limit(out, f, pa);
        break;
    case OP_SERIES:
        op_series(out, f, pa, n);
        break;
    case OP_AREA:
        op_area(out, f, expr2, pa, pb);
        break;
    case OP_VOLUME:
        op_volume(out, f, pa, pb);
        break;
    case OP_EVAL:
        op_eval(out, f, pa);
        break;
    default:
        op_algebra(out, op, f);
        break;
    }
    if (out->nlines == 0)
        fail_msg(out, ex_error() ? "Cannot do that one" : "No result");
    else if (ex_error() && out->nlines == 1 && out->line[0][0] == '\0')
        fail_err(out);
}
