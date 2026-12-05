#include "calc.h"
#include "expr.h"
#include "ident.h"
#include "mathx.h"
#include "matrix.h"
#include "rational.h"
#include "solve.h"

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

/* One scratch grid of |f| values, shared by the scans below (they never run together). */
static double g_grid[401];

/*
 * Zeros that touch the axis without crossing (a double root, like x^2 for f' of x^3):
 * local minima of |f| on the grid that refine to ~0. Appends to roots, keeps them sorted.
 */
static int touch_roots(double lo, double hi, double *roots, int n, int max)
{
    enum { N = 400 };
    double *av = g_grid;
    double h = (hi - lo) / (double)N, top = 0.0;
    int i, j;

    for (i = 0; i <= N; i++) {
        double v = ex_eval(lo + h * (double)i);
        av[i] = finite(v) ? (v < 0.0 ? -v : v) : 1e300;
        if (av[i] < 1e299 && av[i] > top)
            top = av[i];
    }
    for (i = 1; i < N && n < max; i++) {
        double a, b, best;
        int k, dup = 0;
        if (!(av[i] <= av[i - 1] && av[i] <= av[i + 1]) || av[i] > 0.05 * top)
            continue;
        a = lo + h * (double)(i - 1);
        b = lo + h * (double)(i + 1);
        for (k = 0; k < 80; k++) {
            double m1 = a + (b - a) / 3.0, m2 = b - (b - a) / 3.0;
            if (mx_fabs(ex_eval(m1)) < mx_fabs(ex_eval(m2)))
                b = m2;
            else
                a = m1;
        }
        best = 0.5 * (a + b);
        if (mx_fabs(ex_eval(best)) > 1e-9 * (1.0 + top))
            continue;
        for (j = 0; j < n; j++)
            if (mx_fabs(roots[j] - best) < 2.0 * h)
                dup = 1;
        if (dup)
            continue;
        roots[n++] = best;
    }
    for (i = 1; i < n; i++) {
        double v = roots[i];
        for (j = i - 1; j >= 0 && roots[j] > v; j--)
            roots[j + 1] = roots[j];
        roots[j + 1] = v;
    }
    return n;
}

/*
 * No pole inside (a, b): the compiled function is finite on a grid, and around every local
 * maximum of |f| on the grid (a pole sits between grid points) a refined search for the top
 * of |f| stays below 1e9. Endpoints may be singular (improper but fine for the callers).
 */
static int no_pole(double a, double b)
{
    enum { N = 400 };
    double *av = g_grid;
    double h = (b - a) / (double)N;
    int i, tried = 0;

    for (i = 1; i < N; i++) {
        double v = ex_eval(a + h * (double)i);
        if (!finite(v))
            return 0;
        av[i] = v < 0.0 ? -v : v;
    }
    av[0] = av[1];
    av[N] = av[N - 1];
    for (i = 1; i < N && tried < 24; i++) {
        double lo, hi;
        int k;
        if (!(av[i] >= av[i - 1] && av[i] >= av[i + 1]) || av[i] < 1e-3)
            continue;
        tried++;
        lo = a + h * (double)(i - 1);
        hi = a + h * (double)(i + 1);
        for (k = 0; k < 80; k++) {
            double m1 = lo + (hi - lo) / 3.0, m2 = hi - (hi - lo) / 3.0, f1 = ex_eval(m1), f2 = ex_eval(m2);
            if (!finite(f1) || !finite(f2))
                return 0;
            if (mx_fabs(f1) > 1e9 || mx_fabs(f2) > 1e9)
                return 0;
            if (mx_fabs(f1) < mx_fabs(f2))
                lo = m1;
            else
                hi = m2;
        }
    }
    return 1;
}

/* Simpson with n = 400 and 800 that must agree, and finite, moderate end values. */
static int simpson_ok(double a, double b, double *v)
{
    double fa = ex_eval(a), fb = ex_eval(b), s1, s2, d;
    if (!finite(fa) || !finite(fb) || mx_fabs(fa) > 1e9 || mx_fabs(fb) > 1e9)
        return 0;
    s1 = simpson(a, b, 400);
    s2 = simpson(a, b, 800);
    d = s1 - s2;
    if (d < 0.0)
        d = -d;
    if (!finite(s2) || d > 1e-5 * (1.0 + mx_fabs(s2)))
        return 0;
    *v = s2;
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
            if (!simpson_ok(a, b, value)) {
                fail_msg(r, "No closed form, and the numerical estimate is not reliable");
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
        if (!simpson_ok(a, b, value)) {
            fail_msg(r, "Limits do not evaluate, and the numerical estimate is not reliable");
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
            if (ex < 1000)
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
    {
        /* half a unit of the last typed decimal, so 0.501 is not taken for 1/2 */
        int places = 0, seen = 0;
        double tol = 0.5;
        for (p = text; *p != 0 && *p != 'E' && *p != 'e'; p++) {
            if (*p == '.')
                seen = 1;
            else if (seen && *p >= '0' && *p <= '9')
                places++;
        }
        while (places-- > 0)
            tol *= 0.1;
        if (!seen)
            tol = -1.0; /* no point typed: the relative default */
        line_pre_d(r, "Decimal: ", v);
        if (!ident_find_tol(v, digits, tol * 1.0000001, &id))
            id.kind = ID_NONE;
    }
    if (id.kind != ID_NONE) {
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
    double lo = -10.0, hi = 10.0, roots[6], dummy;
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
    n = root_scan(lo, hi, roots, 5);
    n = touch_roots(lo, hi, roots, n, 5);
    if (n == 0) {
        line_s(r, "No stationary points in the window.");
        return;
    }
    for (i = 0; i < n; i++) {
        double x = mx_fabs(roots[i]) < 1e-9 ? 0.0 : roots[i], y, s2;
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
    if (n >= 5)
        line_s(r, "(at most 5 points shown: narrow the window to see others)");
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

/* Both sides of a agree with the exact value v (so sqrt(x) at 0 is not "continuous"). */
static int two_sided_ok(eref f, double a, double v)
{
    double l, rr, tol = 1e-3 * (1.0 + mx_fabs(v));
    ex_compile(f);
    l = ex_eval(a - 1e-6);
    rr = ex_eval(a + 1e-6);
    return finite(l) && finite(rr) && mx_fabs(l - v) <= tol && mx_fabs(rr - v) <= tol;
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
                    if (!ex_error() && ex_const_value(val, &v) && two_sided_ok(f, a, v)) {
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
        if (inf) {
            /* at large |x| the three samples must settle, or grow steadily, to mean anything */
            double a0 = lv[0], a1 = lv[1], a2 = lv[2], d1 = mx_fabs(a1 - a0), d2 = mx_fabs(a2 - a1);
            double m0 = mx_fabs(a0), m1 = mx_fabs(a1), m2 = mx_fabs(a2);
            if (m2 > 2.0 && m2 > m1 && m1 > m0 && (a0 > 0.0) == (a2 > 0.0) && d2 >= 0.5 * d1) {
                line_s(r, a2 > 0.0 ? "limit = +infinity" : "limit = -infinity");
                return;
            }
            if (!(d2 <= 2e-3 * (1.0 + m2) && d2 <= d1)) {
                line_s(r, "No limit: the values do not settle as x grows.");
                return;
            }
        } else if (mx_fabs(lv[2]) > 1e5 || mx_fabs(rv[2]) > 1e5) {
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
            double s;
            if (!simpson_ok(pts[i], pts[i + 1], &s)) {
                fail_msg(r, "No closed form, and the numerical estimate is not reliable");
                return;
            }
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
    ex_compile(f);
    if (!no_pole(a, b)) {
        fail_msg(r, "Improper: undefined or unbounded on the interval");
        return;
    }
    F = ex_integrate(g);
    if (ex_error()) {
        ex_clear_error();
        ex_compile(g);
        if (!simpson_ok(a, b, &v)) {
            fail_msg(r, "No closed form, and the numerical estimate is not reliable");
            return;
        }
        v *= MX_PI;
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

/* ---- equations, roots, matrices -------------------------------------------------------- */

#define parse_equation ex_parse_eq

static int letter_of(const char *s)
{
    int i;
    for (i = 0; s != 0 && s[i] != '\0'; i++) {
        if (s[i] >= 'a' && s[i] <= 'z')
            return s[i] == 'e' ? 0 : s[i];
        if (s[i] >= 'A' && s[i] <= 'Z')
            return s[i] == 'E' ? 0 : s[i] + 32;
    }
    return 0;
}

static void lb_root_value(lb *b, const root *a)
{
    if (!finite(a->re) || !finite(a->im)) {
        lb_s(b, "?");
        return;
    }
    lb_d(b, a->re);
}

/* One line per root (a complex pair on one line with +-), exact where there is an exact form. */
static void print_roots(calc_result *r, const char *var, const rootlist *rl)
{
    int i;
    for (i = 0; i < rl->n; i++) {
        const root *a = &rl->r[i];
        lb b;
        int pair = i + 1 < rl->n && a->im < 0.0 && rl->r[i + 1].im == -a->im && rl->r[i + 1].re == a->re;
        const root *show = pair ? &rl->r[i + 1] : a;

        if (!new_line(r, &b))
            return;
        lb_s(&b, var);
        if (a->re_e >= 0 && (show->im_e == 0 || show->im_e >= 0)) {
            int complex_root = (show->im_e > 0) && (show->im != 0.0 || !finite(show->im));
            lb_s(&b, " = ");
            if (complex_root) {
                if (!ex_is_zero(show->re_e)) {
                    lb_e(&b, show->re_e);
                    lb_s(&b, pair ? " +- " : (show->im > 0.0 ? " + " : " - "));
                } else if (pair) {
                    lb_s(&b, "+-");
                }
                {
                    eref ie = show->im > 0.0 || pair ? show->im_e : ex_neg(show->im_e);
                    int plain = ex_is_one(ie) || (ex_type(ie) == T_NUM && ex_q(ie) == 1);
                    if (!ex_is_one(ie)) {
                        if (!plain)
                            lb_s(&b, "(");
                        lb_e(&b, ie);
                        if (!plain)
                            lb_s(&b, ")");
                    }
                }
                lb_s(&b, "i");
            } else {
                lb_e(&b, show->re_e);
                if (finite(show->re) && !(ex_type(show->re_e) == T_NUM && ex_q(show->re_e) == 1)) {
                    lb_s(&b, "  (~ ");
                    lb_d(&b, show->re);
                    lb_s(&b, ")");
                }
            }
        } else {
            lb_s(&b, " ~ ");
            if (show->im != 0.0) {
                lb_root_value(&b, show);
                lb_s(&b, pair ? " +- " : (show->im > 0.0 ? " + " : " - "));
                lb_d(&b, show->im < 0.0 ? -show->im : show->im);
                lb_s(&b, "i");
            } else {
                lb_root_value(&b, show);
            }
        }
        if (a->mult > 1) {
            lb_s(&b, a->mult == 2 ? "  (double root)" : "  (repeated)");
        }
        if (pair)
            i++;
    }
}

/* Factor a polynomial in one parameter (swap it to x, factor, swap back); -1 if that does not work. */
static eref factor_in_param(eref e, int letter)
{
    eref sw, f;
    if (ex_uses_x(e) || letter == 0)
        return -1;
    sw = ex_replace(e, ex_param(letter), ex_x());
    if (ex_error())
        return -1;
    f = ex_factor(sw);
    if (ex_error()) {
        ex_clear_error();
        return -1;
    }
    f = ex_replace(f, ex_x(), ex_param(letter));
    return ex_error() ? -1 : f;
}

static void op_roots(calc_result *r, const char *text, const char *pa)
{
    eref E = parse_equation(text);
    int letter = letter_of(pa), cnt = 0;
    rootlist rl;
    char var[4];
    int ok;
    lb b;

    if (ex_error()) {
        fail_err(r);
        return;
    }
    if (letter == 0) {
        if (!ex_uses_x(E)) {
            letter = first_param(E, &cnt);
            if (letter == 0) {
                fail_msg(r, "Nothing to solve for: use x or a letter");
                return;
            }
        } else {
            letter = 'x';
        }
    }
    var[0] = (char)letter;
    var[1] = '\0';
    if (letter == 'x') {
        ok = solve_roots(E, &rl);
    } else {
        ok = solve_for(E, letter, &rl);
    }
    if (ok) {
        spoly sp;
        if (letter == 'x' && sp_from_expr(E, &sp) && sp.deg >= 1) {
            if (sp.deg >= 2) {
                eref S = ex_tidy(ex_div(ex_neg(sp.c[sp.deg - 1]), sp.c[sp.deg]));
                eref P = ex_tidy(ex_div((sp.deg % 2 == 0) ? sp.c[0] : ex_neg(sp.c[0]), sp.c[sp.deg]));
                step_pre_e(r, "Sum of the roots = ", S);
                step_pre_e(r, "Product of the roots = ", P);
            }
            step_s(r, "Rational roots by the rational root theorem, then the quadratic formula.");
            if (sp.deg >= 3)
                step_s(r, "Roots of an irreducible cubic or higher factor are numerical (~).");
        }
        if (new_line(r, &b)) {
            lb_s(&b, rl.symbolic ? "Roots (in terms of the other letters):" : "Roots:");
        }
        print_roots(r, var, &rl);
        return;
    }
    if (ex_error() && ex_error() != ERR_UNSUP) {
        fail_err(r);
        return;
    }
    ex_clear_error();
    if (letter == 'x') {
        /* not a polynomial: look for real roots in a window */
        double roots[6];
        int n, i;
        ex_compile(E);
        n = root_scan(-10.0, 10.0, roots, 5);
        n = touch_roots(-10.0, 10.0, roots, n, 5);
        if (n == 0) {
            line_s(r, "No roots found in -10 to 10 (not a polynomial).");
            return;
        }
        line_s(r, "Not a polynomial: real roots in -10 to 10");
        for (i = 0; i < n; i++) {
            ident id;
            if (new_line(r, &b)) {
                lb_s(&b, "x = ");
                if (roots[i] != 0.0 && ident_find(roots[i], 9, &id)) {
                    eref X = id_expr(&id);
                    if (!ex_error()) {
                        lb_e(&b, X);
                        lb_s(&b, "  (~ ");
                        lb_d(&b, roots[i]);
                        lb_s(&b, ")");
                    }
                    ex_clear_error();
                } else {
                    lb_d(&b, roots[i]);
                }
            }
        }
        step_s(r, "Found by scanning for sign changes, then bisection.");
        return;
    }
    fail_msg(r, "Cannot solve that for a letter (only polynomials of degree up to 2 symbolically)");
}

/* "k < -2 or k > 2" from a sign chart, for where the condition has the sign `want`. */
static void chart_text(calc_result *r, const signchart *sc, int letter, int want)
{
    int i, any = 0;
    lb b;
    char name[2];
    name[0] = (char)letter;
    name[1] = '\0';
    for (i = 0; i <= sc->n; i++) {
        if (sc->sign[i] != want)
            continue;
        if (!new_line(r, &b))
            return;
        any = 1;
        if (sc->n == 0) {
            lb_s(&b, "true for every value of ");
            lb_s(&b, name);
            continue;
        }
        if (i > 0) {
            if (sc->exact[i - 1] >= 0)
                lb_e(&b, sc->exact[i - 1]);
            else
                lb_d(&b, sc->val[i - 1]);
            lb_s(&b, " < ");
        }
        lb_s(&b, name);
        if (i < sc->n) {
            lb_s(&b, " < ");
            if (sc->exact[i] >= 0)
                lb_e(&b, sc->exact[i]);
            else
                lb_d(&b, sc->val[i]);
        }
        if (i == 0 || i == sc->n) {
            /* a half line reads better as k < r or k > r */
            b.len = 0;
            b.buf[0] = '\0';
            lb_s(&b, name);
            lb_s(&b, i == 0 ? " < " : " > ");
            if (i == 0) {
                if (sc->exact[0] >= 0)
                    lb_e(&b, sc->exact[0]);
                else
                    lb_d(&b, sc->val[0]);
            } else {
                if (sc->exact[sc->n - 1] >= 0)
                    lb_e(&b, sc->exact[sc->n - 1]);
                else
                    lb_d(&b, sc->val[sc->n - 1]);
            }
        }
        if (i < sc->n || i == 0)
            ;
    }
    if (!any)
        line_s(r, "no value works");
}

static void op_related(calc_result *r, const char *text, const char *pa, const char *pb, int type)
{
    eref p = parse_equation(text), value = 0, cond, fc;
    int letter, cnt = 0, i;
    const char *why = "";
    lb b;

    if (ex_error()) {
        fail_err(r);
        return;
    }
    if (pa != 0 && pa[0] != '\0') {
        value = ex_parse(pa);
        if (ex_error()) {
            fail_err(r);
            return;
        }
    }
    if (type < 1 || type > REL_COUNT) {
        fail_msg(r, "Pick a relation, 1 to 13 (LEFT and RIGHT change it)");
        return;
    }
    if (!rel_condition(p, type, value, &cond, &why)) {
        if (ex_error())
            fail_err(r);
        else
            fail_msg(r, why);
        return;
    }
    if (new_line(r, &b)) {
        lb_s(&b, "Roots: ");
        lb_s(&b, rel_describe(type));
    }
    if (new_line(r, &b)) {
        lb_s(&b, type == 7 || type == 8 ? "Discriminant: " : "Condition: ");
        lb_e(&b, cond);
        if (type != 7 && type != 8)
            lb_s(&b, " = 0");
    }
    letter = letter_of(pb);
    if (letter == 0)
        letter = first_param(cond, &cnt);
    fc = type == 7 || type == 8 ? -1 : factor_in_param(cond, letter);
    if (fc >= 0 && fc != cond) {
        if (new_line(r, &b)) {
            lb_s(&b, "          = ");
            lb_e(&b, fc);
            lb_s(&b, " = 0");
        }
    }
    if (cond == 0) {
        line_s(r, "This holds for every value of the letters.");
        return;
    }
    if (letter == 0) {
        line_s(r, ex_type(cond) == T_NUM ? "This never holds." : "No letter to solve for.");
        return;
    }
    if (type == 7 || type == 8) {
        signchart sc;
        if (!sign_chart(cond, letter, &sc)) {
            fail_msg(r, "Needs a discriminant with numbers and one unknown letter");
            return;
        }
        {
            char name[2];
            name[0] = (char)letter;
            name[1] = '\0';
            if (new_line(r, &b)) {
                lb_s(&b, type == 7 ? "Two distinct real roots when:" : "No real roots when:");
            }
            chart_text(r, &sc, letter, type == 7 ? 1 : -1);
        }
        step_s(r, "Real roots need discriminant >= 0; distinct needs > 0; none needs < 0.");
        return;
    }
    {
        rootlist rl;
        char var[2];
        var[0] = (char)letter;
        var[1] = '\0';
        if (!solve_for(cond, letter, &rl)) {
            if (ex_error() && ex_error() != ERR_UNSUP) {
                fail_err(r);
                return;
            }
            ex_clear_error();
            if (ex_type(cond) == T_NUM)
                line_s(r, "This never holds.");
            else
                line_s(r, "Cannot solve that condition (too high a degree with letters).");
            return;
        }
        if (new_line(r, &b)) {
            lb_s(&b, "So:");
        }
        print_roots(r, var, &rl);
        /* the roots of the polynomial for each exact real value found */
        for (i = 0; i < rl.n && i < 3; i++) {
            const root *a = &rl.r[i];
            eref q, sub;
            rootlist r2;
            if (a->re_e < 0 || a->im != 0.0 || a->im_e != 0 || cnt > 1)
                continue;
            sub = ex_replace(p, ex_param(letter), a->re_e);
            if (ex_error()) {
                ex_clear_error();
                continue;
            }
            q = sub;
            if (solve_roots(q, &r2)) {
                int k;
                if (new_line(r, &b)) {
                    lb_s(&b, var);
                    lb_s(&b, " = ");
                    lb_e(&b, a->re_e);
                    lb_s(&b, ": x = ");
                    for (k = 0; k < r2.n; k++) {
                        if (k > 0)
                            lb_s(&b, ", ");
                        if (r2.r[k].re_e >= 0 && r2.r[k].im_e == 0)
                            lb_e(&b, r2.r[k].re_e);
                        else
                            lb_root_value(&b, &r2.r[k]);
                        if (r2.r[k].mult > 1)
                            lb_s(&b, " (double)");
                    }
                }
            } else {
                ex_clear_error();
            }
        }
        step_s(r, "Vieta: sum of roots = -b/a, product = c/a. The relation gives an equation in the letter.");
        step_s(r, "This assumes the leading coefficient is not 0.");
        step_s(r, "Solve that equation, then check the roots for each value.");
    }
}

const char *calc_relation_name(int type) { return rel_describe(type); }

int calc_is_matrix(int op) { return op >= OP_MDET && op <= OP_MEIG; }

static void print_matrix_rows(calc_result *r, const matrix *m)
{
    int i, j;
    for (i = 0; i < m->n; i++) {
        lb b;
        if (!new_line(r, &b))
            return;
        lb_s(&b, "[ ");
        for (j = 0; j < m->n; j++) {
            if (j > 0)
                lb_s(&b, ",  ");
            lb_e(&b, m->a[i][j]);
        }
        lb_s(&b, " ]");
    }
}

void calc_matrix(int op, int n, const char *const *cells, const char *unknown, calc_result *out)
{
    matrix m, adj;
    eref D, fc;
    int i, j, letter, cnt = 0, uses_x = 0;
    lb b;

    out->graphable = 0;
    out->ok = 1;
    out->nlines = 0;
    out->nsteps = 0;
    ex_reset();
    if (n < 2)
        n = 2;
    if (n > MAT_MAX)
        n = MAT_MAX;
    m.n = n;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            const char *s = cells[i * n + j];
            m.a[i][j] = (s == 0 || s[0] == '\0') ? 0 : ex_parse(s);
            if (ex_error()) {
                fail_err(out);
                return;
            }
        }
    if (op == OP_MEIG) {
        eref cp = mat_charpoly(&m);
        rootlist rl;
        if (ex_error()) {
            fail_err(out);
            return;
        }
        line_pre_e(out, "Characteristic polynomial: ", cp);
        line_s(out, "Eigenvalues (roots of it):");
        if (solve_roots(cp, &rl)) {
            print_roots(out, "L", &rl);
        } else {
            ex_clear_error();
            line_s(out, "Cannot solve it with letters in a matrix above 2 x 2.");
        }
        step_s(out, "Eigenvalues L solve det(A - L I) = 0.");
        return;
    }
    D = mat_det(&m);
    if (ex_error()) {
        fail_err(out);
        return;
    }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            if (ex_uses_x(m.a[i][j]))
                uses_x = 1;
    {
        int c2 = 0, l2 = 0;
        l2 = first_param(D, &c2);
        cnt = c2;
        letter = letter_of(unknown);
        if (letter == 0)
            letter = l2;
        if (letter == 0 && uses_x)
            letter = 'x';
    }
    line_pre_e(out, "det = ", D);
    fc = letter != 0 && letter != 'x' ? factor_in_param(D, letter) : -1;
    if (fc >= 0 && fc != D)
        line_pre_e(out, "    = ", fc);
    if (n == 2)
        step_s(out, "2 x 2: det = ad - bc.");
    else
        step_s(out, "Sum over every choice of one entry per row and column, with signs.");
    if (op == OP_MDET)
        return;
    if (op == OP_MSING) {
        rootlist rl;
        char var[2];
        if (D == 0) {
            line_s(out, "The determinant is 0 whatever the letters are: always singular.");
            return;
        }
        if (letter == 0) {
            line_s(out, ex_type(D) == T_NUM ? "Not singular (det is not 0)." : "Nothing to solve for.");
            return;
        }
        var[0] = (char)letter;
        var[1] = '\0';
        if (!solve_for(D, letter, &rl)) {
            if (ex_error() && ex_error() != ERR_UNSUP) {
                fail_err(out);
                return;
            }
            ex_clear_error();
            line_s(out, ex_type(D) == T_NUM ? "Never singular." : "Cannot solve det = 0 (degree too high with letters).");
            return;
        }
        if (cnt > 1)
            line_s(out, "With other letters present, the others stay symbols:");
        if (new_line(out, &b)) {
            lb_s(&b, "Singular exactly when det = 0, that is:");
        }
        print_roots(out, var, &rl);
        step_s(out, "A square matrix is singular (no inverse) exactly when its determinant is 0.");
        return;
    }
    /* inverse */
    if (D != 0 && !mat_adjugate(&m, &adj)) {
        fail_err(out);
        return;
    }
    if (D == 0) {
        line_s(out, "Singular: there is no inverse.");
        return;
    }
    if (ex_type(D) == T_NUM) {
        line_s(out, "Inverse:");
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++) {
                adj.a[i][j] = ex_tidy(ex_div(adj.a[i][j], D));
                if (ex_error()) {
                    fail_err(out);
                    return;
                }
            }
        print_matrix_rows(out, &adj);
    } else {
        rootlist rl;
        if (letter != 0 && solve_for(D, letter, &rl)) {
            char var[2];
            var[0] = (char)letter;
            var[1] = '\0';
            if (new_line(out, &b)) {
                lb_s(&b, "No inverse when det = 0:");
            }
            print_roots(out, var, &rl);
        } else {
            ex_clear_error();
        }
        line_pre_e(out, "Inverse = (1/det) times ", D == 0 ? 1 : (eref)1);
        out->nlines--; /* the label line above is replaced by a plain one */
        line_s(out, "Inverse = (1/det) times the adjugate:");
        print_matrix_rows(out, &adj);
    }
    step_s(out, "Inverse = adjugate / determinant; the adjugate is the transposed matrix of cofactors.");
}

const char *calc_op_name(int op)
{
    static const char *const names[OP_COUNT] = {"Differentiate", "Integrate",   "Definite integral", "Exact value",
                                                "Stationary pts", "Tangent/normal", "Limit",         "Series",
                                                "Area",           "Volume of rev.", "Expand",        "Factorise",
                                                "Partial fractions", "Simplify",    "Evaluate f(a)",
                                                "Solve / roots",  "Roots related", "Determinant", "Inverse",
                                                "Singular when...", "Eigenvalues"};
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
    case OP_ROOTS:
        return 2;
    case OP_RELATED:
        return 2 | 4 | 8;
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
    out->graphable = op != OP_EXACT && op != OP_RELATED && !calc_is_matrix(op);
    ex_reset();
    if (calc_is_matrix(op)) {
        fail_msg(out, "Use the matrix screen");
        return;
    }
    if (op == OP_ROOTS || op == OP_RELATED) {
        if (op == OP_ROOTS) {
            eref t = ex_parse_eq(expr);
            if (!ex_error() && first_param(t, 0) != 0)
                out->graphable = 0;
            ex_clear_error();
            op_roots(out, expr, pa);
        }
        else
            op_related(out, expr, pa, pb, n);
        if (out->nlines == 0)
            fail_msg(out, ex_error() ? "Cannot do that one" : "No result");
        return;
    }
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
    if (first_param(f, 0) != 0)
        out->graphable = 0;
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
