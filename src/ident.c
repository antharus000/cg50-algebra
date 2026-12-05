#include "ident.h"
#include "mathx.h"

#define E_CONST 2.71828182845904523536

static int32_t gcd32(int32_t a, int32_t b)
{
    if (a < 0)
        a = -a;
    if (b < 0)
        b = -b;
    while (b != 0) {
        int32_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

/* Decimal digits of |x|; 1 costs nothing because it is not written. */
static int dig(int32_t x)
{
    int d = 0;
    if (x < 0)
        x = -x;
    if (x == 1)
        return 0;
    if (x == 0)
        return 1;
    while (x > 0) {
        d++;
        x /= 10;
    }
    return d;
}

/*
 * Smallest-denominator fraction p/q (q <= maxq) within tol_abs of x, by continued
 * fractions. Returns 1 and sets *p, *q (sign in p), or 0.
 */
static int best_rat(double x, int32_t maxq, double tol_abs, int32_t *p, int32_t *q)
{
    double ax = x < 0.0 ? -x : x;
    double frac = ax;
    double h1 = 1.0, h0 = 0.0, k1 = 0.0, k0 = 1.0;
    int i;

    if (!(ax < 1e8))
        return 0;
    for (i = 0; i < 40; i++) {
        double a = (double)(int32_t)frac; /* frac < 1e8 here */
        double h = a * h1 + h0;
        double k = a * k1 + k0;
        double approx, err;

        if (k > (double)maxq || h > 2e9)
            return 0;
        h0 = h1;
        h1 = h;
        k0 = k1;
        k1 = k;
        approx = h / k;
        err = approx - ax;
        if (err < 0.0)
            err = -err;
        if (err <= tol_abs) {
            *p = (int32_t)h * (x < 0.0 ? -1 : 1);
            *q = (int32_t)k;
            return 1;
        }
        frac -= a;
        if (frac < 1e-12)
            return 0;
        frac = 1.0 / frac;
        if (!(frac < 1e8))
            return 0;
    }
    return 0;
}

static int squarefree(int32_t n)
{
    int32_t f;
    for (f = 2; f * f <= n; f++)
        if (n % (f * f) == 0)
            return 0;
    return 1;
}

/* Perfect powers up to 64 (a table: no integer multiply loop, which could leave MAC stale). */
static int perfect_power(int32_t n)
{
    static const uint8_t PP[] = {4, 8, 9, 16, 25, 27, 32, 36, 49, 64};
    unsigned i;
    for (i = 0; i < sizeof PP; i++)
        if (PP[i] == n)
            return 1;
    return 0;
}

static void offer(ident *best, int kind, int32_t p, int32_t q, int32_t n, int32_t r, int cost)
{
    if (best->kind == ID_NONE || cost < best->cost) {
        best->kind = kind;
        best->p = p;
        best->q = q;
        best->n = n;
        best->r = r;
        best->cost = cost;
    }
}

/* (p/q)^... helper: offer c = p/q times a constant form. */
static void try_scaled(ident *best, int kind, int32_t n, double v, double k, double tol_rel,
                       int32_t maxq, int penalty, int limit)
{
    int32_t p, q;
    double c = v / k;
    double ac = c < 0.0 ? -c : c;
    if (best_rat(c, maxq, tol_rel * ac, &p, &q) && p != 0) {
        int cost = dig(p) + dig(q) + dig(n) + penalty;
        if (cost <= limit)
            offer(best, kind, p, q, n, 1, cost);
    }
}

int ident_find(double v, int digits, ident *out)
{
    return ident_find_tol(v, digits, -1.0, out);
}

int ident_find_tol(double v, int digits, double abs_tol, ident *out)
{
    ident best;
    double tol_rel, av, v2;
    int limit;
    int32_t p, q, n, r, f;

    best.kind = ID_NONE;
    best.p = best.q = best.n = best.r = 0;
    best.cost = 0;
    if (digits < 3)
        digits = 3;
    if (digits > 12)
        digits = 12;
    limit = digits - 3;
    if (limit < 2)
        limit = 2; /* a short typed value like 2.5 or 1.41 may still be 5/2 or sqrt 2 */
    out->kind = ID_NONE;
    out->p = out->q = out->n = out->r = 0;
    out->cost = 0;
    if (v != v)
        return 0;
    av = v < 0.0 ? -v : v;
    if (av < 1e-6 || av > 1e6)
        return 0;
    {
        /* Half a unit in the last place, relative, worst case a leading 1. */
        double t = 5.0;
        int i;
        for (i = 0; i < digits; i++)
            t *= 0.1;
        tol_rel = t;
    }
    if (abs_tol > 0.0)
        tol_rel = abs_tol / av;

    /* Rational. */
    if (best_rat(v, 1000, tol_rel * av, &p, &q) && p != 0) {
        int cost = dig(p) + dig(q);
        if (cost == 0)
            cost = 1;
        if (cost <= limit)
            offer(&best, ID_RAT, p, q, 1, 1, cost);
    }

    /* (p/q) sqrt(n): v^2 = P/Q, so v = sqrt(P Q) / Q. */
    v2 = v * v;
    if (v2 < 1e6 && best_rat(v2, 144, 2.0 * tol_rel * v2, &p, &q)) {
        int32_t a = 1, b = 1, m = p, k = q;
        for (f = 2; f * f <= m; f++)
            while (m % (f * f) == 0) {
                m /= f * f;
                a *= f;
            }
        for (f = 2; f * f <= k; f++)
            while (k % (f * f) == 0) {
                k /= f * f;
                b *= f;
            }
        /* sqrt(p/q) = (a/b) sqrt(m/k) = a sqrt(m k) / (b k) */
        if ((double)m * (double)k < 1e6) {
            int32_t nn = m * k, num = a, den = b * k, g;
            for (f = 2; f * f <= nn; f++)
                while (nn % (f * f) == 0) {
                    nn /= f * f;
                    num *= f;
                }
            g = gcd32(num, den);
            num /= g;
            den /= g;
            if (nn >= 2) {
                int cost = dig(num) + dig(den) + dig(nn) + 1;
                if (cost <= limit)
                    offer(&best, ID_SURD, v < 0.0 ? -num : num, den, nn, 1, cost);
            }
        }
    }

    try_scaled(&best, ID_PI, 1, v, MX_PI, tol_rel, 60, 1, limit);
    try_scaled(&best, ID_PI2, 1, v, MX_PI * MX_PI, tol_rel, 60, 1, limit);
    try_scaled(&best, ID_E, 1, v, E_CONST, tol_rel, 60, 1, limit);

    /* (p/q) ln n */
    for (n = 2; n <= 64; n++) {
        if (perfect_power(n))
            continue;
        try_scaled(&best, ID_LN, n, v, mx_ln((double)n), tol_rel, 12, 2, limit);
    }

    /* e^(p/q) */
    if (v > 0.0 && av < 1e4 && av != 1.0) {
        double lv = mx_ln(v);
        double alv = lv < 0.0 ? -lv : lv;
        if (alv > 1e-9 && best_rat(lv, 12, tol_rel + 1e-15, &p, &q) && p != 0) {
            int cost = dig(p) + dig(q) + 2;
            if (cost <= limit)
                offer(&best, ID_EXP, p, q, 1, 1, cost);
        }
    }

    /* (p + q sqrt(n)) / r */
    for (n = 2; n <= 50; n++) {
        double sn;
        if (!squarefree(n))
            continue;
        sn = mx_sqrt((double)n);
        for (r = 1; r <= 12; r++) {
            int32_t qq;
            for (qq = -12; qq <= 12; qq++) {
                double est, rounded, d;
                int32_t pp;
                if (qq == 0)
                    continue;
                est = (double)r * v - (double)qq * sn;
                if (est > 1e4 || est < -1e4)
                    continue;
                pp = (int32_t)(est + (est < 0.0 ? -0.5 : 0.5));
                if (pp == 0)
                    continue;
                rounded = (double)pp;
                d = est - rounded;
                if (d < 0.0)
                    d = -d;
                if (d <= (double)r * tol_rel * av) {
                    int cost;
                    if (gcd32(gcd32(pp, qq), r) != 1)
                        continue;
                    cost = dig(pp) + dig(qq) + dig(n) + dig(r) + 2;
                    if (cost <= limit)
                        offer(&best, ID_SURD2, pp, qq, n, r, cost);
                }
            }
        }
    }

    *out = best;
    return best.kind != ID_NONE;
}

double ident_value(const ident *id)
{
    double c = id->q != 0 ? (double)id->p / (double)id->q : 0.0;
    switch (id->kind) {
    case ID_RAT:
        return c;
    case ID_SURD:
        return c * mx_sqrt((double)id->n);
    case ID_PI:
        return c * MX_PI;
    case ID_PI2:
        return c * MX_PI * MX_PI;
    case ID_E:
        return c * E_CONST;
    case ID_LN:
        return c * mx_ln((double)id->n);
    case ID_EXP:
        return mx_exp(c);
    case ID_SURD2:
        return ((double)id->p + (double)id->q * mx_sqrt((double)id->n)) / (double)id->r;
    default:
        return 0.0;
    }
}

static int put(char *out, int cap, int len, const char *s)
{
    while (*s != '\0' && len < cap - 1)
        out[len++] = *s++;
    out[len] = '\0';
    return len;
}

static int put_int(char *out, int cap, int len, int32_t x)
{
    char tmp[12];
    int t = 0;
    if (x < 0) {
        len = put(out, cap, len, "-");
        x = -x;
    }
    if (x == 0)
        tmp[t++] = '0';
    while (x > 0) {
        tmp[t++] = (char)('0' + x % 10);
        x /= 10;
    }
    while (t > 0) {
        char c[2];
        c[0] = tmp[--t];
        c[1] = '\0';
        len = put(out, cap, len, c);
    }
    return len;
}

/* "(p/q)*" prefix, omitted when the coefficient is 1; "-" alone for -1. */
static int put_coef(char *out, int cap, int len, int32_t p, int32_t q)
{
    if (p == 1 && q == 1)
        return len;
    if (p == -1 && q == 1)
        return put(out, cap, len, "-");
    if (q == 1) {
        len = put_int(out, cap, len, p);
        return put(out, cap, len, "*");
    }
    len = put(out, cap, len, "(");
    len = put_int(out, cap, len, p);
    len = put(out, cap, len, "/");
    len = put_int(out, cap, len, q);
    return put(out, cap, len, ")*");
}

int ident_ascii(const ident *id, char *out, int cap)
{
    int len = 0;
    out[0] = '\0';
    switch (id->kind) {
    case ID_RAT:
        len = put_int(out, cap, len, id->p);
        if (id->q != 1) {
            len = put(out, cap, len, "/");
            len = put_int(out, cap, len, id->q);
        }
        break;
    case ID_SURD:
        len = put_coef(out, cap, len, id->p, id->q);
        len = put(out, cap, len, "sqrt(");
        len = put_int(out, cap, len, id->n);
        len = put(out, cap, len, ")");
        break;
    case ID_PI:
        len = put_coef(out, cap, len, id->p, id->q);
        len = put(out, cap, len, "pi");
        break;
    case ID_PI2:
        len = put_coef(out, cap, len, id->p, id->q);
        len = put(out, cap, len, "pi^2");
        break;
    case ID_E:
        len = put_coef(out, cap, len, id->p, id->q);
        len = put(out, cap, len, "e");
        break;
    case ID_LN:
        len = put_coef(out, cap, len, id->p, id->q);
        len = put(out, cap, len, "ln(");
        len = put_int(out, cap, len, id->n);
        len = put(out, cap, len, ")");
        break;
    case ID_EXP:
        len = put(out, cap, len, "e^(");
        len = put_int(out, cap, len, id->p);
        if (id->q != 1) {
            len = put(out, cap, len, "/");
            len = put_int(out, cap, len, id->q);
        }
        len = put(out, cap, len, ")");
        break;
    case ID_SURD2:
        len = put(out, cap, len, "(");
        len = put_int(out, cap, len, id->p);
        len = put(out, cap, len, id->q < 0 ? "-" : "+");
        if (id->q != 1 && id->q != -1)
            len = put_int(out, cap, len, id->q < 0 ? -id->q : id->q);
        len = put(out, cap, len, "sqrt(");
        len = put_int(out, cap, len, id->n);
        len = put(out, cap, len, "))");
        if (id->r != 1) {
            len = put(out, cap, len, "/");
            len = put_int(out, cap, len, id->r);
        }
        break;
    default:
        break;
    }
    return len;
}
