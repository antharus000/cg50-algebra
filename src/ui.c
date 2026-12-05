#include "ui.h"

#include <fxcg/keyboard.h>

#include "calc.h"
#include "expr.h"
#include "gfx.h"
#include "mathx.h"
#include "rational.h"
#include "solve.h"

/*
 * The algebra add-in's screens: a menu of tools, an input form (the expression and the
 * tool's numbers), the result with a working-out view, and a graph. Every GetKey return
 * redraws the whole screen from the state below, so a MENU trip (key 0) needs nothing
 * special. Slow work (the maths, the curve samples) runs when its inputs change and is
 * kept; a redraw only draws. Big state is static, never on the stack.
 */

/* ---- Layout (tests/mock/mock.c relies on these) ---------------------- */

#define HEADER_H 22
#define BODY_Y 24
#define LINE_H 16
#define BODY_ROWS 10
#define BODY_COLS 42
#define TEXT_X 2
#define SCROLL_X 381
#define SCROLL_W 3
#define TABS_Y 192
#define TABS_H 24
#define TAB_W 64
#define TAB_COUNT 6
#define HINT_ROW 9

#define COL_BG GFX_RGB(255, 255, 255)
#define COL_TEXT GFX_RGB(24, 28, 36)
#define COL_HINT GFX_RGB(88, 96, 108)
#define COL_HEADER GFX_RGB(31, 95, 191)
#define COL_HEADER_TEXT GFX_RGB(255, 255, 255)
#define COL_BLUE GFX_RGB(16, 76, 168)
#define COL_RED GFX_RGB(184, 28, 28)
#define COL_GREEN GFX_RGB(20, 140, 60)
#define COL_ACTIVE GFX_RGB(220, 234, 251)
#define COL_TRACK GFX_RGB(222, 226, 232)
#define COL_AXIS GFX_RGB(170, 176, 186)

/* ---- The tools ------------------------------------------------------- */

/* Menu order: calculus, then algebra, then numbers. */
static const int MENU_OPS[] = {OP_DIFF,    OP_INTEG,   OP_DEFINT, OP_AREA,  OP_VOLUME, OP_TANGENT, OP_STAT,
                               OP_LIMIT,   OP_SERIES,  OP_ROOTS,  OP_RELATED, OP_MDET, OP_MINV,   OP_MSING,
                               OP_MEIG,    OP_EVAL,    OP_EXACT,  OP_EXPAND, OP_FACTOR, OP_PFRAC, OP_SIMPLIFY};
#define MENU_COUNT ((int)(sizeof MENU_OPS / sizeof MENU_OPS[0]))

enum { FLD_EXPR, FLD_EXPR2, FLD_A, FLD_B, FLD_N, FLD_COUNT };
#define FIELD_MAX 64
#define FIELD_COLS 33 /* visible characters of a field */
#define LABEL_COLS 9

typedef struct {
    char text[FIELD_MAX];
    int len;
    int cur;
    int off;
} field;

typedef struct {
    int field;
    const char *label;
} form_row;

/* ---- State ----------------------------------------------------------- */

typedef enum { SCR_MENU, SCR_INPUT, SCR_MATRIX, SCR_RESULT, SCR_STEPS, SCR_GRAPH } screen_id;

static screen_id g_screen;
static int g_menu_sel;
static int g_menu_top;
static int g_op;
static field g_field[FLD_COUNT];
static int g_active;
static calc_result g_res;
static int g_scroll_res;
static int g_scroll_steps;
static int g_busy; /* a slow step is running: the header says so */
static field g_cell[16]; /* matrix entries, row * 4 + column; the top left g_mn x g_mn are used */
static int g_mn = 2;
static int g_mact;
static void draw_screen(void);

/* ---- Fields ---------------------------------------------------------- */

static void field_set(field *f, const char *s)
{
    int n = 0;
    while (s[n] != '\0' && n < FIELD_MAX - 1) {
        f->text[n] = s[n];
        n++;
    }
    f->text[n] = '\0';
    f->len = n;
    f->cur = n;
    f->off = 0;
}

static void field_insert(field *f, const char *s)
{
    int n = 0, i;
    while (s[n] != '\0')
        n++;
    if (f->len + n >= FIELD_MAX)
        return;
    for (i = f->len; i >= f->cur; i--)
        f->text[i + n] = f->text[i];
    for (i = 0; i < n; i++)
        f->text[f->cur + i] = s[i];
    f->len += n;
    f->cur += n;
}

static void field_delete(field *f)
{
    int i;
    if (f->cur == 0)
        return;
    for (i = f->cur; i <= f->len; i++)
        f->text[i - 1] = f->text[i];
    f->len--;
    f->cur--;
}

/* Keeps the cursor inside the visible window. */
static void field_scroll(field *f)
{
    if (f->cur < f->off)
        f->off = f->cur;
    if (f->cur > f->off + FIELD_COLS - 1)
        f->off = f->cur - (FIELD_COLS - 1);
    if (f->off < 0)
        f->off = 0;
}

static int field_int(const field *f, int def)
{
    int v = 0, i, any = 0;
    for (i = 0; i < f->len; i++)
        if (f->text[i] >= '0' && f->text[i] <= '9') {
            v = v * 10 + (f->text[i] - '0');
            any = 1;
            if (v > 99)
                v = 99;
        }
    return any ? v : def;
}

static const char *const LETTERS[26] = {"a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k", "l", "m",
                                        "n", "o", "p", "q", "r", "s", "t", "u", "v", "w", "x", "y", "z"};

/* The text a calculator key types, or 0 if the key types nothing. */
static const char *key_text(int key)
{
    switch (key) {
    case KEY_CHAR_0:
        return "0";
    case KEY_CHAR_1:
        return "1";
    case KEY_CHAR_2:
        return "2";
    case KEY_CHAR_3:
        return "3";
    case KEY_CHAR_4:
        return "4";
    case KEY_CHAR_5:
        return "5";
    case KEY_CHAR_6:
        return "6";
    case KEY_CHAR_7:
        return "7";
    case KEY_CHAR_8:
        return "8";
    case KEY_CHAR_9:
        return "9";
    case KEY_CHAR_DP:
        return ".";
    case KEY_CHAR_PLUS:
        return "+";
    case KEY_CHAR_MINUS:
    case KEY_CHAR_PMINUS:
        return "-";
    case KEY_CHAR_MULT:
        return "*";
    case KEY_CHAR_DIV:
    case KEY_CHAR_FRAC:
        return "/";
    case KEY_CHAR_POW:
        return "^";
    case KEY_CHAR_SQUARE:
        return "^2";
    case KEY_CHAR_RECIP:
        return "^(-1)";
    case KEY_CHAR_LPAR:
        return "(";
    case KEY_CHAR_RPAR:
        return ")";
    case KEY_CHAR_X:
    case KEY_CHAR_LOWER_X:
    case KEY_CTRL_XTT:
        return "x";
    case KEY_CHAR_E:
    case KEY_CHAR_LOWER_E:
        return "e";
    case KEY_CHAR_PI:
        return "\x82";
    case KEY_CHAR_ROOT:
        return "\x80(";
    case KEY_CHAR_SIN:
        return "sin(";
    case KEY_CHAR_COS:
        return "cos(";
    case KEY_CHAR_TAN:
        return "tan(";
    case KEY_CHAR_ASIN:
        return "asin(";
    case KEY_CHAR_ACOS:
        return "acos(";
    case KEY_CHAR_ATAN:
        return "atan(";
    case KEY_CHAR_LN:
        return "ln(";
    case KEY_CHAR_LOG:
        return "log(";
    case KEY_CHAR_EXPN:
        return "e^(";
    case KEY_CHAR_EXPN10:
        return "10^(";
    case KEY_CHAR_I:
    case KEY_CHAR_LOWER_I:
        return "i";
    case KEY_CHAR_N:
    case KEY_CHAR_LOWER_N:
        return "n";
    case KEY_CHAR_F:
    case KEY_CHAR_LOWER_F:
        return "f";
    case KEY_CHAR_EQUAL:
        return "=";
    default:
        break;
    }
    /* every other letter is a parameter */
    if (key >= 'A' && key <= 'Z')
        return LETTERS[key - 'A'];
    if (key >= 'a' && key <= 'z')
        return LETTERS[key - 'a'];
    return 0;
}

/* Extra inserts on the function keys of the input screen. */
static const char *const FKEY_TEXT[6] = {"asin(", "acos(", "atan(", "abs(", "e", "inf"};

/* ---- The form of each tool ------------------------------------------- */

static int build_form(int op, form_row rows[4])
{
    int n = 0, in = calc_op_inputs(op);
    rows[n].field = FLD_EXPR;
    rows[n++].label = op == OP_EXACT ? "decimal" : (op == OP_ROOTS ? "equation" : (op == OP_RELATED ? "poly" : "f(x) ="));
    if (in & 1) {
        rows[n].field = FLD_EXPR2;
        rows[n++].label = "g(x) =";
    }
    if (in & 2) {
        rows[n].field = FLD_A;
        rows[n++].label = op == OP_ROOTS ? "unknown" : (op == OP_RELATED ? "value" : (op == OP_DEFINT || op == OP_AREA || op == OP_VOLUME)
                              ? "from"
                              : (op == OP_STAT ? "low" : (op == OP_LIMIT ? "x ->" : (op == OP_SERIES ? "about" : "x ="))));
    }
    if (in & 4) {
        rows[n].field = FLD_B;
        rows[n++].label = op == OP_RELATED ? "find" : (op == OP_STAT ? "high" : "to");
    }
    if (in & 8) {
        rows[n].field = FLD_N;
        rows[n++].label = op == OP_DIFF ? "order" : (op == OP_RELATED ? "relation" : "terms");
    }
    return n;
}

static void open_matrix(void);

static void open_op(int op)
{
    g_op = op;
    if (calc_is_matrix(op)) {
        open_matrix();
        return;
    }
    field_set(&g_field[FLD_EXPR2], "");
    field_set(&g_field[FLD_A], "");
    field_set(&g_field[FLD_B], "");
    field_set(&g_field[FLD_N], "");
    switch (op) {
    case OP_DIFF:
        field_set(&g_field[FLD_N], "1");
        break;
    case OP_DEFINT:
    case OP_AREA:
    case OP_VOLUME:
        field_set(&g_field[FLD_A], "0");
        field_set(&g_field[FLD_B], "1");
        break;
    case OP_STAT:
        field_set(&g_field[FLD_A], "-10");
        field_set(&g_field[FLD_B], "10");
        break;
    case OP_LIMIT:
        field_set(&g_field[FLD_A], "0");
        break;
    case OP_SERIES:
        field_set(&g_field[FLD_A], "0");
        field_set(&g_field[FLD_N], "5");
        break;
    case OP_TANGENT:
    case OP_EVAL:
        field_set(&g_field[FLD_A], "1");
        break;
    case OP_RELATED:
        field_set(&g_field[FLD_N], "6");
        break;
    default:
        break;
    }
    g_active = 0;
    g_screen = SCR_INPUT;
}

/* ---- Wrapped text ---------------------------------------------------- */

#define MAX_LINES 80

typedef struct {
    const char *text;
    unsigned short len;
} doc_line;

static doc_line g_lines[MAX_LINES];
static int g_line_count;

static void doc_push(const char *text, int len)
{
    if (g_line_count < MAX_LINES) {
        g_lines[g_line_count].text = text;
        g_lines[g_line_count].len = (unsigned short)len;
        g_line_count++;
    }
}

/* Appends one logical line, wrapping at the last space within BODY_COLS. */
static void doc_add(const char *line)
{
    int left = 0;
    while (line[left] != '\0')
        left++;
    while (left > BODY_COLS) {
        int take = BODY_COLS, skip = 0, j;
        for (j = BODY_COLS; j > 0; j--)
            if (line[j] == ' ') {
                take = j;
                skip = 1;
                break;
            }
        doc_push(line, take);
        line += take + skip;
        left -= take + skip;
    }
    doc_push(line, left);
}

/* ---- Drawing --------------------------------------------------------- */

static int row_y(int row)
{
    return BODY_Y + row * LINE_H;
}

static void draw_header(const char *title)
{
    gfx_rect(0, 0, GFX_W, HEADER_H, COL_HEADER);
    gfx_str(TEXT_X + 2, (HEADER_H - GFX_CHAR_H) / 2, title, COL_HEADER_TEXT);
    if (g_busy)
        gfx_str(GFX_W - 11 * GFX_CHAR_W - 4, (HEADER_H - GFX_CHAR_H) / 2, "Working...", COL_HEADER_TEXT);
    else if (gfx_shift_on())
        gfx_str(GFX_W - 6 * GFX_CHAR_W - 4, (HEADER_H - GFX_CHAR_H) / 2, "SHIFT", COL_HEADER_TEXT);
}

/* Labels may be 0 for an empty tab. */
static void draw_tabs(const char *const labels[TAB_COUNT])
{
    int i;

    for (i = 0; i < TAB_COUNT; i++) {
        const char *label = labels[i];
        int x = i * TAB_W, len = 0;

        if (label == 0)
            continue;
        while (label[len] != '\0')
            len++;
        gfx_rect(x + 2, TABS_Y, TAB_W - 4, 1, COL_HEADER);
        gfx_rect(x + 1, TABS_Y + 1, TAB_W - 2, TABS_H - 1, COL_HEADER);
        gfx_text(x + (TAB_W - len * GFX_CHAR_W) / 2, TABS_Y + (TABS_H - GFX_CHAR_H) / 2, label, len, COL_HEADER_TEXT);
    }
}

static void draw_doc(int *scroll, unsigned short color)
{
    int max_scroll = g_line_count > BODY_ROWS ? g_line_count - BODY_ROWS : 0;
    int row;

    if (*scroll > max_scroll)
        *scroll = max_scroll;
    if (*scroll < 0)
        *scroll = 0;
    for (row = 0; row < BODY_ROWS && *scroll + row < g_line_count; row++)
        gfx_text(TEXT_X, row_y(row), g_lines[*scroll + row].text, g_lines[*scroll + row].len, color);
    if (max_scroll > 0) {
        int track = BODY_ROWS * LINE_H;
        int thumb = track * BODY_ROWS / g_line_count;

        if (thumb < 8)
            thumb = 8;
        gfx_rect(SCROLL_X, BODY_Y, SCROLL_W, track, COL_TRACK);
        gfx_rect(SCROLL_X, BODY_Y + (track - thumb) * *scroll / max_scroll, SCROLL_W, thumb, COL_BLUE);
    }
}

static void draw_menu(void)
{
    static const char *const tabs[TAB_COUNT] = {"OPEN", 0, 0, 0, 0, 0};
    int i;

    draw_header("Algebra");
    if (g_menu_sel < g_menu_top)
        g_menu_top = g_menu_sel;
    if (g_menu_sel > g_menu_top + BODY_ROWS - 1)
        g_menu_top = g_menu_sel - (BODY_ROWS - 1);
    for (i = 0; i < BODY_ROWS && g_menu_top + i < MENU_COUNT; i++) {
        int k = g_menu_top + i;
        if (k == g_menu_sel)
            gfx_rect(0, row_y(i), GFX_W, LINE_H, COL_ACTIVE);
        gfx_str(TEXT_X, row_y(i), calc_op_name(MENU_OPS[k]), COL_TEXT);
    }
    if (MENU_COUNT > BODY_ROWS) {
        int track = BODY_ROWS * LINE_H;
        int thumb = track * BODY_ROWS / MENU_COUNT;
        int span = MENU_COUNT - BODY_ROWS;
        gfx_rect(SCROLL_X, BODY_Y, SCROLL_W, track, COL_TRACK);
        gfx_rect(SCROLL_X, BODY_Y + (track - thumb) * g_menu_top / span, SCROLL_W, thumb, COL_BLUE);
    }
    draw_tabs(tabs);
}

static int name_len(const char *s)
{
    int n = 0;
    while (s[n] != '\0' && n < BODY_COLS)
        n++;
    return n;
}

static void draw_input(void)
{
    static const char *const tabs[TAB_COUNT] = {"asin", "acos", "atan", "abs", "e", "inf"};
    form_row rows[4];
    int n = build_form(g_op, rows), i;

    draw_header(calc_op_name(g_op));
    for (i = 0; i < n; i++) {
        field *f = &g_field[rows[i].field];
        int y = row_y(1 + 2 * i), x0 = TEXT_X + LABEL_COLS * GFX_CHAR_W, vis, cx;

        if (i == g_active)
            gfx_rect(0, y - 1, GFX_W, LINE_H + 1, COL_ACTIVE);
        gfx_str(TEXT_X, y, rows[i].label, COL_HINT);
        if (i == g_active)
            field_scroll(f);
        else
            f->off = 0;
        vis = f->len - f->off;
        if (vis > FIELD_COLS)
            vis = FIELD_COLS;
        gfx_text(x0, y, f->text + f->off, vis, COL_TEXT);
        if (f->off > 0)
            gfx_str(x0 - GFX_CHAR_W, y, "<", COL_RED);
        if (f->off + FIELD_COLS < f->len)
            gfx_str(x0 + FIELD_COLS * GFX_CHAR_W, y, ">", COL_RED);
        if (i == g_active) {
            cx = x0 + (f->cur - f->off) * GFX_CHAR_W;
            gfx_rect(cx, y, 2, GFX_CHAR_H, COL_RED);
        }
    }
    if (g_op == OP_RELATED) {
        int type = field_int(&g_field[FLD_N], 6);
        gfx_text(TEXT_X, row_y(HINT_ROW - 1), calc_relation_name(type), name_len(calc_relation_name(type)), COL_BLUE);
        gfx_str(TEXT_X, row_y(HINT_ROW), "LEFT/RIGHT on relation: change it", COL_HINT);
    } else {
        gfx_str(TEXT_X, row_y(HINT_ROW), "EXE calculates. UP/DOWN field. AC clears.", COL_HINT);
    }
    draw_tabs(tabs);
}

static void load_result_doc(void)
{
    int i;
    g_line_count = 0;
    for (i = 0; i < g_res.nlines; i++)
        doc_add(g_res.line[i]);
}

static void draw_result(void)
{
    static const char *const tabs_ok[TAB_COUNT] = {"STEPS", "GRAPH", 0, 0, 0, "BACK"};
    static const char *const tabs_nog[TAB_COUNT] = {"STEPS", 0, 0, 0, 0, "BACK"};
    static const char *const tabs_no[TAB_COUNT] = {0, 0, 0, 0, 0, "BACK"};

    draw_header(calc_op_name(g_op));
    load_result_doc();
    draw_doc(&g_scroll_res, g_res.ok ? COL_TEXT : COL_RED);
    draw_tabs(g_res.ok ? (g_res.graphable ? tabs_ok : tabs_nog) : tabs_no);
}

static void draw_steps(void)
{
    static const char *const tabs[TAB_COUNT] = {0, 0, 0, 0, 0, "BACK"};
    int i;

    draw_header("Working");
    g_line_count = 0;
    for (i = 0; i < g_res.nsteps; i++)
        doc_add(g_res.step[i]);
    draw_doc(&g_scroll_steps, COL_TEXT);
    draw_tabs(tabs);
}

/* ---- Graph ----------------------------------------------------------- */

#define GW GFX_W
#define GH (BODY_ROWS * LINE_H)
#define NCURVE 3
#define NOPIX (-30000)

static double g_x0, g_x1, g_y0, g_y1;
static short g_py[NCURVE][GW]; /* pixel row of each curve at each column, or -1 */
static int g_ncurve;

static int finite_d(double v)
{
    return v == v && v - v == 0.0;
}

static void graph_window(void)
{
    double a, b;
    g_x0 = -5.0;
    g_x1 = 5.0;
    if (g_op == OP_DEFINT || g_op == OP_AREA || g_op == OP_VOLUME || g_op == OP_STAT) {
        ex_clear_error();
        {
            eref ea = ex_parse(g_field[FLD_A].text), eb = ex_parse(g_field[FLD_B].text);
            if (!ex_error() && !ex_has_x(ea) && !ex_has_x(eb) && ex_const_value(ea, &a) && ex_const_value(eb, &b) &&
                b > a) {
                double m = 0.15 * (b - a);
                g_x0 = a - m;
                g_x1 = b + m;
            }
        }
    } else if (g_op == OP_TANGENT || g_op == OP_EVAL || g_op == OP_LIMIT || g_op == OP_SERIES) {
        eref ea = ex_parse(g_field[FLD_A].text);
        if (!ex_error() && !ex_has_x(ea) && ex_const_value(ea, &a)) {
            g_x0 = a - 4.0;
            g_x1 = a + 4.0;
        }
    }
    ex_clear_error();
}

/* Samples the curves over the current x window. fit: also choose the y window from f. */
static void graph_sample(int fit)
{
    eref f, curve[NCURVE];
    int k, col, nf = 0;
    double dx;

    ex_reset();
    g_ncurve = 0;
    f = ex_parse_eq(g_field[FLD_EXPR].text);
    if (ex_error() || g_op == OP_EXACT) {
        return;
    }
    curve[nf++] = f;
    if (g_op == OP_DIFF) {
        eref d = ex_diff(f);
        if (!ex_error())
            curve[nf++] = d;
        ex_clear_error();
    } else if (g_op == OP_INTEG) {
        eref F = ex_integrate(f);
        if (!ex_error())
            curve[nf++] = F;
        ex_clear_error();
    }
    g_ncurve = nf;
    dx = (g_x1 - g_x0) / (double)(GW - 1);
    if (fit) {
        double lo = 1e300, hi = -1e300;
        ex_compile(curve[0]);
        for (col = 0; col < GW; col++) {
            double v = ex_eval(g_x0 + dx * (double)col);
            if (finite_d(v) && v > -100.0 && v < 100.0) {
                if (v < lo)
                    lo = v;
                if (v > hi)
                    hi = v;
            }
        }
        if (lo > hi) {
            lo = -5.0;
            hi = 5.0;
        }
        if (hi - lo < 1e-6) {
            lo -= 1.0;
            hi += 1.0;
        }
        g_y0 = lo - 0.1 * (hi - lo);
        g_y1 = hi + 0.1 * (hi - lo);
    }
    for (k = 0; k < nf; k++) {
        ex_compile(curve[k]);
        for (col = 0; col < GW; col++) {
            double v = ex_eval(g_x0 + dx * (double)col);
            if (!finite_d(v) || v > g_y1 + 10.0 * (g_y1 - g_y0) || v < g_y0 - 10.0 * (g_y1 - g_y0)) {
                g_py[k][col] = NOPIX;
            } else {
                double py = (g_y1 - v) / (g_y1 - g_y0) * (double)(GH - 1);
                if (py < -2000.0)
                    py = -2000.0;
                if (py > 4000.0)
                    py = 4000.0;
                g_py[k][col] = (short)py;
            }
        }
    }
}

static void graph_resample(int fit)
{
    g_busy = 1;
    draw_screen();
    graph_sample(fit);
    g_busy = 0;
}

static void graph_reset(void)
{
    graph_window();
    graph_resample(1);
}

static void draw_graph(void)
{
    static const char *const tabs[TAB_COUNT] = {"RESET", 0, 0, 0, 0, "BACK"};
    static const unsigned short colors[NCURVE] = {COL_BLUE, COL_RED, COL_GREEN};
    const char *const names[NCURVE] = {"f", g_op == OP_DIFF ? "f'" : "F", "F"};
    char buf[RAT_DEC_BUF + 2];
    int k, col, zx, zy;

    draw_header("Graph");
    zx = -1;
    zy = -1;
    if (g_x0 < 0.0 && g_x1 > 0.0)
        zx = (int)((0.0 - g_x0) / (g_x1 - g_x0) * (double)(GW - 1));
    if (g_y0 < 0.0 && g_y1 > 0.0)
        zy = (int)((g_y1 - 0.0) / (g_y1 - g_y0) * (double)(GH - 1));
    if (zx >= 0)
        gfx_rect(zx, BODY_Y, 1, GH, COL_AXIS);
    if (zy >= 0)
        gfx_rect(0, BODY_Y + zy, GW, 1, COL_AXIS);
    for (k = 0; k < g_ncurve; k++) {
        int prev = NOPIX;
        for (col = 0; col < GW; col++) {
            int py = g_py[k][col];
            if (py == NOPIX) {
                prev = NOPIX;
                continue;
            }
            if (prev != NOPIX && py - prev < 3 * GH && prev - py < 3 * GH) {
                int lo = prev < py ? prev : py, hi = prev < py ? py : prev;
                if (lo < 0)
                    lo = 0;
                if (hi > GH - 1)
                    hi = GH - 1;
                if (lo <= hi)
                    gfx_rect(col, BODY_Y + lo, 2, hi - lo + 2, colors[k]);
            } else if (py >= 0 && py < GH) {
                gfx_rect(col, BODY_Y + py, 2, 2, colors[k]);
            }
            prev = py;
        }
    }
    for (k = 0; k < g_ncurve; k++)
        gfx_str(TEXT_X + 2 + k * 40, BODY_Y + 2, names[k], colors[k]);
    /* the window's corners */
    if (rat_double_dec_str(g_x0 < 0.0 ? -g_x0 : g_x0, 4, buf)) {
        int x = TEXT_X;
        if (g_x0 < 0.0) {
            gfx_str(x, BODY_Y + GH - GFX_CHAR_H - 1, "-", COL_HINT);
            x += GFX_CHAR_W;
        }
        gfx_str(x, BODY_Y + GH - GFX_CHAR_H - 1, buf, COL_HINT);
    }
    if (rat_double_dec_str(g_x1 < 0.0 ? -g_x1 : g_x1, 4, buf)) {
        int len = 0, x;
        while (buf[len] != '\0')
            len++;
        x = GW - (len + (g_x1 < 0.0 ? 1 : 0)) * GFX_CHAR_W - 8;
        if (g_x1 < 0.0) {
            gfx_str(x, BODY_Y + GH - GFX_CHAR_H - 1, "-", COL_HINT);
            x += GFX_CHAR_W;
        }
        gfx_str(x, BODY_Y + GH - GFX_CHAR_H - 1, buf, COL_HINT);
    }
    draw_tabs(tabs);
}

/* ---- Matrix ---------------------------------------------------------- */

static void open_matrix(void)
{
    int i;
    g_active = 0;
    if (g_mn < 2)
        g_mn = 2;
    if (g_mact >= g_mn * 4)
        g_mact = 0;
    for (i = 0; i < 16; i++)
        if (g_cell[i].len == 0 && g_cell[i].text[0] == '\0')
            field_set(&g_cell[i], "");
    g_screen = SCR_MATRIX;
}

static void draw_matrix(void)
{
    static const char *const tabs[TAB_COUNT] = {"2x2", "3x3", "4x4", 0, "CLEAR", "BACK"};
    int n = g_mn, r, c, cw = 368 / n, rh = 26;
    field *f = &g_cell[g_mact];
    char label[8];
    int x0, vis, cx;

    draw_header(calc_op_name(g_op));
    for (r = 0; r < n; r++)
        for (c = 0; c < n; c++) {
            int idx = r * 4 + c, x = 8 + c * cw, y = BODY_Y + 4 + r * rh, cols = (cw - 8) / GFX_CHAR_W, len = g_cell[idx].len;
            if (idx == g_mact)
                gfx_rect(x, y, cw - 4, rh - 4, COL_ACTIVE);
            else
                gfx_rect(x, y + rh - 5, cw - 4, 1, COL_TRACK);
            if (len > cols)
                len = cols;
            gfx_text(x + 2, y + 3, g_cell[idx].text, len, COL_TEXT);
        }
    label[0] = '[';
    label[1] = (char)('1' + g_mact / 4);
    label[2] = ',';
    label[3] = (char)('1' + g_mact % 4);
    label[4] = ']';
    label[5] = '\0';
    gfx_rect(0, row_y(7) + 6, GFX_W, LINE_H + 1, COL_ACTIVE);
    gfx_str(TEXT_X, row_y(7) + 6, label, COL_HINT);
    x0 = TEXT_X + 7 * GFX_CHAR_W;
    field_scroll(f);
    vis = f->len - f->off;
    if (vis > FIELD_COLS)
        vis = FIELD_COLS;
    gfx_text(x0, row_y(7) + 6, f->text + f->off, vis, COL_TEXT);
    cx = x0 + (f->cur - f->off) * GFX_CHAR_W;
    gfx_rect(cx, row_y(7) + 6, 2, GFX_CHAR_H, COL_RED);
    gfx_str(TEXT_X, row_y(HINT_ROW), "Letters are unknowns. EXE calculates.", COL_HINT);
    draw_tabs(tabs);
}

static void run_matrix(void)
{
    const char *cells[16];
    int n = g_mn, r, c;
    for (r = 0; r < n; r++)
        for (c = 0; c < n; c++)
            cells[r * n + c] = g_cell[r * 4 + c].text;
    g_busy = 1;
    draw_screen();
    calc_matrix(g_op, n, cells, "", &g_res);
    g_busy = 0;
    g_scroll_res = 0;
    g_scroll_steps = 0;
    g_screen = SCR_RESULT;
}

static void key_matrix(int key)
{
    field *f = &g_cell[g_mact];
    int n = g_mn, row = g_mact / 4, col = g_mact % 4, i;
    const char *t;

    switch (key) {
    case KEY_CTRL_UP:
        if (row > 0)
            g_mact -= 4;
        return;
    case KEY_CTRL_DOWN:
        if (row < n - 1)
            g_mact += 4;
        return;
    case KEY_CTRL_LEFT:
        if (f->cur > 0)
            f->cur--;
        else if (col > 0) {
            g_mact--;
            g_cell[g_mact].cur = g_cell[g_mact].len;
        }
        return;
    case KEY_CTRL_RIGHT:
        if (f->cur < f->len)
            f->cur++;
        else if (col < n - 1) {
            g_mact++;
            g_cell[g_mact].cur = 0;
        } else if (row < n - 1) {
            g_mact += 4 - col;
            g_cell[g_mact].cur = 0;
        }
        return;
    case KEY_CTRL_DEL:
        field_delete(f);
        return;
    case KEY_CTRL_AC:
        field_set(f, "");
        return;
    case KEY_CTRL_EXE:
        run_matrix();
        return;
    case KEY_CTRL_EXIT:
        g_screen = SCR_MENU;
        return;
    case KEY_CTRL_F1:
    case KEY_CTRL_F2:
    case KEY_CTRL_F3:
        g_mn = 2 + (key - KEY_CTRL_F1);
        if (g_mact / 4 >= g_mn || g_mact % 4 >= g_mn)
            g_mact = 0;
        return;
    case KEY_CTRL_F5:
        for (i = 0; i < 16; i++)
            field_set(&g_cell[i], "");
        g_mact = 0;
        return;
    case KEY_CTRL_F6:
        g_screen = SCR_MENU;
        return;
    default:
        break;
    }
    t = key_text(key);
    if (t != 0)
        field_insert(f, t);
}

/* ---- Drawing the screen ---------------------------------------------- */

static void draw_screen(void)
{
    gfx_begin();
    gfx_clear(COL_BG);
    switch (g_screen) {
    case SCR_MENU:
        draw_menu();
        break;
    case SCR_INPUT:
        draw_input();
        break;
    case SCR_MATRIX:
        draw_matrix();
        break;
    case SCR_RESULT:
        draw_result();
        break;
    case SCR_STEPS:
        draw_steps();
        break;
    default:
        draw_graph();
        break;
    }
    gfx_present();
}

/* ---- Keys ------------------------------------------------------------ */

static void run_calc(void)
{
    if (g_field[FLD_EXPR].len == 0)
        return;
    g_busy = 1;
    draw_screen();
    calc_run(g_op, g_field[FLD_EXPR].text, g_field[FLD_EXPR2].text, g_field[FLD_A].text, g_field[FLD_B].text,
             field_int(&g_field[FLD_N], 0), &g_res);
    g_busy = 0;
    g_scroll_res = 0;
    g_scroll_steps = 0;
    g_screen = SCR_RESULT;
}

static void key_menu(int key)
{
    switch (key) {
    case KEY_CTRL_UP:
        g_menu_sel = g_menu_sel > 0 ? g_menu_sel - 1 : MENU_COUNT - 1;
        break;
    case KEY_CTRL_DOWN:
        g_menu_sel = g_menu_sel < MENU_COUNT - 1 ? g_menu_sel + 1 : 0;
        break;
    case KEY_CTRL_EXE:
    case KEY_CTRL_F1:
        open_op(MENU_OPS[g_menu_sel]);
        break;
    default:
        break;
    }
}

static void key_input(int key)
{
    form_row rows[4];
    int n = build_form(g_op, rows);
    field *f = &g_field[rows[g_active].field];
    const char *t;

    if (g_op == OP_RELATED && rows[g_active].field == FLD_N && (key == KEY_CTRL_LEFT || key == KEY_CTRL_RIGHT)) {
        int type = field_int(f, 6) + (key == KEY_CTRL_RIGHT ? 1 : -1);
        char txt[4];
        if (type < 1)
            type = REL_COUNT;
        if (type > REL_COUNT)
            type = 1;
        txt[0] = type >= 10 ? '1' : (char)('0' + type);
        txt[1] = type >= 10 ? (char)('0' + type - 10) : '\0';
        txt[2] = '\0';
        field_set(f, txt);
        return;
    }
    switch (key) {
    case KEY_CTRL_UP:
        g_active = g_active > 0 ? g_active - 1 : n - 1;
        return;
    case KEY_CTRL_DOWN:
        g_active = g_active < n - 1 ? g_active + 1 : 0;
        return;
    case KEY_CTRL_LEFT:
        if (f->cur > 0)
            f->cur--;
        return;
    case KEY_CTRL_RIGHT:
        if (f->cur < f->len)
            f->cur++;
        return;
    case KEY_CTRL_DEL:
        field_delete(f);
        return;
    case KEY_CTRL_AC:
        field_set(f, "");
        return;
    case KEY_CTRL_EXE:
        run_calc();
        return;
    case KEY_CTRL_EXIT:
        g_screen = SCR_MENU;
        return;
    case KEY_CTRL_F1:
    case KEY_CTRL_F2:
    case KEY_CTRL_F3:
    case KEY_CTRL_F4:
    case KEY_CTRL_F5:
    case KEY_CTRL_F6:
        field_insert(f, FKEY_TEXT[key - KEY_CTRL_F1]);
        return;
    default:
        break;
    }
    t = key_text(key);
    if (t != 0)
        field_insert(f, t);
}

static void key_result(int key)
{
    switch (key) {
    case KEY_CTRL_UP:
        g_scroll_res--;
        break;
    case KEY_CTRL_DOWN:
        g_scroll_res++;
        break;
    case KEY_CTRL_F1:
        if (g_res.ok && g_res.nsteps > 0) {
            g_scroll_steps = 0;
            g_screen = SCR_STEPS;
        }
        break;
    case KEY_CTRL_F2:
        if (g_res.ok && g_res.graphable) {
            graph_reset();
            g_screen = SCR_GRAPH;
        }
        break;
    case KEY_CTRL_EXIT:
    case KEY_CTRL_F6:
        g_screen = calc_is_matrix(g_op) ? SCR_MATRIX : SCR_INPUT;
        break;
    default:
        break;
    }
}

static void key_steps(int key)
{
    switch (key) {
    case KEY_CTRL_UP:
        g_scroll_steps--;
        break;
    case KEY_CTRL_DOWN:
        g_scroll_steps++;
        break;
    case KEY_CTRL_EXIT:
    case KEY_CTRL_F6:
        g_screen = SCR_RESULT;
        break;
    default:
        break;
    }
}

static void key_graph(int key)
{
    double w = g_x1 - g_x0, c = 0.5 * (g_x0 + g_x1);
    switch (key) {
    case KEY_CTRL_LEFT:
        g_x0 -= 0.25 * w;
        g_x1 -= 0.25 * w;
        graph_resample(0);
        break;
    case KEY_CTRL_RIGHT:
        g_x0 += 0.25 * w;
        g_x1 += 0.25 * w;
        graph_resample(0);
        break;
    case KEY_CTRL_UP:
    case KEY_CTRL_DOWN: {
        double h = g_y1 - g_y0, s = key == KEY_CTRL_UP ? 0.25 * h : -0.25 * h;
        g_y0 += s;
        g_y1 += s;
        graph_resample(0);
        break;
    }
    case KEY_CHAR_PLUS:
        if (w < 1e-6)
            break;
        g_x0 = c - 0.25 * w;
        g_x1 = c + 0.25 * w;
        graph_resample(1);
        break;
    case KEY_CHAR_MINUS:
        if (w > 1e6)
            break;
        g_x0 = c - w;
        g_x1 = c + w;
        graph_resample(1);
        break;
    case KEY_CTRL_F1:
        graph_reset();
        break;
    case KEY_CTRL_EXIT:
    case KEY_CTRL_F6:
        g_screen = SCR_RESULT;
        break;
    default:
        break;
    }
}

void ui_run(void)
{
    int key;

    g_screen = SCR_MENU;
    field_set(&g_field[FLD_EXPR], "");
    for (;;) {
        draw_screen();
        key = 0;
        GetKey(&key);
        if (key == 0)
            continue; /* no key: control came back from the OS menu */
        switch (g_screen) {
        case SCR_MENU:
            key_menu(key);
            break;
        case SCR_INPUT:
            key_input(key);
            break;
        case SCR_MATRIX:
            key_matrix(key);
            break;
        case SCR_RESULT:
            key_result(key);
            break;
        case SCR_STEPS:
            key_steps(key);
            break;
        default:
            key_graph(key);
            break;
        }
    }
}
