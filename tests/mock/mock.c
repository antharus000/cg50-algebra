/*
 * Host mock of the fxcg calls the add-in uses. The REAL src/main.c, ui.c and gfx.c
 * link against this, built with -Dmain=device_main, together with the real engine.
 * Extend command() with the add-in's own checks (Vectors' mock compares the results
 * screen against its engine, for example).
 *
 * Usage: ui_host script.txt shots_directory
 *
 * The script is read by GetKey, one action at a time. '#' starts a comment.
 *
 * Keys:
 *   EXE F1..F6 DEL AC EXIT UP DOWN LEFT RIGHT  a control key
 *   MINUS PMINUS DIV FRAC PLUS COMMA           the character keys by name
 *   I PI ROOT SHIFT                            keys this add-in should ignore
 *   MENU                                       see below
 *   anything else                              one key per character, where
 *                                              - is MINUS, ~ is PMINUS, / is DIV,
 *                                              | is FRAC, + is PLUS, , is COMMA
 *   token*n                                    the key or characters n times: DOWN*12
 *
 * Checks and pictures:
 *   SHOT name        write shots_directory/name.png from the LCD
 *   SHOTPREV name    the same from the frame presented before the LCD's (Working...)
 *   PREV             the next text check reads that earlier frame
 *   KEYS n           fail unless exactly n keys so far
 *   MARK / SAME / DIFFERS   remember the LCD / it must match / it must not
 *   FRAME hex        fail unless the LCD frame is that colour
 *   TITLE text       the header's text is exactly this
 *   ROW n c text     body row n (0..9) from x = 2 holds exactly this text
 *   LROW n c text    the same from x = 15, after a list row's swatch
 *   TEXT x y c text  this text at (x, y), in exactly its own cells
 *   PIXEL x y hex    the pixel at (x, y) is this colour (an active row's background)
 *   BLANK x y w      the w x 15 pixels from (x, y) are all one colour: no text there
 *                    c is the ink colour in hex, or - for any. The text runs to the end
 *                    of the line, in UTF-8 with the font's symbols (to_bytes below);
 *                    empty text checks that the place is blank.
 *
 * MENU imitates a trip to the OS menu: it remembers the LCD, fills VRAM and LCD with junk,
 * undoes the frame, colour and status settings, and then returns key 0 through GetKey.
 * The next GetKey call must find the same picture rebuilt and the settings restored.
 *
 * Every GetKey also checks the guard bands around VRAM and that the VRAM was presented.
 * Exit status is 0 only if there were no failures.
 */
#undef main

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <fxcg/display.h>
#include <fxcg/keyboard.h>
#include <fxcg/system.h>

#include "glyph.h"

#define W LCD_WIDTH_PX
#define H LCD_HEIGHT_PX
#define PIXELS (W * H)
#define GUARD 4096
#define GUARD_VALUE 0xA5C3

/* The add-in's layout and colours (src/ui.c), which the checks rely on: keep in step. */
#define BODY_Y 24
#define LINE_H 16
#define BODY_ROWS 10
#define BODY_COLS 42
#define ROW_END 380 /* the scroll bar starts at 381 */
#define COL_TEXT 0x18E4
#define COL_RED 0xB8E3
#define COL_WHITE 0xFFFF
#define COL_CURSOR 0x1275 /* the editor's cursor bar, which text checks look past */

int device_main(void);

static unsigned short g_block[GUARD + PIXELS + GUARD];
static unsigned short *const g_vram = g_block + GUARD;
static unsigned short g_lcd[PIXELS];
static unsigned short g_prev[PIXELS]; /* the frame presented before g_lcd's */
static unsigned short g_saved[PIXELS];
static unsigned short g_marked[PIXELS];

static int g_status_area = 0;
static int g_color_on = 0;
static unsigned short g_frame = 0;
static int g_frame_drawn = 0;
static unsigned char g_modifier = 0;

#define FRAME_MAGENTA 0xF81F

static char *g_script;
static char *g_cursor;
static const char *g_shots = ".";
static const char *g_pending; /* remaining characters of a multi-key token */
static char g_rep_buf[256];   /* a token*n being repeated */
static long g_rep_left;
static int g_menu_check;
static int g_use_prev;
static int g_failures;
static long g_keys;
static int g_shots_written;

static int script_line(void)
{
    int line = 1;
    const char *p;

    for (p = g_script; p < g_cursor; p++)
        if (*p == '\n')
            line++;
    return line;
}

static void fail(const char *what, const char *detail)
{
    printf("FAIL (script line %d, key %ld): %s %s\n", script_line(), g_keys, what, detail);
    g_failures++;
}

/* ---- PNG with stored deflate ------------------------------------------ */

static uint32_t g_crc_table[256];

static void crc_init(void)
{
    uint32_t i, j, c;

    for (i = 0; i < 256; i++) {
        c = i;
        for (j = 0; j < 8; j++)
            c = (c & 1) ? 0xEDB88320u ^ (c >> 1) : c >> 1;
        g_crc_table[i] = c;
    }
}

static uint32_t crc_add(uint32_t crc, const unsigned char *p, size_t n)
{
    while (n-- > 0)
        crc = g_crc_table[(crc ^ *p++) & 0xFF] ^ (crc >> 8);
    return crc;
}

static void put_be32(unsigned char *p, uint32_t v)
{
    p[0] = (unsigned char)(v >> 24);
    p[1] = (unsigned char)(v >> 16);
    p[2] = (unsigned char)(v >> 8);
    p[3] = (unsigned char)v;
}

static void write_chunk(FILE *f, const char *tag, const unsigned char *data, size_t n)
{
    unsigned char b[4];
    uint32_t crc = 0xFFFFFFFFu;

    put_be32(b, (uint32_t)n);
    fwrite(b, 1, 4, f);
    fwrite(tag, 1, 4, f);
    fwrite(data, 1, n, f);
    crc = crc_add(crc, (const unsigned char *)tag, 4);
    crc = crc_add(crc, data, n);
    put_be32(b, crc ^ 0xFFFFFFFFu);
    fwrite(b, 1, 4, f);
}

static void write_png(const char *name, const unsigned short *frame)
{
    static unsigned char raw[(1 + W * 3) * H];
    static unsigned char idat[2 + sizeof raw + (sizeof raw / 65535 + 1) * 5 + 4];
    static const unsigned char sig[8] = { 0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A };
    unsigned char ihdr[13];
    char path[1024];
    FILE *f;
    size_t pos = 0, left, off = 0, out = 0;
    uint32_t s1 = 1, s2 = 0;
    int x, y;

    for (y = 0; y < H; y++) {
        raw[pos++] = 0;
        for (x = 0; x < W; x++) {
            unsigned int c = frame[y * W + x];
            unsigned int r = (c >> 11) & 31, g = (c >> 5) & 63, b = c & 31;
            raw[pos++] = (unsigned char)((r << 3) | (r >> 2));
            raw[pos++] = (unsigned char)((g << 2) | (g >> 4));
            raw[pos++] = (unsigned char)((b << 3) | (b >> 2));
        }
    }

    idat[out++] = 0x78;
    idat[out++] = 0x01;
    left = pos;
    while (left > 0) {
        size_t n = left > 65535 ? 65535 : left;
        idat[out++] = left == n ? 1 : 0;
        idat[out++] = (unsigned char)(n & 0xFF);
        idat[out++] = (unsigned char)(n >> 8);
        idat[out++] = (unsigned char)(~n & 0xFF);
        idat[out++] = (unsigned char)((~n >> 8) & 0xFF);
        memcpy(idat + out, raw + off, n);
        out += n;
        off += n;
        left -= n;
    }
    for (off = 0; off < pos; off++) {
        s1 = (s1 + raw[off]) % 65521;
        s2 = (s2 + s1) % 65521;
    }
    put_be32(idat + out, (s2 << 16) | s1);
    out += 4;

    put_be32(ihdr, W);
    put_be32(ihdr + 4, H);
    ihdr[8] = 8;
    ihdr[9] = 2;
    ihdr[10] = ihdr[11] = ihdr[12] = 0;

    snprintf(path, sizeof path, "%s/%s.png", g_shots, name);
    f = fopen(path, "wb");
    if (f == NULL) {
        fail("cannot write", path);
        return;
    }
    fwrite(sig, 1, 8, f);
    write_chunk(f, "IHDR", ihdr, sizeof ihdr);
    write_chunk(f, "IDAT", idat, out);
    write_chunk(f, "IEND", ihdr, 0);
    fclose(f);
    g_shots_written++;
}

/* ---- Device API -------------------------------------------------------- */

void *GetVRAMAddress(void)
{
    return g_vram;
}

void Bdisp_PutDisp_DD(void)
{
    memcpy(g_prev, g_lcd, sizeof g_lcd);
    memcpy(g_lcd, g_vram, sizeof g_lcd);
}

void EnableStatusArea(int mode)
{
    g_status_area = mode;
}

void Bdisp_EnableColor(int n)
{
    g_color_on = n;
}

unsigned short FrameColor(int mode, unsigned short color)
{
    if (mode == 1)
        g_frame = color;
    return g_frame;
}

void DrawFrame(int color)
{
    g_frame = (unsigned short)color;
    g_frame_drawn = 1;
}

unsigned char GetSetupSetting(unsigned int number)
{
    if (number != 0x14)
        fail("unexpected setup setting read", "");
    return g_modifier;
}

static void check_invariants(const char *where)
{
    int i;

    for (i = 0; i < GUARD; i++) {
        if (g_block[i] != GUARD_VALUE || g_block[GUARD + PIXELS + i] != GUARD_VALUE) {
            fail("VRAM guard band overwritten at", where);
            break;
        }
    }
    if (memcmp(g_lcd, g_vram, sizeof g_lcd) != 0)
        fail("VRAM not presented at", where);
    if (g_status_area != 3 || g_color_on != 1 || g_frame != FRAME_MAGENTA || !g_frame_drawn)
        fail("frame setup is wrong at", where);
}

static void do_menu(void)
{
    unsigned int seed = 12345;
    int i;

    memcpy(g_saved, g_lcd, sizeof g_lcd);
    for (i = 0; i < PIXELS; i++) {
        seed = seed * 1103515245u + 12345u;
        g_vram[i] = (unsigned short)(seed >> 16);
    }
    memcpy(g_lcd, g_vram, sizeof g_lcd);
    g_status_area = 0;
    g_color_on = 0;
    g_frame = 0x001F;
    g_frame_drawn = 0;
    g_menu_check = 1;
}

/* ---- Text on the screen ------------------------------------------------ */

/* UTF-8 with the font's symbols (bytes 0x80..0x8D, src/font9x15.h) to one-byte text. */
static int to_bytes(const char *in, char *out, int cap)
{
    static const struct {
        int byte;
        const char *utf8;
    } symbols[] = {
        { 0x80, "\xE2\x88\x9A" }, { 0x81, "\xC2\xB7" },     { 0x82, "\xCF\x80" },
        { 0x83, "\xCE\xB8" },     { 0x84, "\xCE\xB1" },     { 0x85, "\xCE\xB2" },
        { 0x86, "\xE2\x89\xA4" }, { 0x87, "\xE2\x89\xA5" }, { 0x88, "\xCE\xBB" },
        { 0x89, "\xCE\xBC" },     { 0x8A, "\xCE\xA0" },     { 0x8B, "\xC3\x97" },
        { 0x8C, "\xC2\xB0" },     { 0x8D, "\xC2\xB2" },
    };
    int n = 0;

    while (*in != '\0' && n < cap - 1) {
        size_t k, len = 0;
        int byte = -1;

        for (k = 0; k < sizeof symbols / sizeof symbols[0]; k++) {
            len = strlen(symbols[k].utf8);
            if (strncmp(in, symbols[k].utf8, len) == 0) {
                byte = symbols[k].byte;
                break;
            }
        }
        if (byte >= 0) {
            out[n++] = (char)byte;
            in += len;
        } else {
            if ((unsigned char)*in >= 0x80)
                fail("a character the mock does not know in", in);
            out[n++] = *in++;
        }
    }
    out[n] = '\0';
    return n;
}

/*
 * Whether `frame` shows exactly `text` (len bytes) with the top left of its first cell at
 * (x, y), and nothing else in columns x .. x_end - 1 of those 15 rows: the pixels that
 * differ from the area's background, its commonest colour, must be the font's ink for
 * this text. color < 0 accepts any ink colour. On a background other than the cursor's
 * blue, pixels of that blue are skipped, so that a field can be checked with its cursor.
 */
static void check_text(const unsigned short *frame, int x, int y, int x_end, const char *text,
                       int len, int color, const char *what)
{
    static unsigned short expect[GLYPH_H * W];
    unsigned short colours[16];
    int counts[16], ncolours = 0, bg, i, row, col;
    char detail[400];

    if (x_end > W)
        x_end = W;
    for (i = 0; i < GLYPH_H * W; i++)
        expect[i] = 0;
    glyph_text(expect, W, W, GLYPH_H, x, 0, text, len, 1);

    for (row = 0; row < GLYPH_H; row++) {
        for (col = x; col < x_end; col++) {
            unsigned short c = frame[(y + row) * W + col];
            for (i = 0; i < ncolours && colours[i] != c; i++)
                ;
            if (i == ncolours && ncolours < 16) {
                colours[ncolours] = c;
                counts[ncolours++] = 0;
            }
            if (i < ncolours)
                counts[i]++;
        }
    }
    bg = 0;
    for (i = 1; i < ncolours; i++)
        if (counts[i] > counts[bg])
            bg = i;

    for (col = x; col < x_end; col++) {
        for (row = 0; row < GLYPH_H; row++) {
            unsigned short c = frame[(y + row) * W + col];
            int ink = c != colours[bg];

            if (c == COL_CURSOR && colours[bg] != COL_CURSOR)
                continue;
            int want = expect[row * W + col] != 0;

            if (ink != want || (ink && color >= 0 && c != (unsigned short)color)) {
                snprintf(detail, sizeof detail, "at (%d, %d), column %d: %s \"%.*s\"%s", x, y,
                         (col - x) / GLYPH_W, ink != want ? "the text differs from" : "wrong ink colour for",
                         len, text, ink != want ? "" : "");
                fail(what, detail);
                return;
            }
        }
    }
}

static const unsigned short *check_frame(void)
{
    const unsigned short *f = g_use_prev ? g_prev : g_lcd;

    g_use_prev = 0;
    return f;
}

/* ---- The script ---------------------------------------------------------- */

/* The next whitespace-separated token of the script, skipping comments. */
static char *next_token(void)
{
    static char token[256];
    int n = 0;

    for (;;) {
        while (*g_cursor == ' ' || *g_cursor == '\t' || *g_cursor == '\r' || *g_cursor == '\n')
            g_cursor++;
        if (*g_cursor != '#')
            break;
        while (*g_cursor != '\0' && *g_cursor != '\n')
            g_cursor++;
    }
    if (*g_cursor == '\0')
        return NULL;
    while (*g_cursor != '\0' && *g_cursor != ' ' && *g_cursor != '\t' && *g_cursor != '\r'
           && *g_cursor != '\n') {
        if (n < (int)sizeof token - 1)
            token[n++] = *g_cursor;
        g_cursor++;
    }
    token[n] = '\0';
    return token;
}

/* The rest of the line after one space, as bytes: a check's text. */
static int rest_of_line(char *out, int cap)
{
    char raw[512];
    int n = 0;

    if (*g_cursor == ' ')
        g_cursor++;
    while (*g_cursor != '\0' && *g_cursor != '\n' && *g_cursor != '\r') {
        if (n < (int)sizeof raw - 1)
            raw[n++] = *g_cursor;
        g_cursor++;
    }
    raw[n] = '\0';
    return to_bytes(raw, out, cap);
}

static int next_int(void)
{
    char *t = next_token();

    if (t == NULL) {
        fail("a number is missing", "");
        return 0;
    }
    return (int)strtol(t, NULL, 0);
}

static int next_colour(void)
{
    char *t = next_token();

    if (t == NULL || strcmp(t, "-") == 0)
        return -1;
    return (int)strtol(t, NULL, 16);
}

static int named_key(const char *t)
{
    static const struct {
        const char *name;
        int key;
    } names[] = {
        { "EXE", KEY_CTRL_EXE },     { "DEL", KEY_CTRL_DEL },     { "AC", KEY_CTRL_AC },
        { "EXIT", KEY_CTRL_EXIT },   { "UP", KEY_CTRL_UP },       { "DOWN", KEY_CTRL_DOWN },
        { "LEFT", KEY_CTRL_LEFT },   { "RIGHT", KEY_CTRL_RIGHT }, { "F1", KEY_CTRL_F1 },
        { "F2", KEY_CTRL_F2 },       { "F3", KEY_CTRL_F3 },       { "F4", KEY_CTRL_F4 },
        { "F5", KEY_CTRL_F5 },       { "F6", KEY_CTRL_F6 },       { "MINUS", KEY_CHAR_MINUS },
        { "PMINUS", KEY_CHAR_PMINUS }, { "DIV", KEY_CHAR_DIV },   { "FRAC", KEY_CHAR_FRAC },
        { "PLUS", KEY_CHAR_PLUS },   { "COMMA", KEY_CHAR_COMMA }, { "I", KEY_CHAR_IMGNRY },
        { "PI", KEY_CHAR_PI },       { "ROOT", KEY_CHAR_ROOT },   { "SHIFT", KEY_CTRL_SHIFT },
        { "SIN", KEY_CHAR_SIN },     { "COS", KEY_CHAR_COS },     { "TAN", KEY_CHAR_TAN },
        { "LN", KEY_CHAR_LN },       { "LOG", KEY_CHAR_LOG },     { "EXPN", KEY_CHAR_EXPN },
        { "POW", KEY_CHAR_POW },     { "SQUARE", KEY_CHAR_SQUARE }, { "MULT", KEY_CHAR_MULT },
        { "XTT", KEY_CTRL_XTT },     { "ASIN", KEY_CHAR_ASIN },   { "ACOS", KEY_CHAR_ACOS },
    };
    size_t i;

    for (i = 0; i < sizeof names / sizeof names[0]; i++)
        if (strcmp(t, names[i].name) == 0)
            return names[i].key;
    return 0;
}

static int char_key(char c)
{
    switch (c) {
    case '-':
        return KEY_CHAR_MINUS;
    case '~':
        return KEY_CHAR_PMINUS;
    case '/':
        return KEY_CHAR_DIV;
    case '|':
        return KEY_CHAR_FRAC;
    case '+':
        return KEY_CHAR_PLUS;
    case ',':
        return KEY_CHAR_COMMA;
    case '*':
        return KEY_CHAR_MULT;
    case '^':
        return KEY_CHAR_POW;
    default:
        return (unsigned char)c;
    }
}

static void finish(void)
{
    printf("keys=%ld shots=%d failures=%d\n", g_keys, g_shots_written, g_failures);
    exit(g_failures == 0 ? 0 : 1);
}

/* Runs a check or list command; returns 0 if t is not one. */
static int command(const char *t)
{
    char text[512];
    int n, x, y, c;

    if (strcmp(t, "SHOT") == 0 || strcmp(t, "SHOTPREV") == 0) {
        int prev = t[4] == 'P';
        char *name = next_token();
        if (name == NULL) {
            fail("SHOT with no name", "");
            finish();
        }
        write_png(name, prev ? g_prev : g_lcd);
    } else if (strcmp(t, "PREV") == 0) {
        g_use_prev = 1;
    } else if (strcmp(t, "KEYS") == 0) {
        if (next_int() != g_keys) {
            char got[32];
            snprintf(got, sizeof got, "%ld", g_keys);
            fail("key count differs, actual", got);
        }
    } else if (strcmp(t, "MARK") == 0) {
        memcpy(g_marked, g_lcd, sizeof g_lcd);
    } else if (strcmp(t, "SAME") == 0) {
        if (memcmp(g_marked, g_lcd, sizeof g_lcd) != 0)
            fail("screen differs from the MARK", "");
    } else if (strcmp(t, "DIFFERS") == 0) {
        if (memcmp(g_marked, g_lcd, sizeof g_lcd) == 0)
            fail("screen should differ from the MARK", "");
    } else if (strcmp(t, "FRAME") == 0) {
        char *v = next_token();
        if (v == NULL || strtol(v, NULL, 16) != g_frame) {
            char got[32];
            snprintf(got, sizeof got, "%04X", g_frame);
            fail("frame colour differs, actual", got);
        }
    } else if (strcmp(t, "TITLE") == 0) {
        n = rest_of_line(text, (int)sizeof text);
        check_text(check_frame(), 4, 3, ROW_END, text, n, COL_WHITE, "TITLE");
    } else if (strcmp(t, "ROW") == 0 || strcmp(t, "LROW") == 0) {
        x = t[0] == 'L' ? 15 : 2;
        y = BODY_Y + next_int() * LINE_H;
        c = next_colour();
        n = rest_of_line(text, (int)sizeof text);
        check_text(check_frame(), x, y, ROW_END, text, n, c, t);
    } else if (strcmp(t, "TEXT") == 0) {
        x = next_int();
        y = next_int();
        c = next_colour();
        n = rest_of_line(text, (int)sizeof text);
        check_text(check_frame(), x, y, x + n * GLYPH_W, text, n, c, "TEXT");
    } else if (strcmp(t, "PIXEL") == 0) {
        const unsigned short *f = check_frame();
        x = next_int();
        y = next_int();
        c = next_colour();
        if (x < 0 || x >= W || y < 0 || y >= H || f[y * W + x] != (unsigned short)c) {
            snprintf(text, sizeof text, "(%d, %d) is %04X, not %04X", x, y,
                     x >= 0 && x < W && y >= 0 && y < H ? f[y * W + x] : 0, (unsigned)c);
            fail("PIXEL", text);
        }
    } else if (strcmp(t, "BLANK") == 0) {
        const unsigned short *f = check_frame();
        int w, row, col;
        x = next_int();
        y = next_int();
        w = next_int();
        for (row = y; row < y + GLYPH_H && row < H; row++)
            for (col = x; col < x + w && col < W; col++)
                if (f[row * W + col] != f[y * W + x]) {
                    snprintf(text, sizeof text, "(%d, %d) differs from (%d, %d)", col, row, x, y);
                    fail("BLANK", text);
                    row = H;
                    break;
                }
    } else {
        return 0;
    }
    return 1;
}

int GetKey(int *key)
{
    check_invariants("GetKey");
    if (g_menu_check) {
        g_menu_check = 0;
        if (memcmp(g_saved, g_lcd, sizeof g_lcd) != 0)
            fail("screen differs after return from MENU", "");
    }

    for (;;) {
        char *t;
        int named;

        if (g_pending != NULL) {
            if (*g_pending != '\0') {
                *key = char_key(*g_pending++);
                g_modifier = 0;
                g_keys++;
                return 1;
            }
            /* It points into a token buffer, so it must not outlive the token. */
            g_pending = NULL;
        }
        if (g_rep_left > 0) {
            g_rep_left--;
            t = g_rep_buf;
        } else {
            char *star;

            t = next_token();
            if (t == NULL)
                finish();
            if (command(t))
                continue;
            star = strchr(t, '*');
            if (star != NULL && star != t && star[1] >= '0' && star[1] <= '9') {
                long n = strtol(star + 1, NULL, 10);
                *star = '\0';
                snprintf(g_rep_buf, sizeof g_rep_buf, "%s", t);
                if (n <= 0)
                    continue;
                g_rep_left = n - 1;
                t = g_rep_buf;
            }
        }
        if (strcmp(t, "MENU") == 0) {
            do_menu();
            *key = 0; /* no key: the add-in only regains control */
            return 1;
        }
        named = named_key(t);
        if (named != 0) {
            *key = named;
            g_modifier = named == KEY_CTRL_SHIFT ? (unsigned char)!g_modifier : 0;
            g_keys++;
            return 1;
        }
        g_pending = t;
    }
}

/* ---- Entry -------------------------------------------------------------- */

int main(int argc, char **argv)
{
    FILE *f;
    long size;
    int i;

    if (argc < 3) {
        puts("usage: ui_host script.txt shots_directory");
        return 2;
    }
    g_shots = argv[2];
    f = fopen(argv[1], "rb");
    if (f == NULL) {
        printf("cannot read %s\n", argv[1]);
        return 2;
    }
    fseek(f, 0, SEEK_END);
    size = ftell(f);
    fseek(f, 0, SEEK_SET);
    g_script = (char *)malloc((size_t)size + 1);
    if (g_script == NULL || fread(g_script, 1, (size_t)size, f) != (size_t)size) {
        puts("cannot load the script");
        return 2;
    }
    g_script[size] = '\0';
    fclose(f);
    g_cursor = g_script;

    crc_init();
    for (i = 0; i < GUARD; i++)
        g_block[i] = g_block[GUARD + PIXELS + i] = GUARD_VALUE;

    device_main();
    puts("FAIL: device_main returned");
    return 1;
}
