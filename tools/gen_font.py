#!/usr/bin/env python3
"""Generate src/font9x15.h, the add-in's 9x15 font, or a specimen picture of it.

Usage:
  python gen_font.py path/to/9x15.bdf [output.h]
  python gen_font.py --extend existing.h [output.h]
  python gen_font.py --specimen output.png [header.h]

The header holds printable ASCII (0x20..0x7E) in order, then the symbols of
the add-in, bytes 0x80 to 0x8D: root, dot, pi, theta, alpha, beta, <=, >=, lambda,
mu, capital pi, times, degree, superscript two. Each glyph is 15 rows of 16-bit
values with the leftmost pixel in bit 15, kept in rodata. Only src/glyph.c
includes it.

ASCII and bytes 0x80 to 0x87 come from the public domain X11 misc-fixed 9x15 BDF,
which is not kept in this folder. Bytes 0x88 to 0x8D, and the letter 'l', are
drawn by hand in that font's style (HAND_DRAWN below) and are always taken from
that table, even when the BDF has those characters, so that the two ways of
building give the same header:
  - from the BDF: every other glyph comes from the BDF;
  - --extend: every other glyph comes from a header this script wrote earlier
    (an older one with fewer symbols will do), so the font can be rebuilt and
    grown without the BDF.
The default output is src/font9x15.h. --specimen draws every glyph at 4x with
its metrics, and sample strings in the 9 px cell, into a PNG (default header:
src/font9x15.h). Standard library only.
"""
import os
import re
import struct
import sys
import zlib

WIDTH = 9
HEIGHT = 15
ASCENT = 12  # rows above the baseline in the 9x15 font
CELL_BITS = 0xFF80  # bits 15..7: the nine columns of a cell

# (codepoint, byte the text uses for it)
CODEPOINTS = [(c, c) for c in range(0x20, 0x7F)] + [
    (0x221A, 0x80),  # root
    (0x00B7, 0x81),  # middle dot
    (0x03C0, 0x82),  # pi
    (0x03B8, 0x83),  # theta
    (0x03B1, 0x84),  # alpha
    (0x03B2, 0x85),  # beta
    (0x2264, 0x86),  # less or equal
    (0x2265, 0x87),  # greater or equal
    (0x03BB, 0x88),  # lambda
    (0x03BC, 0x89),  # mu
    (0x03A0, 0x8A),  # capital pi
    (0x00D7, 0x8B),  # times
    (0x00B0, 0x8C),  # degree
    (0x00B2, 0x8D),  # superscript two
]

# Rows 0 to 14 from the top, columns 0 to 8, '#' inked. The metrics are read off
# the BDF glyphs beside them: capitals, digits and ascenders start on row 2 ('A',
# '7', 'l'), the x-height on row 5 ('x', 'u'), the baseline is under row 11 and
# descenders reach row 14 ('p'). Strokes are 1 px, letters use columns 1 to 7,
# and slants step every two rows ('v', 'x').
HAND_DRAWN = {
    # Small l: misc-fixed's 'l' (a top serif to the left, a stem in column 4 and a
    # full-width foot) is the font's '1' without the flag, so the line names l1, l2,
    # l3 read as 11, 12, 13. This one is the usual monospace answer (DejaVu Sans
    # Mono, Fixedsys): no foot serif, and the stem curls right at the baseline into
    # the same hook as the font's own 't'. The stem moves to column 3 so the glyph
    # stays centred, which also puts it one column left of the stem of '1'.
    0x006C: """
        .........
        .........
        .###.....
        ...#.....
        ...#.....
        ...#.....
        ...#.....
        ...#.....
        ...#.....
        ...#.....
        ...#...#.
        ....###..
        .........
        .........
        .........
    """,
    # Lambda: an inverted 'v' on the x-height whose long leg carries on up to
    # the ascender row and ends in a short hook to the left.
    0x03BB: """
        .........
        .........
        .##......
        ...#.....
        ...#.....
        ....#....
        ....#....
        ...#.#...
        ...#.#...
        ..#...#..
        ..#...#..
        .#.....#.
        .........
        .........
        .........
    """,
    # Mu: the font's 'u' with its left stem carried down to the descender row
    # as 'p' does, which is what tells it from 'u'.
    0x03BC: """
        .........
        .........
        .........
        .........
        .........
        .#....#..
        .#....#..
        .#....#..
        .#....#..
        .#....#..
        .#....#..
        .#####.#.
        .#.......
        .#.......
        .#.......
    """,
    # Capital pi: the cap height and stems of 'H' under a full-width bar. The
    # small pi (0x82) is on the x-height with inset legs, so the two differ.
    0x03A0: """
        .........
        .........
        .#######.
        .#.....#.
        .#.....#.
        .#.....#.
        .#.....#.
        .#.....#.
        .#.....#.
        .#.....#.
        .#.....#.
        .#.....#.
        .........
        .........
        .........
    """,
    # Times: centred where '+' is (row 7, column 4), with arms of the same
    # length as the arms of '+'. A 7x7 cross would be 'x' moved up one row.
    0x00D7: """
        .........
        .........
        .........
        .........
        .........
        ..#...#..
        ...#.#...
        ....#....
        ...#.#...
        ..#...#..
        .........
        .........
        .........
        .........
        .........
    """,
    # Degree: a small ring hanging from the cap height.
    0x00B0: """
        .........
        .........
        ...##....
        ..#..#...
        ..#..#...
        ...##....
        .........
        .........
        .........
        .........
        .........
        .........
        .........
        .........
        .........
    """,
    # Superscript two: the shape of '2' (round top, slant, flat foot) in six
    # rows, its top at the cap height and its foot above the middle of the x-height.
    0x00B2: """
        .........
        .........
        ...###...
        ..#...#..
        ......#..
        ....##...
        ...#.....
        ..#####..
        .........
        .........
        .........
        .........
        .........
        .........
        .........
    """,
}

GLYPH_LINE = re.compile(
    r"^ *\{([0-9A-Fa-fx,]*)\}, /\* byte 0x([0-9A-F]{2}), U\+([0-9A-F]{4,6}) \*/$")


def check_rows(rows, where):
    if len(rows) != HEIGHT:
        raise ValueError("%s: %d rows, not %d" % (where, len(rows), HEIGHT))
    for r in rows:
        if r & ~CELL_BITS:
            raise ValueError("%s: a pixel outside the 9 px cell" % where)


def hand_rows(code):
    """The rows of a HAND_DRAWN glyph, checked to be exactly 15 rows of 9 columns."""
    art = [line.strip() for line in HAND_DRAWN[code].split("\n") if line.strip()]
    rows = []
    for line in art:
        if len(line) != WIDTH or set(line) - set(".#"):
            raise ValueError("U+%04X: row %r is not %d of '.' and '#'" % (code, line, WIDTH))
        rows.append(sum(1 << (15 - x) for x, ch in enumerate(line) if ch == "#"))
    check_rows(rows, "U+%04X" % code)
    return rows


def parse_bdf(path):
    """Return {codepoint: (bbw, bbh, bbx, bby, [row ints])}."""
    glyphs = {}
    enc = None
    box = None
    rows = None
    with open(path, "r", encoding="ascii", errors="replace") as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            if rows is not None:
                if parts[0] == "ENDCHAR":
                    glyphs[enc] = box + (rows,)
                    rows = None
                else:
                    rows.append(int(parts[0], 16))
            elif parts[0] == "ENCODING":
                enc = int(parts[1])
            elif parts[0] == "BBX":
                box = tuple(int(p) for p in parts[1:5])
            elif parts[0] == "BITMAP":
                rows = []
    return glyphs


def render(glyph):
    """Place a BDF glyph into the 9x15 cell, as rows with the left pixel in bit 15."""
    bbw, bbh, bbx, bby, data = glyph
    cell = [0] * HEIGHT
    top = ASCENT - bby - bbh
    byte_bits = ((bbw + 7) // 8) * 8
    for i, raw in enumerate(data):
        y = top + i
        if not 0 <= y < HEIGHT:
            raise ValueError("glyph row outside the cell")
        for px in range(bbw):
            if raw & (1 << (byte_bits - 1 - px)):
                x = bbx + px
                if not 0 <= x < WIDTH:
                    raise ValueError("glyph column outside the cell")
                cell[y] |= 1 << (15 - x)
    return cell


def parse_header(path):
    """Return {codepoint: (byte, rows)} from the glyph lines of a header this script wrote."""
    glyphs = {}
    with open(path, "r", encoding="ascii") as f:
        for number, line in enumerate(f, 1):
            m = GLYPH_LINE.match(line.rstrip("\n"))
            if not m:
                continue
            where = "%s line %d" % (path, number)
            rows = [int(v, 16) for v in m.group(1).split(",")]
            check_rows(rows, where)
            code = int(m.group(3), 16)
            if code in glyphs:
                raise ValueError("%s: U+%04X again" % (where, code))
            glyphs[code] = (int(m.group(2), 16), rows)
    if not glyphs:
        raise ValueError("%s has no glyph lines" % path)
    return glyphs


def glyph_line(code, byte, rows):
    body = ",".join("0x%04X" % r for r in rows)
    return "    {%s}, /* byte 0x%02X, U+%04X */" % (body, byte, code)


def header_text(rows_of):
    """The whole header, given a function from (codepoint, byte) to its 15 rows."""
    lines = [
        "/* Generated by tools/gen_font.py from X11 misc-fixed 9x15 (public domain); bytes"
        " 0x88 to 0x8D and 'l' are drawn by hand in its style. Do not edit. */",
        "#ifndef FONT9X15_H",
        "#define FONT9X15_H",
        "",
        "#define FONT_W %d" % WIDTH,
        "#define FONT_H %d" % HEIGHT,
        "#define FONT_ASCII_FIRST 0x20",
        "#define FONT_ASCII_LAST 0x7E",
        "#define FONT_SYM_FIRST 0x80",
        "#define FONT_SYM_LAST 0x%02X" % CODEPOINTS[-1][1],
        "#define FONT_IDX_SYM %d /* the glyph of byte 0x80 */" % (0x7F - 0x20),
        "#define FONT_GLYPHS %d" % len(CODEPOINTS),
        "",
        "/* Row 0 is the top. Bit 15 is the leftmost pixel. */",
        "static const unsigned short font9x15[FONT_GLYPHS][FONT_H] = {",
    ]
    for code, byte in CODEPOINTS:
        if code in HAND_DRAWN:
            rows = hand_rows(code)
        else:
            rows = rows_of(code, byte)
        lines.append(glyph_line(code, byte, rows))
    lines += ["};", "", "#endif", ""]
    return "\n".join(lines)


def from_bdf(path):
    glyphs = parse_bdf(path)

    def rows_of(code, byte):
        if code not in glyphs:
            raise ValueError("the BDF has no glyph for U+%04X" % code)
        return render(glyphs[code])
    return header_text(rows_of)


def from_header(path):
    glyphs = parse_header(path)

    def rows_of(code, byte):
        if code not in glyphs:
            raise ValueError("%s has no glyph for U+%04X" % (path, code))
        if glyphs[code][0] != byte:
            raise ValueError("%s has U+%04X at byte 0x%02X, not 0x%02X"
                             % (path, code, glyphs[code][0], byte))
        return glyphs[code][1]
    return header_text(rows_of)


# ---- Specimen -------------------------------------------------------------------

# Text in the specimen is Unicode; these are the bytes the add-in uses for it.
TEXT_BYTES = {chr(code): byte for code, byte in CODEPOINTS}
NO_GLYPH = 0xFF  # a byte the font lacks: drawn as glyph.c's hollow box

SAMPLES = [
    "l1 l2 l3 11 12 13 Il1| ll",
    "line parallel all Calculate",
    "l1: r = (1,2,-1) + \u03bb(2,-1,3)",
    "\u03a01: 2x - y + 2z = 3",
    "|d|\u00b2 = 14",
    "d\u00d7e = (-5, 5, 5)",
    "\u03b8 = 70.89339465\u00b0",
    "\u03bb\u03bc uv \u03a0\u220f x\u00d7",
    "\u03a0\u03c0 \u03bcu\u03bc \u03bbl\\ +\u00d7x",
]

# Lines as the results screen shows them: 16 px apart, black on white.
SCREEN = [
    "l2: r = (0, 1, 2) + \u03bc(1, 2, -1)",
    "d\u00b7e = -3, |d| = \u221a14, |e| = \u221a6",
    "cos \u03b8 = |d\u00b7e|/(|d||e|) = \u221a21/14",
    "Acute angle \u03b8 = 70.89339465\u00b0",
    "  = 1.237323155 rad",
    "d\u00d7e = (-5, 5, 5), |d\u00d7e| = 5\u221a3",
    "|OA|\u00b2 = 14, |AB|\u00b2 = 14",
    "\u03a03: r = (0, 0, 1) + \u03bb(1, 0, 0) + \u03bc(0, 1, 1)",
    "Angle AOB = 90\u00b0, \u03c0/2 = 1.570796327 rad",
    "\u03a01 \u2264 \u03b1\u03b2 \u2265 \u03a02, n = b\u00d7c = (0, -1, 1)",
]


def to_bytes(text):
    return bytes(TEXT_BYTES.get(ch, NO_GLYPH) for ch in text)


class Canvas:
    def __init__(self, w, h, color):
        self.w, self.h = w, h
        self.rows = [bytearray(bytes(color) * w) for _ in range(h)]

    def fill(self, x, y, w, h, color):
        x0, x1 = max(x, 0), min(x + w, self.w)
        if x0 >= x1:
            return
        run = bytes(color) * (x1 - x0)
        for yy in range(max(y, 0), min(y + h, self.h)):
            self.rows[yy][3 * x0:3 * x1] = run

    def write_png(self, path):
        raw = bytearray()
        for row in self.rows:
            raw.append(0)
            raw += row

        def chunk(tag, data):
            return (struct.pack(">I", len(data)) + tag + data
                    + struct.pack(">I", zlib.crc32(tag + data)))
        with open(path, "wb") as f:
            f.write(b"\x89PNG\r\n\x1a\n"
                    + chunk(b"IHDR", struct.pack(">IIBBBBB", self.w, self.h, 8, 2, 0, 0, 0))
                    + chunk(b"IDAT", zlib.compress(bytes(raw), 9)) + chunk(b"IEND", b""))


def draw_text(canvas, font, x, y, data, color, scale):
    """Draw bytes as glyph.c does: one 9 px cell each, a hollow box for a missing glyph."""
    for i, byte in enumerate(data):
        cx = x + i * WIDTH * scale
        rows = font.get(byte)
        if rows is None:
            pixels = [(gx, 2) for gx in range(1, 8)] + [(gx, 11) for gx in range(1, 8)]
            pixels += [(1, gy) for gy in range(2, 12)] + [(7, gy) for gy in range(2, 12)]
        else:
            pixels = [(gx, gy) for gy, row in enumerate(rows) for gx in range(WIDTH)
                      if row & (0x8000 >> gx)]
        for gx, gy in pixels:
            canvas.fill(cx + gx * scale, y + gy * scale, scale, scale, color)


def specimen(png_path, header_path):
    glyphs = parse_header(header_path)
    font = {byte: rows for byte, rows in glyphs.values()}
    order = [byte for _, byte in CODEPOINTS if byte in font]
    hand = {byte for code, byte in CODEPOINTS if code in HAND_DRAWN}

    ink, label = (0, 0, 0), (90, 96, 108)
    margin, scale, cols = 16, 4, 16
    cell_w, cell_h = WIDTH * scale, HEIGHT * scale
    pitch_x, pitch_y = cell_w + 12, cell_h + 4 + HEIGHT + 8
    grid_rows = (len(order) + cols - 1) // cols
    sample_pitch = HEIGHT * 3 + 9
    screen_pitch = 16 * 2

    width = max(2 * margin + cols * pitch_x,
                2 * margin + max(len(s) for s in SAMPLES) * WIDTH * 3,
                2 * margin + 384 * 2)
    top_grid = margin + HEIGHT * 2 + 12
    top_samples = top_grid + grid_rows * pitch_y + 8
    top_screen = top_samples + len(SAMPLES) * sample_pitch + 16
    height = top_screen + len(SCREEN) * screen_pitch + 16 + 216 // 2 + margin
    canvas = Canvas(width, height, (255, 255, 255))

    title = "%s: %d glyphs at 4x" % (os.path.basename(header_path), len(order))
    draw_text(canvas, font, margin, margin, to_bytes(title), ink, 2)

    # The grid: a checkerboard of the cell's pixels, the cap height and x-height
    # (blue) and baseline (red) as guides, new glyphs on a yellow cell.
    for i, byte in enumerate(order):
        x = margin + (i % cols) * pitch_x
        y = top_grid + (i // cols) * pitch_y
        light = (255, 246, 214) if byte in hand else (246, 246, 246)
        dark = (240, 228, 186) if byte in hand else (230, 230, 230)
        for gy in range(HEIGHT):
            for gx in range(WIDTH):
                canvas.fill(x + gx * scale, y + gy * scale, scale, scale,
                            light if (gx + gy) % 2 == 0 else dark)
        canvas.fill(x, y + 2 * scale, cell_w, 1, (150, 170, 230))
        canvas.fill(x, y + 5 * scale, cell_w, 1, (150, 170, 230))
        canvas.fill(x, y + ASCENT * scale, cell_w, 1, (230, 120, 120))
        draw_text(canvas, font, x, y, bytes([byte]), ink, scale)
        draw_text(canvas, font, x + (cell_w - 2 * WIDTH) // 2, y + cell_h + 4,
                  b"%02X" % byte, label, 1)

    # Sample strings at 3x, each pixel of the 9 px cell a 3x3 block.
    for i, text in enumerate(SAMPLES):
        draw_text(canvas, font, margin, top_samples + i * sample_pitch, to_bytes(text), ink, 3)

    # Results-screen lines at 2x, then the same at 1x: the size they have on the LCD.
    for i, text in enumerate(SCREEN):
        draw_text(canvas, font, margin, top_screen + i * screen_pitch, to_bytes(text), ink, 2)
    small_top = top_screen + len(SCREEN) * screen_pitch + 16
    for i, text in enumerate(SCREEN[:6]):
        draw_text(canvas, font, margin, small_top + i * 16, to_bytes(text), ink, 1)
    for i, text in enumerate(SCREEN[6:]):
        draw_text(canvas, font, margin + 384 + 16, small_top + i * 16, to_bytes(text), ink, 1)

    canvas.write_png(png_path)
    print("wrote", os.path.normpath(png_path))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    default_header = os.path.join(here, "..", "src", "font9x15.h")
    args = sys.argv[1:]
    if not args or args[0] in ("-h", "--help") or len(args) > 3:
        sys.exit(__doc__)
    try:
        if args[0] == "--specimen":
            if len(args) < 2:
                sys.exit(__doc__)
            specimen(args[1], args[2] if len(args) > 2 else default_header)
            return
        if args[0] == "--extend":
            if len(args) < 2:
                sys.exit(__doc__)
            text = from_header(args[1])
            out = args[2] if len(args) > 2 else default_header
        else:
            if len(args) > 2:
                sys.exit(__doc__)
            text = from_bdf(args[0])
            out = args[1] if len(args) > 1 else default_header
    except (OSError, ValueError) as e:
        sys.exit("gen_font.py: %s" % e)

    with open(out, "w", encoding="ascii", newline="\n") as f:
        f.write(text)
    print("wrote", os.path.normpath(out), "with", len(CODEPOINTS), "glyphs")


if __name__ == "__main__":
    main()
