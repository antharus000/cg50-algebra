#!/usr/bin/env python3
"""Generate assets/selected.bmp and assets/unselected.bmp for the add-in menu.

Usage: python gen_icons.py [png_preview_directory]

Each icon is a 92x64, 24-bit, uncompressed, bottom-up BMP with a 54-byte header, the
layout mkg3a needs: a rounded panel with the add-in's name (TARGET in the Makefile) in a
band along the bottom, in the Argand, Binomial and Vectors style. The picture above the
band is a PLACEHOLDER: replace draw_picture() with the add-in's own sketch (see
CG 50 vectors/tools/gen_icons.py for an anti-aliased one). Glyphs come from
src/font9x15.h. With a directory, 4x PNG previews are written there too.
Standard library only.
"""
import os
import re
import struct
import sys
import zlib

W, H = 92, 64
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")

# (red, green, blue)
THEMES = {
    "unselected": dict(outside=(255, 255, 255), border=(150, 170, 200), fill=(238, 244, 252),
                       ink=(31, 95, 191), band=(214, 226, 243), label=(20, 40, 80)),
    "selected": dict(outside=(255, 255, 255), border=(12, 60, 140), fill=(31, 95, 191),
                     ink=(255, 255, 255), band=(12, 60, 140), label=(255, 255, 255)),
}

BAND_TOP = 44  # first row of the name band
CORNER = 7


def addin_name():
    with open(os.path.join(ROOT, "Makefile"), encoding="ascii") as f:
        m = re.search(r"^TARGET\s*:=\s*(\S+)", f.read(), re.M)
    return m.group(1)


def load_font():
    with open(os.path.join(ROOT, "src", "font9x15.h"), encoding="ascii") as f:
        text = f.read()
    glyphs = {}
    for m in re.finditer(r"\{([^{}]*)\}, /\* byte 0x([0-9A-F]{2})", text):
        glyphs[int(m.group(2), 16)] = [int(v, 16) for v in m.group(1).split(",")]
    return glyphs


def text_ink(font, text, scale=1):
    """The set of (x, y) inked by text, each font pixel drawn scale x scale."""
    points = set()
    for i, ch in enumerate(text):
        for gy, row in enumerate(font[ord(ch)]):
            for gx in range(9):
                if row & (1 << (15 - gx)):
                    for sy in range(scale):
                        for sx in range(scale):
                            points.add(((i * 9 + gx) * scale + sx, gy * scale + sy))
    return points


def draw_centred(pixels, points, color, top, bottom):
    x0 = min(p[0] for p in points)
    x1 = max(p[0] for p in points) + 1
    y0 = min(p[1] for p in points)
    y1 = max(p[1] for p in points) + 1
    left = (W - (x1 - x0)) // 2
    top = top + (bottom - top - (y1 - y0)) // 2
    for x, y in points:
        pixels[top + y - y0][left + x - x0] = color


def in_round_rect(x, y):
    r = CORNER
    cx = min(max(x, r), W - 1 - r)
    cy = min(max(y, r), H - 1 - r)
    return (x - cx) ** 2 + (y - cy) ** 2 <= r * r


def draw_line(pixels, x0, y0, x1, y1, color, thick=3):
    n = max(abs(x1 - x0), abs(y1 - y0)) * 2 + 1
    for i in range(n + 1):
        x = x0 + (x1 - x0) * i / n
        y = y0 + (y1 - y0) * i / n
        for dy in range(-(thick // 2), thick // 2 + 1):
            for dx in range(-(thick // 2), thick // 2 + 1):
                px, py = int(round(x)) + dx, int(round(y)) + dy
                if 0 <= px < W and 0 <= py < H:
                    pixels[py][px] = color


def draw_picture(pixels, font, theme):
    """An integral sign with dx: the add-in is about calculus and algebra."""
    c = theme["ink"]
    draw_line(pixels, 39, 10, 32, 35, c)                    # the stroke
    for p, q in (((39, 10), (41, 6)), ((41, 6), (45, 5)), ((45, 5), (47, 8)),
                 ((32, 35), (30, 39)), ((30, 39), (26, 40)), ((26, 40), (24, 37))):
        draw_line(pixels, p[0], p[1], q[0], q[1], c, 2)     # the hooks
    for x, y in text_ink(font, "dx", 1):
        pixels[20 + y][52 + x] = c


def make_icon(font, theme, name):
    pixels = [[theme["outside"]] * W for _ in range(H)]
    for y in range(H):
        for x in range(W):
            if not in_round_rect(x, y):
                continue
            edge = not all(0 <= x + dx < W and 0 <= y + dy < H and in_round_rect(x + dx, y + dy)
                           for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)))
            pixels[y][x] = theme["border"] if edge else theme["band"] if y >= BAND_TOP else theme["fill"]
    draw_picture(pixels, font, theme)
    draw_centred(pixels, text_ink(font, name), theme["label"], BAND_TOP, H - 1)
    return pixels


def write_bmp(path, pixels):
    stride = W * 3  # 276 is already a multiple of 4
    size = stride * H
    header = b"BM" + struct.pack("<IHHI", 54 + size, 0, 0, 54)
    header += struct.pack("<IiiHHIIiiII", 40, W, H, 1, 24, 0, size, 0, 0, 0, 0)
    body = bytearray()
    for row in reversed(pixels):
        for r, g, b in row:
            body += bytes((b, g, r))
    with open(path, "wb") as f:
        f.write(header + body)


def png_chunk(tag, data):
    return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data))


def write_png(path, pixels, scale=4):
    raw = bytearray()
    for row in pixels:
        for _ in range(scale):
            raw.append(0)
            for r, g, b in row:
                raw += bytes((r, g, b)) * scale
    ihdr = struct.pack(">IIBBBBB", W * scale, H * scale, 8, 2, 0, 0, 0)
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + png_chunk(b"IHDR", ihdr)
                + png_chunk(b"IDAT", zlib.compress(bytes(raw))) + png_chunk(b"IEND", b""))


def main():
    font = load_font()
    name = addin_name()
    if len(name) * 9 > W - 4:
        raise SystemExit(f"the name {name!r} is too wide for the icon's band")
    out_dir = os.path.join(ROOT, "assets")
    os.makedirs(out_dir, exist_ok=True)
    for theme_name, theme in THEMES.items():
        pixels = make_icon(font, theme, name)
        write_bmp(os.path.join(out_dir, theme_name + ".bmp"), pixels)
        if len(sys.argv) > 1:
            write_png(os.path.join(sys.argv[1], theme_name + ".png"), pixels)
    print(f"gen_icons: wrote assets/selected.bmp and assets/unselected.bmp for {name}")


if __name__ == "__main__":
    main()
