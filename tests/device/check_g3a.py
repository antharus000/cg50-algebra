#!/usr/bin/env python3
"""check_g3a.py Name.g3a assets_dir NAME INTERNAL VERSION [png_out_dir]

Checks the add-in file mkg3a wrote, as the calculator reads it: the header magic, the
file size (stored inverted), the internal name (as the Makefile's -n internal: gives it), the menu name in all 8 languages, the
version, the file name, both checksums, and the two 92x64 icons, which must be the BMPs in
assets/ converted to RGB565 pixel for pixel. With png_out_dir it also writes the icons as
PNG files to look at. Python standard library only.
"""
import os
import struct
import sys
import zlib

ICON_W, ICON_H = 92, 64
ICONS = ((0x1000, "unselected.bmp"), (0x4000, "selected.bmp"))


def cstr(data, off, size):
    return data[off:off + size].split(b"\0", 1)[0]


def bmp_rgb565(path):
    """The BMP's pixels top-down as RGB565 words (24-bit, bottom-up, 4-byte row padding),
    scaled as mkg3a scales them: each channel times 31 or 63, divided by 255, rounded down."""
    with open(path, "rb") as f:
        b = f.read()
    if b[:2] != b"BM":
        raise ValueError(f"{path} is not a BMP")
    offset = struct.unpack_from("<I", b, 10)[0]
    w, h = struct.unpack_from("<ii", b, 18)
    bpp = struct.unpack_from("<H", b, 28)[0]
    if (w, abs(h), bpp) != (ICON_W, ICON_H, 24):
        raise ValueError(f"{path} is {w}x{h} at {bpp} bits, not {ICON_W}x{ICON_H} at 24")
    stride = (w * 3 + 3) & ~3
    out = []
    for y in range(ICON_H):
        row = (ICON_H - 1 - y) if h > 0 else y
        base = offset + row * stride
        for x in range(ICON_W):
            bl, g, r = b[base + 3 * x:base + 3 * x + 3]
            out.append((r * 31 // 255) << 11 | (g * 63 // 255) << 5 | (bl * 31 // 255))
    return out


def write_png(path, words):
    raw = bytearray()
    for y in range(ICON_H):
        raw.append(0)
        for x in range(ICON_W):
            c = words[y * ICON_W + x]
            r, g, b = (c >> 11) & 31, (c >> 5) & 63, c & 31
            raw += bytes(((r << 3) | (r >> 2), (g << 2) | (g >> 4), (b << 3) | (b >> 2)))

    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data))

    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", ICON_W, ICON_H, 8, 2, 0, 0, 0))
                + chunk(b"IDAT", zlib.compress(bytes(raw))) + chunk(b"IEND", b""))


def main():
    path, assets = sys.argv[1], sys.argv[2]
    MENU_NAME = sys.argv[3].encode()
    INTERNAL = b"@" + sys.argv[4].encode()
    VERSION = sys.argv[5].encode()
    FILE_NAME = b"/" + MENU_NAME + b".g3a"
    png_dir = sys.argv[6] if len(sys.argv) > 6 else None
    with open(path, "rb") as f:
        d = f.read()
    problems = []

    def expect(what, got, want):
        if got != want:
            problems.append(f"{what}: {got!r}, expected {want!r}")

    expect("magic", d[:8], bytes(~c & 0xFF for c in b"USBPower"))
    expect("file size (inverted at 0x10)", (~struct.unpack_from(">I", d, 0x10)[0]) & 0xFFFFFFFF, len(d))
    expect("internal name", cstr(d, 0x60, 11), INTERNAL)
    expect("short name", cstr(d, 0x40, 28), MENU_NAME)
    for k in range(8):
        expect(f"menu name, language {k}", cstr(d, 0x6B + 24 * k, 24), MENU_NAME)
    expect("version", cstr(d, 0x130, 12), VERSION)
    expect("file name", cstr(d, 0xEBC, 0x144), FILE_NAME)
    # The checksum: the byte sum of everything but itself and the copy in the last 4 bytes.
    total = (sum(d[:0x20]) + sum(d[0x24:-4])) & 0xFFFFFFFF
    expect("checksum at 0x20", struct.unpack_from(">I", d, 0x20)[0], total)
    expect("checksum at the end", struct.unpack_from(">I", d, len(d) - 4)[0], total)
    for off, name in ICONS:
        want = bmp_rgb565(os.path.join(assets, name))
        got = list(struct.unpack_from(f">{ICON_W * ICON_H}H", d, off))
        diff = sum(1 for a, b in zip(got, want) if a != b)
        if diff:
            problems.append(f"icon at {off:#x}: {diff} pixels differ from {name}")
        if png_dir:
            write_png(os.path.join(png_dir, "g3a_icon_" + name.replace(".bmp", ".png")), got)

    for p in problems:
        print("FAIL:", p)
    print(f"check_g3a: {path}, {len(d)} bytes, menu name {MENU_NAME.decode()}, internal "
          f"{INTERNAL.decode()}, version {VERSION.decode()}: {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
