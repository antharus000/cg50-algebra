#!/usr/bin/env python3
"""keys.py scenes.txt out_dir

Turns each line "name: tokens" of scenes.txt into out_dir/name.txt, the key codes for
sh4emu and the host build, and out_dir/name.tags, one tag per key code, so that
run_device_tests.ps1 can report the cost of each kind of key.

A token is a key name, optionally *count, characters to type, or {tag}, which tags the keys
after it (until the next {tag}; the first are "other"). Characters are typed as in the mock's
scripts: - is the - key, ~ the (-) key, / the divide key, | the fraction key, + and , as
themselves, digits and . as themselves. MENU is key 0: GetKey returning with no key, as after
a trip to the OS menu.
"""
import os
import sys

NAMED = {"F1": 30009, "F2": 30010, "F3": 30011, "F4": 30012, "F5": 30013, "F6": 30014, "EXE": 30004,
         "EXIT": 30002, "AC": 30015, "DEL": 30025, "LEFT": 30020, "UP": 30018, "DOWN": 30023,
         "RIGHT": 30021, "PLUS": 0x89, "MINUS": 0x99, "PMINUS": 0x87, "DIV": 0xB9, "FRAC": 0xBB,
         "COMMA": 0x2C, "MENU": 0, "SIN": 0x81, "COS": 0x82, "TAN": 0x83, "LN": 0x85,
         "LOG": 0x95, "EXPN": 0xA5, "POW": 0xA8, "SQUARE": 0x8B, "MULT": 0xA9, "XTT": 30001,
         "PI": 0xD0, "ROOT": 0x86, "ASIN": 0x91, "ACOS": 0x92}
CHARS = {".": 0x2E, "-": 0x99, "~": 0x87, "+": 0x89, "/": 0xB9, "|": 0xBB, ",": 0x2C}
CHARS.update({c: ord(c) for c in "0123456789"})
CHARS.update({c: ord(c) for c in "abcdefghijklmnopqrstuvwxyz"})
CHARS["="] = 0x3D
CHARS.update({"x": 0x78, "e": 0x65, "(": 0x28, ")": 0x29, "^": 0xA8, "*": 0xA9, "i": 0x69, "n": 0x6E, "f": 0x66})


def codes(tokens):
    out, tags, tag = [], [], "other"
    for token in tokens:
        if token.startswith("{") and token.endswith("}"):
            tag = token[1:-1]
            continue
        repeat = 1
        if "*" in token and token.split("*")[1].isdigit():
            token, n = token.split("*")
            repeat = int(n)
        for _ in range(repeat):
            if token in NAMED:
                keys = [NAMED[token]]
            else:
                keys = [CHARS[c] for c in token]
            out.extend(keys)
            tags.extend([tag] * len(keys))
    return out, tags


def main():
    with open(sys.argv[1], encoding="utf-8") as f:
        for line in f:
            line = line.split("#")[0].strip()
            if not line:
                continue
            name, tokens = line.split(":", 1)
            keys, tags = codes(tokens.split())
            base = os.path.join(sys.argv[2], name.strip())
            with open(base + ".txt", "w", encoding="ascii") as o:
                o.write(" ".join(map(str, keys)) + "\n")
            with open(base + ".tags", "w", encoding="ascii") as o:
                o.write("\n".join(tags) + "\n")


if __name__ == "__main__":
    main()
