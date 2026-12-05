"""Oracle for expr tests. Random expression trees, evaluated with Python's math, with a
numeric derivative. Lines:  T <expr> <n> (x f f')*n   (all %.17g)"""
import math
import random
import sys

rng = random.Random(7)
FN1 = {
    'sin': math.sin, 'cos': math.cos, 'tan': math.tan, 'ln': math.log, 'exp': math.exp,
    'atan': math.atan, 'sinh': math.sinh, 'cosh': math.cosh, 'tanh': math.tanh,
    'sqrt': math.sqrt, 'abs': abs,
}


def leaf():
    r = rng.random()
    if r < 0.45:
        return ('x',)
    if r < 0.52:
        return ('k',)
    if r < 0.8:
        return ('n', rng.randint(1, 9))
    if r < 0.88:
        return ('pi',)
    if r < 0.94:
        return ('e',)
    return ('n', rng.choice([0.5, 1.5, 2.5, 0.25]))


def gen(d):
    if d == 0 or rng.random() < 0.15:
        return leaf()
    r = rng.random()
    if r < 0.30:
        return (rng.choice('+-'), gen(d - 1), gen(d - 1))
    if r < 0.50:
        return ('*', gen(d - 1), gen(d - 1))
    if r < 0.60:
        return ('/', gen(d - 1), gen(d - 1))
    if r < 0.72:
        return ('^', gen(d - 1), ('n', rng.choice([2, 3, 4, -1, -2, 0.5, 1.5])))
    if r < 0.76:
        return ('^', ('n', rng.randint(2, 5)), gen(d - 1))
    if r < 0.80:
        return ('neg', gen(d - 1))
    return (rng.choice(list(FN1)), gen(d - 1))


def show(t):
    k = t[0]
    if k == 'x':
        return 'x'
    if k == 'k':
        return 'k'
    if k == 'pi':
        return 'pi'
    if k == 'e':
        return 'e'
    if k == 'n':
        v = t[1]
        return str(v) if v >= 0 else '(%s)' % v
    if k == 'neg':
        return '(-%s)' % show(t[1])
    if k in '+-*/^':
        return '(%s%s%s)' % (show(t[1]), k, show(t[2]))
    return '%s(%s)' % (k, show(t[1]))


def ev(t, x):
    k = t[0]
    if k == 'x':
        return x
    if k == 'k':
        return 1.3
    if k == 'pi':
        return math.pi
    if k == 'e':
        return math.e
    if k == 'n':
        return float(t[1])
    if k == 'neg':
        return -ev(t[1], x)
    if k in '+-*/^':
        a, b = ev(t[1], x), ev(t[2], x)
        if k == '+':
            return a + b
        if k == '-':
            return a - b
        if k == '*':
            return a * b
        if k == '/':
            return a / b
        if a <= 0:
            raise ValueError
        return a ** b
    a = ev(t[1], x)
    if k in ('ln', 'sqrt') and a <= 0:
        raise ValueError
    return FN1[k](a)


def has_x(t):
    return t[0] == 'x' or any(isinstance(c, tuple) and has_x(c) for c in t[1:])


out = []
tries = 0
while len(out) < 400 and tries < 100000:
    tries += 1
    t = gen(rng.randint(1, 4))
    if not has_x(t):
        continue
    pts = []
    try:
        for x in (0.4, 0.9, 1.3, 1.7):
            f = ev(t, x)
            h = 1e-4
            d = (-ev(t, x + 2 * h) + 8 * ev(t, x + h) - 8 * ev(t, x - h) + ev(t, x - 2 * h)) / (12 * h)
            h2 = 5e-5
            d2 = (-ev(t, x + 2 * h2) + 8 * ev(t, x + h2) - 8 * ev(t, x - h2) + ev(t, x - 2 * h2)) / (12 * h2)
            if not (abs(f) < 1e4 and abs(d) < 1e5) or f != f or d != d or abs(d - d2) > 1e-7 * (1 + abs(d)):
                raise ValueError
            pts.append((x, f, d))
    except (ValueError, ZeroDivisionError, OverflowError):
        continue
    out.append('T %s %d %s' % (show(t), len(pts), ' '.join('%.17g %.17g %.17g' % p for p in pts)))
sys.stdout.write('\n'.join(out) + '\n')
