"""Oracle for the engine tests: writes cases for engine_test.c on stdout.

  I digits value kind p q n r expected_cost   exact form rounded to `digits` figures
  N digits value                              a decimal that should have no simple form
  M x ln(x) exp(x)                            math-module values for mathx
Kinds match ident.h: 1 RAT 2 SURD 3 PI 4 PI2 5 E 6 LN 7 EXP 8 SURD2.
"""
import math
import random
import sys

rng = random.Random(20260512)
D = 10


def dig(x):
    x = abs(x)
    return 0 if x == 1 else len(str(x))


def sqf(n):
    return all(n % (f * f) for f in range(2, int(n ** 0.5) + 1))


def ppow(n):
    return any(round(n ** (1 / k)) ** k == n for k in range(2, 7) if round(n ** (1 / k)) > 1)


def rnd(v):
    return float('%.*g' % (D, v))


def pq(pmax, qmax):
    while True:
        p = rng.randint(1, pmax) * rng.choice((1, -1))
        q = rng.randint(1, qmax)
        if math.gcd(p, q) == 1:
            return p, q


out = []


for _ in range(120):
    p, q = pq(99, 30)
    out.append('I %d %.12g 1 %d %d 1 1 %d' % (D, rnd(p / q), p, q, max(1, dig(p) + dig(q))))
for _ in range(120):
    n = rng.choice([k for k in range(2, 61) if sqf(k)])
    p, q = pq(9, 9)
    out.append('I %d %.12g 2 %d %d %d 1 %d' % (D, rnd(p / q * math.sqrt(n)), p, q, n, dig(p) + dig(q) + dig(n) + 1))
for kind, k, pen in ((3, math.pi, 1), (4, math.pi ** 2, 1), (5, math.e, 1)):
    for _ in range(40):
        p, q = pq(12, 12)
        out.append('I %d %.12g %d %d %d 1 1 %d' % (D, rnd(p / q * k), kind, p, q, dig(p) + dig(q) + pen))
for _ in range(80):
    n = rng.choice([k for k in range(2, 65) if not ppow(k)])
    p, q = pq(9, 6)
    out.append('I %d %.12g 6 %d %d %d 1 %d' % (D, rnd(p / q * math.log(n)), p, q, n, dig(p) + dig(q) + dig(n) + 2))
for _ in range(40):
    p, q = pq(6, 4)
    out.append('I %d %.12g 7 %d %d 1 1 %d' % (D, rnd(math.exp(p / q)), p, q, dig(p) + dig(q) + 2))
for _ in range(80):
    n = rng.choice([k for k in range(2, 30) if sqf(k)])
    r = rng.randint(1, 6)
    while True:
        p = rng.randint(1, 9) * rng.choice((1, -1))
        q = rng.randint(1, 9) * rng.choice((1, -1))
        if math.gcd(math.gcd(p, q), r) == 1:
            break
    out.append('I %d %.12g 8 %d %d %d %d %d' % (D, rnd((p + q * math.sqrt(n)) / r), p, q, n, r,
                                                 dig(p) + dig(q) + dig(n) + dig(r) + 2))
for _ in range(300):
    out.append('N %d %.12g' % (D, rnd(rng.uniform(0.01, 500))))
for x in [0.001, 0.1, 0.5, 0.7071, 0.99, 1.0, 1.0001, 1.5, 2.0, 3.0, 10.0, 12345.678, 1e10, 1e100,
          1e-100, 1e300, 5e-300]:
    out.append('M %.17g %.17g %s' % (x, math.log(x), '%.17g' % math.exp(x) if x < 700 else '-1'))
for _ in range(400):
    x = rng.uniform(-40, 40)
    out.append('M %.17g %s %.17g' % (x, '%.17g' % math.log(x) if x > 0 else 'nan', math.exp(x)))
for _ in range(200):
    x = math.exp(rng.uniform(-30, 30))
    out.append('M %.17g %.17g %s' % (x, math.log(x), '%.17g' % math.exp(x) if x < 700 else '-1'))
sys.stdout.write('\n'.join(out) + '\n')
