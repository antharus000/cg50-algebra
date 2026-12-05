"""Matrix cases for matrix_test.c:  M n e11 e12 ... enn | d(c1) d(c2) d(c3) | charpoly(x=0.9, c=1.7)
Entries use the letter c. Values are computed here with Gaussian elimination in floats."""
import random
import sys

rng = random.Random(11)
CS = (1.7, -0.6, 2.3)


def entry():
    r = rng.random()
    if r < 0.62:
        v = rng.randint(-3, 4)
        return str(v), (lambda c, v=v: float(v))
    forms = [("c", lambda c: c), ("2c", lambda c: 2 * c), ("c+1", lambda c: c + 1), ("c-2", lambda c: c - 2),
             ("-c", lambda c: -c), ("3-c", lambda c: 3 - c)]
    if rng.random() < 0.2:
        forms.append(("c^2", lambda c: c * c))
    return rng.choice(forms)


def det(m):
    n = len(m)
    a = [row[:] for row in m]
    d = 1.0
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(a[r][i]))
        if abs(a[p][i]) < 1e-14:
            return 0.0
        if p != i:
            a[i], a[p] = a[p], a[i]
            d = -d
        d *= a[i][i]
        for r in range(i + 1, n):
            f = a[r][i] / a[i][i]
            for k in range(i, n):
                a[r][k] -= f * a[i][k]
    return d


out = []
for _ in range(120):
    n = rng.randint(2, 4)
    cells = [[entry() for _ in range(n)] for _ in range(n)]
    ds = [det([[cells[i][j][1](c) for j in range(n)] for i in range(n)]) for c in CS]
    c = CS[0]
    x = 0.9
    cp = det([[(x if i == j else 0.0) - cells[i][j][1](c) for j in range(n)] for i in range(n)])
    out.append('M %d %s | %s | %.17g' % (n, ' '.join(cells[i][j][0] for i in range(n) for j in range(n)),
                                          ' '.join('%.17g' % d for d in ds), cp))
sys.stdout.write('\n'.join(out) + '\n')
