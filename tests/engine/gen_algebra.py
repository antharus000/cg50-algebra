"""Algebra tool cases:  A <op> <expr> <n> (x f)*n  with op factor, simplify, pfrac, expand, together."""
import math
import sys

POLY = """x^2-1
x^3-6*x^2+11*x-6
2*x^2+5*x+3
x^4-1
(x+1)^2*(x-2)
x^2+1
6*x^2-x-2
x^3+x^2+x+1
(x-1)*(x^2+x+1)
x^2*(x-3)^3
(2*x-1)*(3*x+2)*(x+5)
x^5-x
4*x^2-9""".split("\n")
RAT = """(x^2-1)/(x-1)
(x^2+3*x+2)/(x^2-4)
1/(x-1)+1/(x+1)
x/(x+1)-1/(x-2)
(x^2+1)/(x*(x+1))
1/x+1/x^2
(x+1)/(x-1)^2
(2*x+1)/(x^2+x+1)
(x^3+1)/(x^2-1)
(3*x+5)/((x+1)*(x+2))
1/(x*(x-1)*(x+2))
(x^2+x+1)/(x^2*(x+1))
(x^4+1)/(x^2-1)
2/(x+1)-3/(x+2)+1/(x+3)""".split("\n")

out = []
pts = (0.4, 0.7, 1.3, 1.7)


def add(op, c):
    py = c.replace('^', '**')
    vals = []
    for x in pts:
        try:
            vals.append((x, eval(py, {'__builtins__': {}}, {'x': x})))
        except ZeroDivisionError:
            pass
    out.append('A %s %s %d %s' % (op, c, len(vals), ' '.join('%.17g %.17g' % v for v in vals)))


for c in POLY:
    for op in ('factor', 'simplify', 'expand'):
        add(op, c)
for c in RAT:
    for op in ('factor', 'simplify', 'pfrac', 'together'):
        add(op, c)
sys.stdout.write('\n'.join(out) + '\n')
