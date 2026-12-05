"""Curated integrands with Python-evaluated values:  I <expr> <n> (x f)*n"""
import math
import sys

CASES = """
(x+1)^3
x^2*(x+1)
(x+1)*(x+2)
x*(x+1)^5
(2*x+1)^3
1/(x+1)^2
1/x
1/(2*x+1)
3/(4*x-1)
sqrt(2*x+1)
sqrt(x)
x*sqrt(x)
1/sqrt(x)
1/sqrt(3*x+2)
sin(3*x)
cos(2*x+1)
sin(x)
tan(x)
tan(2*x)
e^(2*x)
exp(-x)
exp(3*x+1)
2^x
3^(2*x)
x*e^x
x^2*e^x
x^3*e^x
x*e^(2*x)
x*sin(x)
x*cos(2*x)
x^2*sin(x)
x*ln(x)
ln(x)
ln(2*x+1)
x^2*ln(x)
ln(x)^2
atan(x)
asin(x)
x*atan(x)
e^x*sin(x)
e^(2*x)*cos(3*x)
e^(-x)*sin(2*x)
sin(x)^2
cos(x)^2
cos(x)^3
sin(2*x)^2
tan(x)^2
sin(x)*cos(x)
sin(x)^2*cos(x)
cos(x)*e^(sin(x))
x*e^(x^2)
x/(x^2+1)
x*sqrt(x^2+1)
x^2*(x^3+1)^4
ln(x)/x
1/(x*ln(x))
e^x/(e^x+1)
sinh(x)
cosh(2*x)
1/(x^2+1)
1/(x^2+4)
1/(x^2+2*x+5)
1/(x^2-1)
1/(x^2-4)
1/(x*(x+1))
(x+1)/(x^2+3*x+2)
x^2/(x+1)
x^3/(x^2+1)
1/(x^2*(x+1))
(3*x+2)/((x-1)*(x+2))
(x^2+1)/(x^3+3*x)
(2*x+3)/(x^2+4*x+5)
1/(x^2+x+1)
1/((x+1)*(x+2)*(x+3))
x/((x+1)^2)
1/sqrt(4-x^2)
1/sqrt(1-x^2)
3/sqrt(9-4*x^2)
x^2+3*x+2
5
pi*x
x*e^x+ln(x)
sin(x)+cos(x)
(sin(x)+1)^2
x*(x+1)*(x+2)
""".strip().split("\n")

ns = {'sin': math.sin, 'cos': math.cos, 'tan': math.tan, 'ln': math.log, 'exp': math.exp, 'sqrt': math.sqrt,
      'atan': math.atan, 'asin': math.asin, 'sinh': math.sinh, 'cosh': math.cosh, 'e': math.e, 'pi': math.pi}
out = []
for c in CASES:
    py = c.replace('^', '**')
    pts = []
    for x in (0.4, 0.9, 1.3, 1.7):
        try:
            f = eval(py, {'__builtins__': {}}, dict(ns, x=x))
        except (ValueError, ZeroDivisionError):
            continue
        pts.append((x, f))
    out.append('I %s %d %s' % (c, len(pts), ' '.join('%.17g %.17g' % p for p in pts)))
sys.stdout.write('\n'.join(out) + '\n')
