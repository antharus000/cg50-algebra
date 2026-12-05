# fx-CG50 Algebra: calculus and algebra in one add-in

An all-in-one algebra and calculus add-in for the Casio fx-CG50 (PrizmSDK 0.6, C99), built
from `CG 50 template`. Type an expression with the calculator's own keys, pick a tool, and get
exact answers (roots, pi, e and logs stay symbolic) with the working out.

## Tools

| Tool | Does |
| --- | --- |
| Differentiate | f', f'' up to the 4th; product, chain and quotient rule shown |
| Integrate | table, linear and u-substitution, by parts, rational functions (partial fractions), trig powers, e^x with sin/cos, 1/sqrt(a^2 - x^2) |
| Definite integral | exact value (e.g. `e/2 - 1/2`, `pi/4`) and decimal; numeric fallback when there is no closed form; improper integrals are flagged |
| Area | between a curve and the x-axis (split at the roots), or between two curves |
| Volume of rev. | about the x-axis, exact in pi |
| Tangent/normal | at x = a, exact |
| Stationary pts | maxima, minima with exact coordinates where possible |
| Limit | l'Hopital (exact), one-sided numeric check, limits at infinity (`inf` key) |
| Series | Maclaurin / Taylor about a, exact coefficients |
| Exact value | a decimal to the simplest closed form: a/b, a sqrt(b), a pi, a e, a ln b, e^(a/b), (p + q sqrt(n))/r |
| Evaluate f(a) | exact and decimal |
| Expand, Factorise, Partial fractions, Simplify | rational functions of x |
| Solve / roots | any polynomial equation `lhs = rhs`: rational roots, surds, complex roots exactly (`1 +- 2i`), higher degrees numerically; letters stay symbolic (`kx^2 + 3x - 2`, roots in terms of k); the unknown can be a letter (`2kx - 3 = 0`, unknown k); non-polynomials by scanning for sign changes |
| Roots related | find the letter so the roots of a polynomial satisfy a relation: one root is m times the other, two roots add to s or multiply to t, differ by d, equal roots, sum of squares, sum or product of roots, two real roots or none (an inequality such as `-4 < k < 4`), arithmetic and geometric progressions and "one root is the sum of the others" for cubics. Shows the condition, its factorised form, the values, and the roots for each value |
| Determinant, Inverse, Singular when..., Eigenvalues | square matrices 2x2 to 4x4 whose entries may hold letters: `det = c^2 - 4 = (c - 2)(c + 2)`, "singular when c = -2 or 2", the inverse as adjugate over det with the values that break it, eigenvalues from the characteristic polynomial |

Results have STEPS (the working out) and GRAPH (f, and f' or F) tabs.

## Keys

The usual calculator keys type into the field: digits, `+ - * /`, `x`, `^`, x^2, `(` `)`, pi, root,
sin cos tan, sin^-1 cos^-1 tan^-1 (SHIFT), ln, log, e^x, 10^x. F1 to F6 add asin(, acos(, atan(,
abs(, e and inf. Alpha letters type unknowns; the `=` key writes equations. On Roots related, LEFT and RIGHT on the relation field change it. In the matrix grid RIGHT at the end of an entry moves to the next one. UP/DOWN change field, LEFT/RIGHT move the cursor, DEL deletes, AC clears,
EXE calculates, EXIT goes back. On the graph: arrows pan, + and - zoom, F1 resets.

## Design

* `src/expr.c` keeps expressions as hash-consed nodes in a static pool of 1100 nodes. Every
  constructor returns the canonical form (like terms merged, `x/y` as `x*y^-1`, `sqrt(12)` as
  `2*sqrt(3)`, exact trig values at multiples of pi/12), so equal expressions are the same ref
  and simplification is just construction. Children always have smaller indices than parents,
  so differentiation, substitution, expansion and evaluation are plain loops.
* `src/parse.c` (shunting-yard) and `src/exprint.c` (explicit stack) read and print text.
* `src/poly.c` and `src/algebra.c`: rational polynomials, rational roots, factorising, partial
  fractions. `src/integ.c`: the integrator. `src/ident.c`: exact value from a decimal.
  `src/calc.c`: every tool, from text to result lines. `src/ui.c`: the screens.
* Recursion: the engine has none except two guarded places: `ex_mul` and `ex_pow` call each
  other at most 6 levels deep, and the integrator recurses at most 9 levels. Peak stack on the
  emulated device is under 8 KB.
* `src/solve.c`: roots (Durand-Kerner for the numerical ones), relations between roots through Vieta's
  formulas, discriminants and `p(value)` substitutions, solved for the chosen letter; `src/matrix.c`: determinant
  by permutations (4x4 by Laplace on the first row), adjugate, characteristic polynomial.
* RAM is about 44 KB of the 48 KB allowed (`.bss`); no malloc, no libm, no libc members.

## Limits

Letters other than `x` and `e` are constants (parameters) in every tool: `d/dx kx^2` is `2kx`. Numbers are exact rationals up to 10^9. Integration is a set of methods
(see Tools), so some integrals report "No closed form found". The expression pool holds about
1100 nodes: an expression that expands past that reports "Too complex". Decimal to exact is a
search over common forms, so it is a good guess, not a proof: type more digits for a surer answer.

## Build and test

```powershell
powershell -ExecutionPolicy Bypass -File build.ps1
powershell -ExecutionPolicy Bypass -File tests\engine\run.ps1
powershell -ExecutionPolicy Bypass -File tests\mock\run.ps1
powershell -ExecutionPolicy Bypass -File tests\run_device_tests.ps1
```

* `tests/engine/run.ps1`: the C engine on the host (UBSan, signed and unsigned char) against Python
  oracles: 560 exact-value cases, 400 random expressions (parse, print and re-parse, evaluate,
  differentiate, expand), 85 integrals (each antiderivative differentiated back and compared),
  95 algebra cases, 121 tool-level regressions, 49 root and relation cases (each solution of a condition is
  checked by finding the polynomial's roots independently and testing the relation), 120 random matrices with a
  letter against Gaussian elimination, and a fuzz of 60 000 hostile inputs per run (730 000 in the long run).
* `tests/mock/run.ps1`: the real UI on key scripts against a mock of the OS.
* `tests/run_device_tests.ps1`: the linked image on an SH-4A emulator, frame by frame against
  the host build, with the RAM, stack and MAC checks.
