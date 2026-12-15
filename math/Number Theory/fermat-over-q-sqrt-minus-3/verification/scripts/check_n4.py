"""Check the n = 4 proof (Proposition 3.2; Wren, letter 11, 2026-12-15) by computer.
1. With s^2 = t^4 - 1, X = 2/(t^2 - s), Y = 2tX lies on E2: Y^2 = X^3 + 4X.
2. 2-isogenies: (x,y) -> (y^2/x^2, y(b - x^2)/x^2) maps y^2 = x^3 + b x to Y^2 = X^3 - 4b X,
   for b = 4 (E2 -> x^3 - 16x) and b = 36 (twist -> x^3 - 144x); scalings to x^3 - x and x^3 - 9x.
3. The (-3)-twist of E2: -3 y^2 = x^3 + 4x is isomorphic to y^2 = x^3 + 36x.
4. #E2(F_7) = 8, #E2(F_19) = 20; 7 and 19 split in Q(sqrt-3); disc(E2) = -2^12.
5. {O, (0,0), (2, +-4)} lie on E2; (2, +-4) give t = +-1 and s = 0.
Control: a wrong map (Y = tX) must fail check 1.
"""
import sympy as sp
s, t, x, y, u, v = sp.symbols('s t x y u v')
X = 2 / (t**2 - s); Y = 2 * t * X
num = sp.numer(sp.together(Y**2 - X**3 - 4 * X))
print("1 point on E2 (mod s^2 - t^4 + 1):", sp.rem(sp.expand(num), s**2 - t**4 + 1, s) == 0)
Yb = t * X
numb = sp.numer(sp.together(Yb**2 - X**3 - 4 * X))
print("1 control (Y = tX) fails:", sp.rem(sp.expand(numb), s**2 - t**4 + 1, s) != 0)
for b in (4, 36):
    Xi = y**2 / x**2; Yi = y * (b - x**2) / x**2
    e = sp.numer(sp.together(Yi**2 - (Xi**3 - 4 * b * Xi)))
    print(f"2 isogeny b={b} lands on Y^2 = X^3 - {4*b}X:", sp.rem(sp.expand(e), y**2 - x**3 - b * x, y) == 0)
# scalings: x^3 - 16x with (x, y) = (4u, 8v) -> v^2 = u^3 - u; x^3 - 144x with (4u, 8v) -> v^2 = u^3 - 9u
print("2 scale 16 -> 1:", sp.expand(((8 * v)**2 - ((4 * u)**3 - 16 * 4 * u)) / 64 - (v**2 - u**3 + u)) == 0)
print("2 scale 144 -> 9:", sp.expand(((8 * v)**2 - ((4 * u)**3 - 144 * 4 * u)) / 64 - (v**2 - u**3 + 9 * u)) == 0)
# 3 twist: -3y^2 = x^3 + 4x; put x = -3u, y = 3v: -27v^2 = -27u^3 - 12u -> v^2 = u^3 + (4/9)u; then u = U/... use the
# standard d^2 scaling instead: d y^2 = x^3 + 4x with x = X/d, y = Y/d^2 gives Y^2 = X^3 + 4 d^2 X.
d = -3
tw = sp.expand(d * (v / d**2)**2 - ((u / d)**3 + 4 * (u / d)))
print("3 twist -> Y^2 = X^3 + 36X:", sp.expand(tw * d**3 - (v**2 - u**3 - 36 * u)) == 0)
def count(a, b, p):
    c = 1
    for X0 in range(p):
        for Y0 in range(p):
            if (Y0 * Y0 - (X0**3 + a * X0 + b)) % p == 0:
                c += 1
    return c
print("4 #E2(F_7) =", count(4, 0, 7), "; #E2(F_19) =", count(4, 0, 19))
print("  7, 19 split in Q(sqrt-3):", [pow(-3 % q, (q - 1) // 2, q) == 1 for q in (7, 19)],
      "; disc E2 =", sp.factorint(-16 * (4 * 4**3)))
print("5 torsion points on E2:", [(X0, Y0, Y0**2 == X0**3 + 4 * X0) for X0, Y0 in ((0, 0), (2, 4), (2, -4))],
      "; t = Y/(2X) at (2,+-4):", [sp.Rational(Y0, 2 * 2) for Y0 in (4, -4)])
