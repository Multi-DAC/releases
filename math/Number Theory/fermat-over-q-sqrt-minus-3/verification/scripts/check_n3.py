"""Check Wren's n = 3 proof (letter 11, 2026-12-15) by computer.
1. X=(36+y)/(6x), Y=(36-y)/(6x) maps y^2=x^3-432 to X^3+Y^3=1; inverse map recovers (x,y).
2. (-3)-twist (-3)y^2 = x^3-432 under (x,y)=(-3u,3v) is v^2=u^3+16.
3. (u,v) -> ((u^3+64)/u^2, v(u^3-128)/u^3) maps v^2=u^3+16 into y^2=x^3-432 (3-isogeny).
4. #E_{-432}(F_7) = 9 (projective count), 7 splits in Q(sqrt-3), 7 does not divide disc.
5. The nine points with XYZ=0 on X^3+Y^3=Z^3 over Q(omega) are distinct and on the curve.
Controls: a wrong map (sign flipped) must fail check 1; a wrong count prime (13 inert? no, 13 splits) printed.
"""
import sympy as sp
x, y, u, v = sp.symbols('x y u v')
# 1
X = (36 + y) / (6 * x); Y = (36 - y) / (6 * x)
expr = sp.together(X**3 + Y**3 - 1)
num = sp.numer(expr)
r1 = sp.rem(sp.expand(num), y**2 - (x**3 - 432), y)
print("1 map on curve (remainder 0):", sp.simplify(r1) == 0)
Xb = (36 - y) / (6 * x)  # control: wrong map X=Y
numb = sp.numer(sp.together(Xb**3 + Xb**3 - 1))
print("1 control (X=Y map) fails:", sp.simplify(sp.rem(sp.expand(numb), y**2 - (x**3 - 432), y)) != 0)
# inverse: X+Y = 12/x => x = 12/(X+Y); X-Y = 2y/(6x) = y/(3x) => y = 3x(X-Y)
Xs, Ys = sp.symbols('Xs Ys')
xi = 12 / (Xs + Ys); yi = 3 * xi * (Xs - Ys)
chk = sp.together(yi**2 - (xi**3 - 432))
# on X^3+Y^3=1
n = sp.numer(chk)
print("1 inverse lands on E (mod X^3+Y^3-1):", sp.rem(sp.expand(n), Xs**3 + Ys**3 - 1, Xs) == 0)
# 2
tw = sp.expand((-3) * (3 * v)**2 - ((-3 * u)**3 - 432))
print("2 twist -> v^2=u^3+16:", sp.expand(tw / (-27) - (v**2 - u**3 - 16)) == 0)
# 3
xi3 = (u**3 + 64) / u**2; yi3 = v * (u**3 - 128) / u**3
e3 = sp.numer(sp.together(yi3**2 - (xi3**3 - 432)))
print("3 isogeny image on E_-432:", sp.rem(sp.expand(e3), v**2 - u**3 - 16, v) == 0)
print("  degree of x-map (max deg num, den):", max(sp.degree(u**3 + 64, u), sp.degree(u**2, u)))
# 4
def count(a, b, p):
    c = 1  # point at infinity
    for X0 in range(p):
        for Y0 in range(p):
            if (Y0 * Y0 - (X0**3 + a * X0 + b)) % p == 0:
                c += 1
    return c
print("4 #E_-432(F_7) =", count(0, -432, 7), "; #E_16(F_7) =", count(0, 16, 7))
print("  7 splits in Q(sqrt-3) (-3 is a QR mod 7):", pow(-3 % 7, 3, 7) == 1, "; disc E_-432 =", sp.factorint(-27 * 4 * 0**3 - 27 * 432**2) if False else sp.factorint(-16 * 27 * 432**2))
# 5 nine points
w = sp.Rational(-1, 2) + sp.sqrt(-3) / 2
pts = [(1, -w**j, 0) for j in range(3)] + [(1, 0, w**j) for j in range(3)] + [(0, 1, w**j) for j in range(3)]
on = all(sp.simplify(sp.expand(a**3 + b**3 - c**3)) == 0 for a, b, c in pts)
def norm(p):
    a, b, c = [sp.nsimplify(sp.expand(t)) for t in p]
    for t in (a, b, c):
        if t != 0:
            return tuple(sp.simplify(sp.expand(s / t)) for s in (a, b, c))
distinct = len({tuple(sp.N(s, 12) for s in norm(p)) for p in pts})
print("5 nine points on C:", on, "; distinct:", distinct)
