"""Independent check of Lemma C's B = -1/(2 pi), using the sign convention of m (bubble = -Re tr[S V_- S V_+],
V_+-(0,0) = i Z gamma_mu, S_{-1} = -i pslash/(Z p^2), Pi = -int M). For khat = x: Pi_00 - Pi_11 = 2B.
Integrand: 4 (p0 (p0+1) - p1 p1) / (p^2 (p+khat)^2), radial cutoff R (polar grid centred at 0)."""
import numpy as np
def run(R, nr=4000, nt=4000):
    out = 0.0
    for (a, b) in ((0.0, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, R)):
        x, w = np.polynomial.legendre.leggauss(nr)
        if b > 2.0:  # log-spaced tail
            u = 0.5 * (x + 1) * np.log(b / a) + np.log(a); r = np.exp(u); wr = w * 0.5 * np.log(b / a) * r
        else:
            r = 0.5 * (x + 1) * (b - a) + a; wr = w * 0.5 * (b - a)
        t = (np.arange(nt) + 0.5) * 2 * np.pi / nt; wt = 2 * np.pi / nt
        Rr, T = np.meshgrid(r, t, indexing="ij")
        p0, p1 = Rr * np.cos(T), Rr * np.sin(T)
        f = 4 * (p0 * (p0 + 1) - p1 * p1) / ((p0**2 + p1**2) * ((p0 + 1)**2 + p1**2))
        out += np.sum(f * Rr * wr[:, None]) * wt
    return out / (4 * np.pi**2)
for R in (1e2, 1e4):
    d = run(R)
    print(f"R={R:.0e}: Pi_00 - Pi_11 = {d:+.6f}  ->  B = {d/2:+.6f}   (-1/(2pi) = {-1/(2*np.pi):+.6f})")
