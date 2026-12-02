"""Refute3: PI-T-LEMMA.md l.192 says M^(-2)(u,khat) - M^(-2)(u,0) is integrable near u = 0. Test absolute integrability:
int_{eps<|u|<0.5} |D_00(u)| d^2u with D = M(u,khat) - M(u,0), continuum M_{mn}(u,k) = 2(u_m q_n + u_n q_m - d_mn u.q)/(u^2 q^2), q = u+k.
If integrable, the values converge as eps -> 0; if ~1/|u|^2, they grow like 2*pi*c*ln(1/eps)."""
import numpy as np
def M00(u0, u1, k0, k1):
    q0, q1 = u0 + k0, u1 + k1
    uq = u0 * q0 + u1 * q1
    return 2 * (2 * u0 * q0 - uq) / ((u0**2 + u1**2) * (q0**2 + q1**2))
th = (np.arange(4000) + 0.5) * 2 * np.pi / 4000
for eps in (1e-2, 1e-4, 1e-6, 1e-8):
    s = np.linspace(np.log(eps), np.log(0.5), 4000); ds = s[1] - s[0]
    r = np.exp(s)[:, None]
    u0, u1 = r * np.cos(th), r * np.sin(th)
    D = M00(u0, u1, 1.0, 0.0) - M00(u0, u1, 0.0, 0.0)
    absint = np.sum(np.abs(D) * r**2) * ds * (2 * np.pi / 4000)
    sgnint = np.sum(D * r**2) * ds * (2 * np.pi / 4000)
    print(f"eps={eps:.0e}: int |D| = {absint:8.4f}   int D (radial) = {sgnint:+.6f}")
