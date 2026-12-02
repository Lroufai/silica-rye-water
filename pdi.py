"""
pdi.py
======
Peters-Durner-Iden (PDI) soil hydraulic functions (Peters, 2013; Iden and Durner, 2014), van Genuchten
capillary part, as fitted in HYPROP-FIT. Pressure head h in cm (negative in unsaturated soil), K in cm/d.

theta(h) = (theta_s - theta_r) S_cap(h) + theta_r S_ad(h)
  Gamma(h) = [1 + (alpha |h|)^n]^(-m), m = 1 - 1/n;   S_cap = (Gamma - Gamma0) / (1 - Gamma0), Gamma0 = Gamma(h0)
  S_ad(x)  = 1 + [x - x_a + b ln(1 + exp((x_a - x) / b))] / (x_a - x_0),  x = log10|h|, x_a = log10(1/alpha),
             x_0 = pF_dry = log10 h0,  b = 0.1 + 0.2 / n^2 [1 - exp(-(theta_r / (theta_s - theta_r))^2)]
K(h) = Ks [(1 - omega) K_cap(h) + omega K_film(h)]
  K_cap  = S_cap^tau [ int_0^S_cap dS / |h| / int_0^1 dS / |h| ]^2        (Mualem, integrated numerically)
  K_film = (h0 / h_a)^(a (1 - S_ad)),  h_a = 1/alpha
Isothermal vapour conductivity is left out (it matters only far below the wilting point).

The functions are tabulated once on a log-spaced grid of |h| and interpolated (log K, theta, log M).
"""
import numpy as np

# Zarebanadkouki, Hosseini, Gerke and Schaller (2022), Front. Environ. Sci. 10:935012, Table 2:
# sandy soil, Ap1 horizon (0-25 cm) of the ZALF experimental station Muencheberg; Aerosil 300 at 1 and 5 % (w/w)
PARAMS = {
    "Control":          dict(alpha=0.02, n=3.71, theta_r=0.10, theta_s=0.41, pf_dry=5.00, ks=500.00, tau=0.31,  omega=0.00, a=-2.78),
    "1 % Aerosil 300":  dict(alpha=0.02, n=3.93, theta_r=0.18, theta_s=0.41, pf_dry=5.26, ks=19.00,  tau=-0.78, omega=0.02, a=-2.38),
    "5 % Aerosil 300":  dict(alpha=0.02, n=3.41, theta_r=0.38, theta_s=0.53, pf_dry=5.31, ks=12.02,  tau=-1.00, omega=0.10, a=-2.42),
}
H_WILT = 15000.0          # cm, permanent wilting point used in the paper


class PDI:
    def __init__(self, alpha, n, theta_r, theta_s, pf_dry, ks, tau, omega, a, npts=4000):
        self.p = dict(alpha=alpha, n=n, theta_r=theta_r, theta_s=theta_s, pf_dry=pf_dry, ks=ks, tau=tau, omega=omega, a=a)
        m = 1 - 1 / n
        h0 = 10 ** pf_dry
        psi = np.logspace(-3, pf_dry, npts)                      # |h|, cm
        gam = lambda s: (1 + (alpha * s) ** n) ** (-m)
        g0 = gam(h0)
        s_cap = np.clip((gam(psi) - g0) / (1 - g0), 0, 1)
        x, xa, x0 = np.log10(psi), np.log10(1 / alpha), pf_dry
        b = 0.1 + 0.2 / n ** 2 * (1 - np.exp(-(theta_r / (theta_s - theta_r)) ** 2))
        s_ad = 1 + (x - xa + b * np.log1p(np.exp((xa - x) / b))) / (xa - x0)
        s_ad = np.clip(s_ad, 0, 1)
        theta = (theta_s - theta_r) * s_cap + theta_r * s_ad
        # Mualem integral: I(psi) = int_psi^psi0 (1/psi') (-dS_cap/dpsi') dpsi'  (trapezoid on the log grid)
        dS = -np.diff(s_cap)                                     # >= 0, from wet to dry
        mid = np.sqrt(psi[1:] * psi[:-1])
        contrib = dS / mid
        integ = np.concatenate([np.cumsum(contrib[::-1])[::-1], [0.0]])   # from psi to the dry end
        # the wet end below psi = 1e-3 cm holds no capillary change (alpha*psi << 1)
        k_cap = np.zeros_like(s_cap)
        pos = s_cap > 0
        k_cap[pos] = s_cap[pos] ** tau * (integ[pos] / integ[0]) ** 2
        k_film = (h0 * alpha) ** (a * (1 - s_ad))
        K = ks * ((1 - omega) * k_cap + omega * k_film)
        K = np.maximum(K, 1e-30)
        self.psi, self.theta, self.K = psi, theta, K
        self.lpsi = np.log10(psi)
        # matric flux potential M(h) = int_{-H_WILT}^{h} K dh (cm^2/d), zero at the wilting point
        dM = 0.5 * (K[1:] + K[:-1]) * np.diff(psi)
        Mcum = np.concatenate([[0.0], np.cumsum(dM)])            # from wet end to psi
        Mw = np.interp(np.log10(H_WILT), self.lpsi, Mcum)
        self.M = np.maximum(Mw - Mcum, 0.0)                     # M(psi) for psi < H_WILT, 0 beyond
        self.theta_s = theta_s

    def _tab(self, h, arr, log=False):
        psi = np.clip(np.abs(np.minimum(h, -1e-3)), 1e-3, self.psi[-1])
        lp = np.log10(psi)
        if log:
            return 10 ** np.interp(lp, self.lpsi, np.log10(arr))
        return np.interp(lp, self.lpsi, arr)

    def theta_h(self, h):
        return self._tab(h, self.theta)

    def K_h(self, h):
        return self._tab(h, self.K, log=True)

    def M_h(self, h):
        return self._tab(h, self.M)

    def C_h(self, h, dh=1e-4):
        """Specific moisture capacity d theta / dh (1/cm), by a relative central difference in log|h|."""
        psi = np.clip(np.abs(np.minimum(h, -1e-3)), 1e-3, self.psi[-1])
        e = 1 + 1e-3
        return (self.theta_h(-psi / e) - self.theta_h(-psi * e)) / (psi * e - psi / e)


def field_capacity_head(alpha, n, **_):
    """Assouline and Or (2014): |h_FC| = (1/alpha) ((n - 1)/n)^((1 - 2n)/n)."""
    return (1 / alpha) * ((n - 1) / n) ** ((1 - 2 * n) / n)
