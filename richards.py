"""
richards.py
===========
1D Richards equation for a rooted soil column (mixed form, modified Picard iteration of Celia et al., 1990),
finite volumes of 1 cm, with two root water uptake models:

  feddes : S(z) = a(h) b(z) Tp, Feddes et al. (1978) stress function, parameters for cereals of Wesseling et
           al. (1991) as in the HYDRUS-1D database (h3 interpolated between -500 cm at Tp = 0.5 cm/d and -900 cm at
           Tp = 0.1 cm/d; h4 = -16000 cm). The soil is assumed to deliver whatever the roots ask until h < h3.
  flux   : matric flux potential model of de Jong van Lier et al. (2008): S(z) = rho(z) [M(h(z)) - M0], where M is
           the matric flux potential (zero at -15000 cm), rho(z) the geometry factor of the root-soil cylinder and
           M0 the value at the root surface, common to all depths, set so that the column delivers Tp; when M0
           reaches zero (root surface at -15000 cm) the uptake falls below Tp. Uptake is then limited by how fast
           the soil conducts water to the roots, so the unsaturated conductivity enters.

Column: 100 cm, no flux at the surface (dry spell, closed canopy, soil evaporation neglected), free drainage at
the bottom. Elevation z upwards, q = -K (dh/dz + 1).
"""
import numpy as np
from scipy.linalg import solve_banded

L_COL, DZ = 100.0, 1.0


def roots(depth, l0=3.0, lam=20.0, zmax=80.0):
    """Root length density (cm/cm3): l0 exp(-depth/lam) down to zmax (assumed, see README)."""
    return np.where(depth <= zmax, l0 * np.exp(-depth / lam), 0.0)


def rho_factor(L, r0=0.015, a=0.53):
    """Geometry factor (1/cm2) of de Jong van Lier et al. (2008); rm = half the distance between roots."""
    rho = np.zeros_like(L)
    ok = L > 0
    rm = 1 / np.sqrt(np.pi * L[ok])
    rho[ok] = 4 / (r0 ** 2 - a ** 2 * rm ** 2 + 2 * (rm ** 2 + r0 ** 2) * np.log(a * rm / r0))
    return rho


def feddes_alpha(h, tp):
    h3h, h3l, r2h, r2l, h4 = -500.0, -900.0, 0.5, 0.1, -16000.0
    h3 = h3h + (h3l - h3h) * np.clip((r2h - tp) / (r2h - r2l), 0, 1)
    a = np.ones_like(h)
    dry = h < h3
    a[dry] = np.clip((h[dry] - h4) / (h3 - h4), 0, 1)
    return a


def uptake(model, soil, h, tp, L, rho):
    if model == "feddes":
        beta = L / np.sum(L * DZ)
        return feddes_alpha(h, tp) * beta * tp
    M = soil.M_h(h)
    def deliv(m0):
        return np.sum(rho * np.maximum(M - m0, 0) * DZ)
    if deliv(0.0) <= tp:
        return rho * M
    lo, hi = 0.0, M.max()
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if deliv(mid) > tp else (lo, mid)
    return rho * np.maximum(M - 0.5 * (lo + hi), 0)


def run(soil, model, h_init=-100.0, tp=0.4, days=40.0, dt_max=0.01, out_every=0.25, tol=0.01, l0=3.0, r0=0.015):
    n = int(L_COL / DZ)
    z = (np.arange(n) + 0.5) * DZ                     # elevation of cell centres (bottom = 0)
    depth = L_COL - z
    L = roots(depth, l0=l0)
    rho = rho_factor(L, r0=r0)
    h = np.full(n, h_init)
    t, dt = 0.0, 1e-5
    w0 = np.sum(soil.theta_h(h)) * DZ
    cum_up = cum_dr = 0.0
    rec = {"t": [0.0], "ta": [], "storage": [w0]}
    next_out = out_every
    while t < days - 1e-12:
        dt = min(dt, days - t)
        S = uptake(model, soil, h, tp, L, rho)             # 1/d, explicit over the step
        th_old = soil.theta_h(h)
        hm = h.copy()
        ok = False
        for it in range(30):
            Km = soil.K_h(hm)
            Ki = 0.5 * (Km[1:] + Km[:-1])                  # interfaces i+1/2 (between i and i+1)
            C = soil.C_h(hm)
            thm = soil.theta_h(hm)
            # assemble: C (h_new - hm) / dt + [q_{i+1/2} - q_{i-1/2}] / dz = -(thm - th_old)/dt - S
            A = np.zeros((3, n))
            rhs = -(thm - th_old) / dt - S + C * hm / dt
            diag = C / dt
            up = np.zeros(n); lowr = np.zeros(n)
            # interface i+1/2: q = -Ki ((h_{i+1} - h_i)/dz + 1)
            g = Ki / DZ ** 2
            diag[:-1] += g; up[:-1] = -g                    # contribution to cell i from interface above
            diag[1:] += g; lowr[1:] = -g                    # contribution to cell i+1 from interface below
            rhs[:-1] += Ki / DZ                             # gravity terms
            rhs[1:] -= Ki / DZ
            # bottom: free drainage q_bot = -K(h_0); top: q = 0
            rhs[0] -= Km[0] / DZ
            A[0, 1:] = up[:-1]
            A[1] = diag
            A[2, :-1] = lowr[1:]
            hn = solve_banded((1, 1), A, rhs)
            hn = np.minimum(hn, 0.0)
            err = np.max(np.abs(hn - hm))
            hm = hn
            if err < tol:
                ok = True
                break
        if not ok:
            dt *= 0.5
            if dt < 1e-9:
                raise RuntimeError("time step collapsed")
            continue
        q_bot = -soil.K_h(hm[0])                           # cm/d, downward negative
        h = hm
        t += dt
        cum_up += np.sum(S * DZ) * dt
        cum_dr += -q_bot * dt
        rec.setdefault("ta_t", []).append((t, np.sum(S * DZ)))
        if t >= next_out - 1e-12:
            rec["t"].append(t); rec["storage"].append(np.sum(soil.theta_h(h)) * DZ)
            next_out += out_every
        dt = min(dt * (1.3 if it < 4 else (0.7 if it > 10 else 1.0)), dt_max)
    w1 = np.sum(soil.theta_h(h)) * DZ
    tt = np.array([a for a, _ in rec["ta_t"]]); ta = np.array([b for _, b in rec["ta_t"]])
    return dict(t=tt, ta=ta, tp=tp, cum_up=cum_up, cum_dr=cum_dr, w0=w0, w1=w1,
                balance_error=(w0 - w1) - (cum_up + cum_dr), h_end=h, depth=depth)
