"""
01_rye_dry_spell.py
===================
How many days of transpiration does amorphous silica save a rye crop in a dry spell? The soil hydraulic curves
are the Peters-Durner-Iden fits published for a sandy soil of the ZALF station Muencheberg, without and with
1 and 5 % Aerosil 300 (Zarebanadkouki et al., 2022, Table 2). The same curves are run through a 1 m soil column
with rye roots, under two root water uptake models:

  - Feddes et al. (1978) stress function: uptake depends on the pressure head only;
  - matric flux potential model (de Jong van Lier et al., 2008): uptake is limited by how fast the soil
    conducts water to the roots, so the unsaturated hydraulic conductivity enters.

Scenario (assumed, see README): 40 days without rain, potential transpiration 0.4 cm/d, closed canopy (no soil
evaporation), roots L(z) = 3 exp(-z / 20 cm) cm/cm3 down to 80 cm, root radius 0.15 mm, start at h = -100 cm
(close to field capacity), free drainage at 1 m.

Checks: the plant-available water of the published curves (field capacity of Assouline and Or, 2014; wilting
at -15000 cm) is reproduced (+21 % and +99 % in the paper); water balance; time step halved.
Output: results/01_rye_dry_spell.json, results/01_series.npz, figures/01_rye_dry_spell.png. Run time: about 2
minutes (python 01_rye_dry_spell.py --figure-only redraws the figure in a few seconds).
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import plotstyle
from pdi import PARAMS, PDI, H_WILT, field_capacity_head
from richards import run

ROOT = Path(__file__).resolve().parent
COLORS = {"Control": plotstyle.INK_2, "1 % Aerosil 300": plotstyle.C1, "5 % Aerosil 300": plotstyle.C2}
MODELS = {"flux": "conductivity-limited (matric flux potential)", "feddes": "Feddes (pressure head only)"}
SENSITIVITY = [("root length density x 0.5", dict(l0=1.5)), ("root length density x 2", dict(l0=6.0)),
               ("root radius 0.1 mm", dict(r0=0.01)), ("root radius 0.3 mm", dict(r0=0.03)),
               ("Tp 0.3 cm/d", dict(tp=0.3)), ("Tp 0.5 cm/d", dict(tp=0.5)),
               ("start at -63 cm", dict(h_init=-63.0)), ("start at -200 cm", dict(h_init=-200.0))]


def deficit_days(r):
    """Transpiration deficit expressed in days of full transpiration: int (1 - Ta/Tp) dt."""
    dt = np.diff(np.concatenate([[0.0], r["t"]]))
    return float(np.sum((1 - r["ta"] / r["tp"]) * dt))


def onset_day(r, level=0.95):
    rel = r["ta"] / r["tp"]
    return float(r["t"][np.argmax(rel < level)]) if np.any(rel < level) else None


def main():
    soils = {k: PDI(**p) for k, p in PARAMS.items()}
    res = {"paw": {}, "runs": {}, "sensitivity": {}, "checks": {}}
    base = None
    for k, s in soils.items():
        hfc = field_capacity_head(**PARAMS[k])
        paw = float(s.theta_h(-hfc) - s.theta_h(-H_WILT))
        base = base or paw
        res["paw"][k] = dict(h_fc_cm=float(hfc), paw=paw, ratio_to_control=paw / base)
        print(f"{k:16s} field capacity at -{hfc:.0f} cm, plant-available water {paw:.3f} ({paw / base:.2f} x control)")
    series = {}
    for k, s in soils.items():
        for m in MODELS:
            r = run(s, m)
            series[(k, m)] = r
            res["runs"][f"{k} | {m}"] = dict(deficit_days=deficit_days(r), onset_day=onset_day(r),
                                            uptake_cm=r["cum_up"], drainage_cm=r["cum_dr"],
                                            balance_error_cm=float(r["balance_error"]))
            print(f"  {k:16s} {m:6s}: deficit {deficit_days(r):5.1f} d, stress from day {onset_day(r)}, "
                  f"uptake {r['cum_up']:.2f} cm, drainage {r['cum_dr']:.2f} cm, balance error {r['balance_error']:.1e} cm")
    c, a1 = "Control", "1 % Aerosil 300"
    for m in MODELS:
        res["runs"][f"saved by {a1} | {m}"] = (res["runs"][f"{c} | {m}"]["deficit_days"]
                                               - res["runs"][f"{a1} | {m}"]["deficit_days"])
    for lab, kw in SENSITIVITY:
        row = {}
        for m in MODELS:
            row[m] = deficit_days(run(soils[c], m, **kw)) - deficit_days(run(soils[a1], m, **kw))
        res["sensitivity"][lab] = row
        print(f"  sensitivity {lab:26s}: saved {row['flux']:5.1f} d (flux), {row['feddes']:5.1f} d (Feddes)")
    for m in MODELS:
        fine = run(soils[a1], m, dt_max=0.0025, tol=0.001)
        res["checks"][f"time step / 4, {m}: change in deficit (d)"] = deficit_days(fine) - deficit_days(series[(a1, m)])
    (ROOT / "results").mkdir(exist_ok=True)
    np.savez_compressed(ROOT / "results" / "01_series.npz", **{f"{k}|{m}|{x}": series[(k, m)][x] for (k, m) in series
                                                               for x in ("t", "ta")})
    json.dump(res, open(ROOT / "results" / "01_rye_dry_spell.json", "w"), indent=1)
    figure(soils, series, res)


def figure(soils, series, res):
    """Retention and conductivity curves as published, and the relative transpiration of rye."""
    plotstyle.apply()
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(11.5, 4.3))
    psi = np.logspace(0, np.log10(H_WILT), 300)
    for k, s in soils.items():
        a1.plot(psi, s.theta_h(-psi), color=COLORS[k], label=k)
        a2.plot(psi, s.K_h(-psi), color=COLORS[k], label=k)
    for ax_ in (a1, a2):
        ax_.set_xscale("log")
        ax_.set_xlabel("Suction |h| (cm)")
    a1.set_ylabel("Water content (cm³/cm³)")
    a1.set_title("Retention: silica holds more water,\nmostly at high suction", loc="left")
    a1.legend(loc="lower left")
    a2.set_yscale("log")
    a2.set_ylim(1e-12, 1e3)
    a2.set_ylabel("Hydraulic conductivity (cm/d)")
    a2.set_title("Conductivity: silica keeps the drying\nsoil conductive", loc="left")
    for k in soils:
        for m, ls in (("flux", "-"), ("feddes", "--")):
            r = series[(k, m)]
            a3.plot(r["t"], r["ta"] / r["tp"], ls, color=COLORS[k], lw=2 if m == "flux" else 1.5)
    a3.plot([], [], "-", color=plotstyle.INK_2, label="conductivity-limited uptake")
    a3.plot([], [], "--", color=plotstyle.INK_2, lw=1.5, label="Feddes uptake")
    a3.legend(loc="upper left", ncol=2, handlelength=1.8, columnspacing=1.0, borderaxespad=0.2)
    a3.text(39.5, 1.025, "5 %, conductivity-limited: no stress", ha="right", va="bottom", fontsize=9, color=plotstyle.INK_2)
    a3.set_ylim(0, 1.3)
    a3.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    a3.set_xlim(0, 40)
    a3.set_xlabel("Days without rain")
    a3.set_ylabel("Actual / potential transpiration")
    sf = res["runs"]["saved by 1 % Aerosil 300 | flux"]
    sd = res["runs"]["saved by 1 % Aerosil 300 | feddes"]
    a3.set_title(f"Rye in a 40-day dry spell: 1 % silica saves\n{sf:.0f} days of transpiration, Feddes sees {sd:.0f}",
                 loc="left")
    fig.tight_layout()
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(ROOT / "figures" / "01_rye_dry_spell.png")


if __name__ == "__main__":
    import sys
    if "--figure-only" in sys.argv:            # redraw from results/ in a few seconds
        res = json.load(open(ROOT / "results" / "01_rye_dry_spell.json"))
        z = np.load(ROOT / "results" / "01_series.npz")
        series = {}
        for key in z.files:
            k, m, x = key.split("|")
            series.setdefault((k, m), {"tp": 0.4})[x] = z[key]
        figure({k: PDI(**p) for k, p in PARAMS.items()}, series, res)
    else:
        main()
