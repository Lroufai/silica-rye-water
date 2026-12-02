# silica-rye-water

[![tests](https://github.com/Lroufai/silica-rye-water/actions/workflows/tests.yml/badge.svg)](https://github.com/Lroufai/silica-rye-water/actions/workflows/tests.yml) ![Python 3.12+](https://img.shields.io/badge/python-3.12%2B-blue) [![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

**From one root to a rye crop: how many days of drought stress amorphous silica saves, from measured soil hydraulic curves.**

Amorphous silica (ASi) raises the water a sandy soil holds and keeps it conductive as it dries. In a single-root simulation, 1 % Aerosil 300 delayed wilting by 17 hours (Zarebanadkouki et al., 2022). This repository takes the same published curves to the scale of a crop. It runs a 1 m rooted soil column through a dry spell, and compares two ways of computing root water uptake. In the first, uptake depends on the pressure head only (Feddes). In the second, uptake is limited by how fast the soil conducts water to the roots (matric flux potential).

| File | What it does | Checked against |
|---|---|---|
| `pdi.py` | Peters-Durner-Iden retention and conductivity functions (capillary, adsorbed and film water), matric flux potential | The plant-available water published for the same curves (+21 % and +99 %) |
| `richards.py` | 1D Richards equation (mixed form, modified Picard), free drainage, Feddes and matric flux potential uptake | Water balance; time step; steady-rate root geometry factor |
| `01_rye_dry_spell.py` | Rye in a 40-day dry spell on the Müncheberg sand, without and with 1 and 5 % Aerosil 300 | Script checks and `tests/` |

## What the published curves imply for rye

| 40 days without rain, potential transpiration 4 mm/d | Control | 1 % Aerosil 300 | 5 % Aerosil 300 |
|---|---|---|---|
| Transpiration deficit, conductivity-limited uptake (days of full transpiration) | 28.6 | 11.3 | 0.0 |
| Transpiration deficit, Feddes (days) | 25.7 | 20.1 | 9.8 |
| Water taken up by the crop, conductivity-limited (mm) | 46 | 115 | 160 |

- **1 % Aerosil 300 saves 17 days of transpiration when uptake is limited by conductivity, 6 days under Feddes.** The Feddes function sees only how much water the soil holds at a given suction. The conductivity-limited model also sees that the treated sand keeps delivering water to the roots as it dries.
- **The difference holds across the assumptions.** With the root length density halved or doubled, root radius 0.1 to 0.3 mm, potential transpiration 3 to 5 mm/d and a start at −63 to −200 cm, 1 % Aerosil 300 saves 14 to 22 days with the conductivity-limited model and 5 to 7 days with Feddes.
- **It is decided at the dry end.** The untreated sand stops delivering water when its root zone reaches about −300 cm. The treated sand keeps delivering until most of its root zone is near −10 000 cm. There the conductivity comes from the fitted film-flow term, beyond the range of tensiometer-based evaporation measurements (about −1000 cm). Measuring conductivity in that dry range would decide how large the benefit is.

![Rye dry spell](figures/01_rye_dry_spell.png)

## Methods

**Soil hydraulic functions.** Peters-Durner-Iden model with the van Genuchten capillary part (Peters, 2013; Iden and Durner, 2014): water content = (θs − θr) S_cap + θr S_ad. Conductivity = Ks [(1 − ω) K_cap + ω K_film], with the Mualem capillary conductivity integrated numerically and the film conductivity (h0/ha)^(a(1 − S_ad)). Isothermal vapour flow is left out.

**Root water uptake.**
- *Feddes et al. (1978)*: uptake = α(h) × root fraction × Tp, with the parameters for cereals of Wesseling et al. (1991), as in the HYDRUS-1D database. These are h3 = −500 cm at Tp = 5 mm/d and −900 cm at 1 mm/d, interpolated to −600 cm at 4 mm/d, and h4 = −16000 cm; there is no compensation.
- *Matric flux potential* (de Jong van Lier et al., 2008): uptake = ρ(z) [M(h) − M0], where M = ∫K dh is zero at −15000 cm. ρ = 4 / (r0² − a² rm² + 2 (rm² + r0²) ln(a rm / r0)), with rm = (π L)^(−1/2) and a = 0.53. M0, the value at the root surface, is common to all depths and set so that the column delivers Tp. When M0 reaches zero (root surface at −15000 cm), uptake falls below Tp.

**Column.** 100 cm in 1 cm cells. There is no flux at the surface (closed canopy; soil evaporation neglected) and free drainage at the bottom. The uptake is explicit over each time step (at most 0.01 d).

**Constants and where they come from**

| Quantity | Value | Source |
|---|---|---|
| PDI parameters (α, n, θr, θs, pF of oven dryness, Ks, τ, ω, a) | Table 2 | Zarebanadkouki et al. (2022): Ap1 horizon (0–25 cm) of the ZALF experimental station Müncheberg; Aerosil 300 at 1 and 5 % (w/w); fitted to HYPROP data |
| Field capacity (for plant-available water only) | −84 to −90 cm | Assouline and Or (2014), as in the paper |
| Wilting point | −15000 cm | As in the paper |
| Feddes parameters, cereals | see above | Wesseling et al. (1991) |
| a in ρ | 0.53 | de Jong van Lier et al. (2008) |
| Potential transpiration | 4 mm/d | Assumed: a closed rye canopy in late spring; 3 and 5 mm/d in the sensitivity runs |
| Root length density | 3 exp(−z / 20 cm) cm/cm³ down to 80 cm | Assumed, typical order for cereals; halved and doubled in the sensitivity runs |
| Root radius | 0.15 mm | Assumed, fine cereal roots; 0.1 and 0.3 mm in the sensitivity runs |
| Initial state | h = −100 cm | Close to field capacity in all three soils |

## Checks

- **The published curves are read correctly.** The plant-available water between the field capacity of Assouline and Or (2014) and −15000 cm is 1.21 and 2.00 times the control for 1 and 5 % Aerosil 300. The paper reports +21 % and +99 %.
- **Water balance.** Storage change equals uptake plus drainage to within 3 × 10⁻⁵ cm over 40 days.
- **Time step.** Dividing the maximum time step by four and tightening the iteration tolerance tenfold changes the deficits by 0.002 days.
- **Tests.** The tests cover the shapes of the hydraulic functions, the published plant-available water, the root geometry factor against the steady-rate derivation, the Feddes function, the delivery of Tp in wet soil and the water balance.

## Assumptions and limits

- The curves come from repacked laboratory samples. The published α is rounded to 0.02 cm⁻¹, and conductivity at high suction comes from the fitted model rather than from measurements.
- One soil, one dry spell, no rain, no root growth, no osmotic stress, no vapour flow.
- The two uptake models differ in more than conductivity. The matric flux potential model shifts uptake to wetter layers, and the Feddes model as used here does not. The comparison that matters is the benefit of silica within each model.
- This is a worked example with published curves, not a prediction for a field. The next step is to run it with retention and conductivity curves measured on the soils and ASi products of a field experiment, and check it against soil moisture and transpiration there.

## Run it

```bash
pip install -r requirements.txt
python 01_rye_dry_spell.py      # about 2 min
python -m pytest -q tests       # about 2 s
```

## References

- Assouline, S., and Or, D. (2014). The concept of field capacity revisited: Defining intrinsic static and dynamic criteria for soil internal drainage dynamics. *Water Resources Research*, 50, 4787-4802.
- Celia, M. A., Bouloutas, E. T., and Zarba, R. L. (1990). A general mass-conservative numerical solution for the unsaturated flow equation. *Water Resources Research*, 26(7), 1483-1496.
- de Jong van Lier, Q., van Dam, J. C., Metselaar, K., de Jong, R., and Duijnisveld, W. H. M. (2008). Macroscopic root water uptake distribution using a matric flux potential approach. *Vadose Zone Journal*, 7(3), 1065-1078.
- Feddes, R. A., Kowalik, P. J., and Zaradny, H. (1978). *Simulation of field water use and crop yield*. Pudoc, Wageningen.
- Iden, S. C., and Durner, W. (2014). Comment on "Simple consistent models for water retention and hydraulic conductivity in the complete moisture range" by A. Peters. *Water Resources Research*, 50, 7530-7534.
- Peters, A. (2013). Simple consistent models for water retention and hydraulic conductivity in the complete moisture range. *Water Resources Research*, 49, 6765-6780.
- Wesseling, J. G., Elbers, J. A., Kabat, P., and van den Broek, B. J. (1991). *SWATRE: Instructions for input*. Internal note, Winand Staring Centre, Wageningen.
- Zarebanadkouki, M., Hosseini, B., Gerke, H. H., and Schaller, J. (2022). Amorphous silica amendment to improve sandy soils' hydraulic properties for sustained plant root access under drying conditions. *Frontiers in Environmental Science*, 10, 935012.

## Author

Abdoul Latif INTCHI ROUFAI · [github.com/Lroufai](https://github.com/Lroufai)
