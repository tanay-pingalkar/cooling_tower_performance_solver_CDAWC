# Cooling-tower fill model: corrugated PVC vs Miura-ori

This repository is the reviewable Python model for the SY cooling-tower
comparison. It contains the solver, its assumptions and correlations, the
R-2 benchmark data used for a held-out check, and a snapshot of the generated
CSV/JSON outputs.

## Read this before interpreting the predictions

The code predicts a water outlet of **30.49 °C** for the Miura A/B stack at
45° in the current fold-angle sweep, compared with **34.89 °C** for the
assumed corrugated-PVC reference. The Miura run uses an assumed wetted
fraction of 0.80 and extrapolated transfer and pressure-loss closures. Thus,
32 °C is reached by this *screening calculation*, not demonstrated by a
Miura experiment. The benchmark check does not validate the Miura correlations.
The saved result files show the assumptions and additional outputs.

The calculated fan powers in the saved run are 22.73 kW (corrugated) and
73.09 kW (Miura). The Miura pressure-drop estimate is especially uncertain:
its empirical anchor was measured for conventional cross-corrugated film
fill, with geometry-based adjustments for the Miura concept. No Miura wet
pressure-drop data are available to this model. The code estimates fan power;
it does not calculate circulating-water pump power or a currency-based
life-cycle cost.

## Reproduce the calculation

Requires Python 3.12 or newer. From this directory:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python run_model.py
```

On macOS/Linux, activate with `source .venv/bin/activate` instead. The run
writes the calculation outputs into `outputs/`.

To run the numerical checks and the held-out R-2 comparison:

```powershell
python test.py
```

`test.py` checks the psychrometric branches, integrated mass and energy
balances, refinement of the height mesh, and predictions for the held-out
R-2 cases. It also checks the ideal geometry utility. It does not test the
Miura heat-transfer or pressure-drop closures against Miura measurements.

## Model equations and boundary conditions

The tower is counterflow. Let (z) increase upward from the bottom of the
fill, (G) be dry-air mass flux, and (J) be the local water evaporation
rate per fill volume. The four height-dependent states are total gas-phase
water (Y) (vapour plus suspended mist, kg/kg dry air), gas-mixture enthalpy
(H_g) (J/kg dry air), downward liquid flux magnitude (L), and liquid
water temperature (T_L). The implementation uses

```text
dY/dz       = J/G
dH_g/dz     = (J h_v + q)/G
dL/dz       = J
dT_L/dz     = [q + J(h_v - h_l)]/(L c_p,w)
```

where (h_v) and (h_l) are the vapour and liquid enthalpies at the local
interface/liquid temperature. The interfacial transfer terms are

```text
J = kYa [Y_sat(T_L) - Y_v]
q = kYa Le c_p,g (T_L - T_g)
```

The lower boundary has the entering-air humidity and enthalpy, calculated
from the specified dry-bulb/wet-bulb pair. The upper boundary has the
entering hot-water flux and temperature. Thus, the unknown bottom water
outlet and top air outlet are part of the solution.

The code solves this two-point boundary-value problem with
`scipy.integrate.solve_bvp`, not an initial-value Runge–Kutta march. At each
height, PsychroLib-based psychrometric functions recover the gas state. If
the bulk gas is unsaturated, all (Y) is vapour. If it is supersaturated,
the code sets vapour to saturation and carries the excess (Y-Y_v) as
suspended liquid mist. Total water and enthalpy remain the balance variables.

## How the closures are constructed

- **Geometry:** the reference fill is a sinusoidal corrugation with 4.75 mm
  amplitude and 38 mm wavelength; these dimensions are assumptions because
  the problem statement provides sheet spacing, not the exact corrugation
  profile. Miura geometry uses a compatible A/B folded-cell construction
  ((a=b=12) mm, γ_A=60°, γ_B=80°) and scans fold angles 10°–45°.
  It does not impose the corrugated fill's 19 mm spacing on the Miura cell.
- **Wetted area:** (a_w=f_w a_s). The default design comparison explicitly
  sets (f_w=0.80), as an assumption. The Onda et al. random-packing
  correlation is available as an alternative estimate, but it has not been
  validated for Miura sheets.
- **Water film and transfer:** film thickness is estimated with a laminar
  gravity-film relation. Gas-side transfer uses a smooth-channel Sherwood
  analogy (laminar value or Gnielinski-type turbulent relation), then
  (kYa=ho_{da}(D_v Sh/D_h)a_w). This is a geometric analogy, not a
  measured Miura transfer characteristic.
- **Pressure loss:** the Kloppers–Kröger wet-fill loss correlation anchors
  the conventional-fill estimate. The Miura result adds idealized channel
  friction and a sensitivity term for repeated turns. The Miura value is a
  screening extrapolation, not a Miura correlation.
- **Fan power:** estimated as outlet air volume flow times total pressure
  rise divided by the stated fan efficiency. No water-pump head or pump
  curve is included.

The SY operating point and every geometric or correlation assumption are
centralized in `src/cooling_tower/constants.py` and
`src/cooling_tower/design.py`.

## What the benchmark does and does not establish

`data/r2_validation.csv` contains 45 R-2 redwood-fill runs transcribed from
the data discussed in Appendix F of Llano-Restrepo and Monsalve-Reyes. The
validation script estimates its log-linear (kYa) relation from 30 training
runs, then predicts the 15 held-out runs. In the saved run, held-out
(R^2=0.99597), MAE (=0.112) °C, and RMSE (=0.150) °C. This checks the
numerical CDAWC implementation and the fitted benchmark model on that
redwood dataset. It is not independent validation of the geometric transfer
closure for corrugated PVC or Miura, and it says nothing experimental about
Miura pressure loss.

## Source map

```text
run_model.py                 runs comparison and writes outputs/
test.py                      numerical and benchmark checks
src/cooling_tower/
  constants.py               operating point and physical constants
  geometry.py                corrugated and Miura cell geometry
  psychrometrics.py          PsychroLib calls and gas saturation branches
  wetting.py                 Onda wetted-area estimate
  transfer.py                film, Sherwood, and volumetric kYa closures
  thermal.py                 CDAWC equations and solve_bvp boundary solver
  hydraulics.py              fill pressure drop and fan power estimate
  design.py                  cases, angle sweep, target check, output tables
  validation.py              train/hold-out benchmark procedure
data/r2_validation.csv       published R-2 comparison data
outputs/                     checked-in result snapshot (recreated on run)
geometry/                     optional ideal Miura mesh/flow-path utility
```

## References

1. M. Llano-Restrepo and R. Monsalve-Reyes, “Modeling and simulation of
   counterflow wet-cooling towers and the accurate calculation and correlation
   of mass transfer coefficients for thermal performance prediction,”
   *International Journal of Refrigeration*, 74 (2017), 47–72.
   [doi:10.1016/j.ijrefrig.2016.10.018](https://doi.org/10.1016/j.ijrefrig.2016.10.018).
2. K. Onda, H. Takeuchi, and Y. Okumoto, “Mass transfer coefficients between
   gas and liquid phases in packed columns,” *Journal of Chemical Engineering
   of Japan*, 1(1) (1968), 56–62.
   [doi:10.1252/jcej.1.56](https://doi.org/10.1252/jcej.1.56).
3. J. C. Kloppers and D. G. Kröger, “Loss coefficient correlation for
   wet-cooling tower fills,” *Applied Thermal Engineering*, 23 (2003),
   2201–2211.
   [doi:10.1016/S1359-4311(03)00201-1](https://doi.org/10.1016/S1359-4311(03)00201-1).
4. V. Gnielinski, “New equations for heat and mass transfer in turbulent pipe
   and channel flow,” *International Chemical Engineering*, 16 (1976),
   359–368.
5. M. Schenk and S. D. Guest, “Geometry of Miura-folded metamaterials,”
   *PNAS*, 110(9) (2013), 3276–3281.
   [doi:10.1073/pnas.1217998110](https://doi.org/10.1073/pnas.1217998110).
