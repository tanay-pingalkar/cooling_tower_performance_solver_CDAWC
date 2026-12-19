# Cooling-tower fill comparison model

Readable Python screening model comparing a corrugated-PVC reference fill with a compatible, alternating Miura A/B fill.

## Report case

The short report selects the **33° Miura A-layer fold angle**: it is the lowest-fan-power integer-angle case in the 10°–45° sweep that meets the 32 °C target. At the shared assumed 80% wetted fraction, the model predicts 31.94 °C water outlet for Miura and 34.89 °C for corrugated PVC. The 32° Miura case predicts 32.05 °C; the 45° sweep endpoint predicts 30.49 °C but is not the report’s selected design.

For the selected case, estimated total heat rejection is 4.92 vs. 3.13 MW, fan input is 58.5 vs. 22.7 kW, and PVC mass is 3.56 vs. 1.14 tonnes (Miura vs. corrugated). The central estimated fill pressure drops are 275.8 and 77.9 Pa; the Miura sensitivity range is 114.9–436.6 Pa. These are model predictions, not Miura test results. The pressure correlation was measured for conventional cross-corrugated fill and is adjusted by a geometry analogy for Miura.

Design basis: 500 m³/h water at 40 °C, target at or below 32 °C; entering air at 33/27 °C dry/wet bulb and 101.3 kPa; 46 m² plan area, 1 m fill, dry-air flux 2.75 kg/(m² s), 65% fan efficiency, and 50 Pa external loss. The comparison assumes a sinusoidal corrugated profile (4.75 mm amplitude, 38 mm wavelength), and Miura cell parameters a=b=12 mm, gamma-A=60°, gamma-B=80°. Both use 0.30 mm PVC and the same 80% wetting assumption. The report gives cost equations parametrized by PVC price, electricity tariff, and operating hours; it does not claim a currency-based life-cycle result. The code calculates fan input, not water-pump power.

## Model and benchmark

The four-state counterflow CDAWC boundary-value problem is solved with SciPy `solve_bvp`; PsychroLib handles the unsaturated and saturated-with-mist air branches. The 45-run R-2 redwood-fill benchmark is split into 30 calibration runs and 15 held-out runs. The saved held-out fit has R²=0.99597, MAE=0.112 °C, and RMSE=0.150 °C. This checks the calibrated thermal model on redwood fill; it does not validate Miura heat transfer or pressure drop.

Install and run from this folder:

```text
python -m pip install -r requirements.txt
python run_model.py
python test.py
```

`src/cooling_tower/` contains the modular solver; `data/` contains the benchmark input; `outputs/` contains the report-matched result snapshot. Key correlations and geometry are from the following papers:

- Llano-Restrepo & Monsalve-Reyes (2017), [CDAWC cooling-tower model](https://doi.org/10.1016/j.ijrefrig.2016.10.018).
- Kloppers & Kröger (2003), [wet-fill pressure-loss correlation](https://doi.org/10.1016/S1359-4311(03)00201-1).
- Onda, Takeuchi & Okumoto (1968), [packed-column transfer and wetted area](https://doi.org/10.1252/jcej.1.56).
- Schenk & Guest (2013), [Miura-fold geometry](https://doi.org/10.1073/pnas.1217998110).
- Gnielinski (1976), “New equations for heat and mass transfer in turbulent pipe and channel flow,” *International Chemical Engineering*, 16, 359–368.
