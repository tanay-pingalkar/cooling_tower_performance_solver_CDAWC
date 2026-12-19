# R-2 validation data

`r2_validation.csv` contains 45 measured runs for the induced-draft R-2
counterflow tower with redwood-slat fill. The source data are Simpson and
Sherwood's reported measurements as transcribed and discussed by
Llano-Restrepo and Monsalve-Reyes (2017). Columns retain the source units:

- water and dry-air fluxes: lb/(h ft²)
- air inlet dry bulb, air inlet wet bulb, water inlet and measured water outlet: °F

`validation.py` converts fluxes to kg/(m² s) and temperatures to °C. The
validation record supplied to this solver does not include per-run barometric
pressure, so the code fixes pressure at 101.325 kPa; it also uses a 1.05 m
fill height (3.45 ft). These are declared assumptions for the benchmark
reproduction. The R-2 runs validate a calibrated redwood-fill thermal model,
not the Miura correlation or the pressure-drop model.
