# Optional geometry utility

`generate_miura.py` exports an idealized one-metre three-sheet Miura geometry
and illustrative downhill water tracks. It is a geometry visualization, not
a flow or film solver and is separate from the `src/cooling_tower` thermal
model. `test_geometry.py` checks that the ideal mesh closes and its illustrative
tracks descend to the collection level. Run it through `python ..\test.py`.
