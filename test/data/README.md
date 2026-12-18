# Test reference data

`mueller_neatm.csv` records the first output line, in W m⁻² µm⁻¹, from
Michael Müller's [NEATM](https://github.com/MigoMueller/NEATM) at commit
`abfd38ae2591df52fb20627ebe5d96ecf2c56b88`. From the reference checkout run

```sh
g++ -O3 neatm/c++/{main,neatm,neatm_input_file,integral}.cpp -o /tmp/neatm-reference
/tmp/neatm-reference H G alpha r delta wavelength eta pv
```

Substitute the first eight fields of each row for the arguments. The executable
uses a diameter scale of 1329 km, solar irradiance of 1367 W m⁻², and its own
rounded constants and integration tolerance. The test matches its diameter
scale and irradiance and allows for those numerical differences.

The catalog tests generate small synthetic source-shaped files in a temporary
cache. They exercise parsing, units, uncertain observations, and offline reuse.

`brown1985_digitized.csv` holds curves digitized from Brown (1985), Icarus 64, 53–63,
doi:10.1016/0019-1035(85)90038-7, Figs. 2, 6 and 7. The 300 dpi page scans
(`pdftoppm -r 300`) were read column by column: in each chosen column every dark run
is one curve. A column is used only if it holds the expected number of curves (30
in Fig. 2, 3 in Fig. 6, 13 in Fig. 7), which are then assigned by their order from top to
bottom. The axes were calibrated from the detected tick marks. The digitization does not use the
model. The resolution is about one line width: 0.005 in f/F (Fig. 2), 0.003 in
normalized flux (Fig. 6) and 0.2 of Brown's 0–100 flux scale (Fig. 7).

Columns: `figure`; `subsolar_K`; `wavelength_um`; the axis ratios `c_over_b` and
`a_over_b` (Fig. 2: c = 1, a along the line of sight; Fig. 6: a = 0.5, b = c = 1); `phase_deg`
(Fig. 7: a = 1, b = 1.5, c = 1); `rotation_deg` about c, 0° with a along the line of sight;
`value` (Fig. 2: flux ratio ellipsoid/sphere of equal projected area; Fig. 6: flux
normalized to its maximum; Fig. 7: Brown's arbitrary flux units).
