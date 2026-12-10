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
