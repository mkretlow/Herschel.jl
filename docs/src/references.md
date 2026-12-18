# References

## Bibliography

The works cited in this manual: the thermal models and conventions implemented in Herschel.jl,
the Herschel mission and instruments, the “TNOs are Cool” papers the examples are compared with,
and the flux catalogs and reference code. The records are in
[`docs/src/refs.bib`](https://github.com/mkretlow/Herschel.jl/blob/main/docs/src/refs.bib).

```@bibliography
*
```

## Where the references are used

| Topic | Implementation | References |
|---|---|---|
| Standard Thermal Model | `STM` | [Lebofsky1986, Harris1998](@cite) |
| NEATM and beaming parameter | `NEATM`, `SphericalThermalModel` | [Harris1998, Delbo2002, Mueller2007](@cite) |
| Ellipsoidal NEATM and its validation | `EllipsoidNEATM`, Brown (1985) example | [Brown1985, Harris1998](@cite) |
| Independent NEATM values in the tests | `test/data/` | [MuellerNEATM](@cite) |
| Phase integral | default ``q(G)``, `brucker_phase_integral` | [Bowell1989, Brucker2009](@cite) |
| H–D–pV relation | `H2diam`, `diam2H`, `diam2p`, `D0` | [FowlerChillemi1992, Pravec2007](@cite) |
| Solar irradiance, emissivity conventions | `flux` | [Mommert2012](@cite) |
| Herschel, PACS and SPIRE | `tno_fluxes(...; instrument)` | [Pilbratt2010, Poglitsch2010, Griffin2010](@cite) |
| “TNOs are Cool” survey | paper examples, `tno_fluxes` | [Muller2009](@cite) |
| Paper examples (Parts IV–XV) | `examples/`, posterior guide | [SantosSanz2012, Stansberry2008, Mommert2012, Vilenius2012, Pal2012, Fornasier2013, Vilenius2014, Duffard2014, Vilenius2018, FarkasTakacs2020](@cite) |
| Near-Earth asteroid example | `examples/near_earth_asteroids.jl` | [Wolters2008, Delbo2003, FowlerChillemi1992](@cite) |
| Flux catalogs | `tno_fluxes(...; source=:lesia, :sbnaf, :part_xv)` | [LESIA, Erard2014, Szakats2020, FarkasTakacs2020](@cite) |
