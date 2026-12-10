# Herschel.jl

Herschel.jl predicts thermal emission from small Solar System bodies with the
Standard Thermal Model (STM) and the Near-Earth Asteroid Thermal Model (NEATM).
It also fits diameters from thermal photometry and accesses published Herschel
flux densities from the “TNOs are Cool” survey [Muller2009](@cite) of the Herschel
Space Observatory [Pilbratt2010](@cite), observed with PACS [Poglitsch2010](@cite)
and SPIRE [Griffin2010](@cite).

## First prediction

```@example
using Herschel
g = Geometry(43.0, 43.3, 1.2)
flux(NEATM(), [70, 100, 160], 550, 0.12, g; unit=:mJy,
     phase_integral=brucker_phase_integral)
```

The inputs are wavelengths in µm, diameter in km, geometric albedo as a
fraction, heliocentric and observer distances in au, and solar phase angle
in degrees. The example returns three flux densities in mJy.

- [Models and fitting](models.md) covers fit inputs, phase laws, and custom models.
- [Posteriors and uncertainty](posteriors.md) covers credible intervals, flux upper limits, and joint samples.
- [Herschel flux catalogs](catalogs.md) covers downloads, calibration, and provenance.
- The paper examples reproduce Harris's phase curves, compare fits to eight
  papers in the “TNOs are Cool” series and fit the STM and NEATM to a
  near-Earth asteroid spectrum. The examples use values from cited tables
  and run offline during the documentation build.
- The [figure gallery](figures.md) collects the comparisons and includes a
  downloadable Julia notebook on Varda's PACS fit.
- [References](references.md) lists the cited papers, catalogs and reference code.
