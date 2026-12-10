# Herschel.jl

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://mkretlow.github.io/Herschel.jl/dev/)

STM and NEATM thermal radiometry for asteroids, NEOs, Centaurs, and
trans-Neptunian objects. Predict monochromatic thermal flux, fit radiometric
diameters and albedos, estimate joint posteriors and credible intervals, and
retrieve public Herschel PACS and SPIRE photometry.

From a checkout, run `julia --project=.` and instantiate the project once.

```julia
using Pkg
Pkg.instantiate()

using Herschel
g = Geometry(43.0, 43.3, 1.2)  # Sun distance and observer distance in au, phase in degrees
flux(NEATM(), [70, 100, 160], 550, 0.12, g; unit=:mJy,
     phase_integral=brucker_phase_integral)
flux(STM(), 12, 100, 0.14, Geometry(2.8, 2.1, 15); unit=:Jy)

tno_fluxes("Quaoar"; source=:lesia, instrument="SPIRE")
```

The first catalog request downloads the selected source and reuses the local
cache on later calls. The package includes no full catalog in Git.

The [manual](docs/src/index.md) covers [models and fitting](docs/src/models.md),
[posteriors and uncertainty](docs/src/posteriors.md),
[catalog provenance and units](docs/src/catalogs.md), and executable
[paper examples](examples/). The [figure gallery](docs/src/figures.md) includes
SVG and PDF figures from the paper examples. Open the
[Varda notebook](examples/varda.ipynb) in Jupyter with a Julia kernel that
has Plots.jl available. The notebook uses the package's root project for
the fit.
Build the Documenter manual locally with

```sh
julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=docs docs/make.jl
```

Open `docs/build/index.html`. Run tests with
`julia --project=. -e 'using Pkg; Pkg.test()'`.
