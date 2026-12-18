# Figure gallery

The panels use the photometry, fits, and comparison values from the executable
paper examples. Each figure is available as an SVG and a vector PDF.

## Diameter comparison

![Percent differences between Herschel.jl and published radiometric diameters for nineteen solutions](assets/figures/diameter-comparisons.svg)

Each point is `100 × (D_Herschel.jl / D_paper − 1)`. Roman numerals identify
the survey papers; NEA marks the near-Earth asteroid (433) Eros
[Wolters2008](@cite). The orange points mark the cases where the examples
approximate the published upper-limit treatment or use nominal wavelengths
for in-band photometry. These are differences between point estimates.
[PDF](assets/figures/diameter-comparisons.pdf)

## Phase curves and spectra

| Figure | What it shows |
|:--|:--|
| [Harris phase curves](generated/harris.md) | Flux relative to opposition, with residuals against Table II |
| [Lempo and Varda](generated/plutinos_classicals.md) | Separate Herschel and Spitzer observing geometries for Lempo, and a published-fit overlay for Varda |
| [Chiron and Quaoar](generated/pacs_spire.md) | Held-out SPIRE observations and flux ratios against a grey model |
| [2008 FC76 and 2005 RR43](generated/centaurs_family.md) | PACS-only fits and the effect of choosing a different fixed beaming parameter |
| [2003 UZ413](generated/resonant_scattered.md) | A nominal-wavelength approximation to the in-band photometry, with fixed and floating beaming fits |
| [Typhon and Ceto](generated/scattered_detached.md) | Joint PACS and MIPS fits with separate observing geometries and floating η |
| [(433) Eros](generated/near_earth_asteroids.md) | An N-band spectrum of a near-Earth asteroid fitted with the STM and NEATM |
| [Brown (1985) ellipsoids](generated/brown_ellipsoids.md) | `EllipsoidNEATM` against digitized flux ratios and thermal light curves of triaxial ellipsoids |

## Jupyter notebook

[Varda's PACS fit](assets/figures/varda.ipynb) is a runnable Julia notebook.
Open the copy in `examples/` with an IJulia kernel after instantiating the
package's root project. The setup cell loads Plots.jl from the kernel's
Julia environment before it activates the root project. The notebook fits
a three-band spectrum, compares it to the published parameters, and plots
the spectra and residuals.
