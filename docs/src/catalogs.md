# Herschel flux catalogs

```julia
using Herschel

pacs = tno_fluxes("50000"; source=:lesia, instrument="PACS")
spire = tno_fluxes("Quaoar"; source=:lesia, instrument="SPIRE")
part_xv = tno_fluxes("2003 UZ413"; source=:part_xv)
all = tno_fluxes()
```

Full catalogs are downloaded and cached by the package. A fresh Julia
installation writes to `joinpath(first(DEPOT_PATH), "herschel", "tnos-are-cool")`.
An existing `data/tnos-are-cool/` in a package checkout takes precedence and
is ignored by Git. Set `cache_dir` to choose another location, and
`offline=true` to require a local file. Refresh one source with
`download_tno_fluxes(:lesia; refresh=true)` or seed it from an existing export
with `download_tno_fluxes(:lesia; input="/path/to/export.csv")`.

| Source | Coverage and units |
|:--|:--|
| `:lesia` | All Herschel rows from the project's EPN-TAP service, including PACS and SPIRE, upper limits, and multiple literature reductions. Roughly 250 kB. Fluxes and both uncertainties are in mJy. |
| `:part_xv` | Table 1 in [FarkasTakacs2020](@citet), served from the authors’ arXiv HTML, including original uncertainties and 2σ upper limits. Rows are in-band mJy. Geometry and JD use the exposure-weighted mean of the two visits. Original visits and OBSID ranges are retained. |
| `:sbnaf` | PACS records selected from SBNAF's Herschel publication reference codes. The upstream CSV is about 123 MiB and includes other surveys. Selected columns are preserved under `row.raw`. |
| `:all` | All three sources, with repeated reductions and shared OBSIDs retained for provenance. Choose a single reduction per measurement before fitting. |

Cite the catalog and the relevant photometry paper when using these data.
The sources are the LESIA project database [LESIA, Erard2014](@cite), the SBNAF IRDB
[Szakats2020](@cite) and Part XV [FarkasTakacs2020](@cite) of the survey [Muller2009](@cite).

Each row identifies the source, target, observation or granule ID, reference,
instrument, Julian date, wavelength in µm, and observing geometry. LESIA
distances are converted from km to au and frequencies from Hz to µm. A
LESIA upper-limit value has blank errors and the catalog reports 1σ by
default. For a publication-specific limit check the paper. Part XV rows use
`limit_sigma == 2` and report the inferred 1σ noise in the error fields.
A missing part XV band has `missing` flux and errors.

For a monochromatic fit select rows with `color_corrected === true` or obtain
a correction from the relevant paper. For detections the `sigma_plus_mjy`
and `sigma_minus_mjy` fields retain the positive error magnitudes. Choose an
appropriate symmetric uncertainty for `FluxObservation` when the errors differ.

```julia
sedna = tno_fluxes("Sedna"; source=:lesia, instrument="PACS")
reference = "2012A&A...541L...6P#2012A&A...541L...6P"
sedna_pacs = [
    FluxObservation(row.wavelength, row.geometry, row.flux_mjy, row.sigma_plus_mjy)
    for row in sedna
    if row.reference == reference && row.color_corrected && !row.upper_limit
]
```

These are the original color-corrected PACS detections from [Pal2012](@citet).

The SBNAF public CSV labels its calibrated in-band flux column as Jy. For
several TNO papers its numeric values match the papers' mJy values instead.
For example, the 70 µm value 4.51 for 1996 GQ21 is **4.51 mJy** in Part XV.
Some exported errors and upper limits also differ from the original tables.
Herschel.jl exposes the SBNAF values, comments, corrections, and OBSIDs as
published in `raw` and leaves the normalized flux and error fields missing.
A combined flux may be repeated for every contributing OBSID.

The catalogs cover available tabulated photometry from these releases.
The Herschel Science Archive also provides scan maps and individual
light-curve images. Deriving fluxes from those images requires photometry.
