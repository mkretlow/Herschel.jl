# Posteriors and uncertainty

Use [`thermal_posterior`](@ref) with the same photometry and geometry as
[`fit_thermal`](@ref) to estimate the joint distribution of diameter, geometric
albedo and η. Its marginal summaries give credible intervals and standard
deviations. The weights also retain parameter dependence for downstream
calculations.

## Varda with floating η

This example uses Varda's three PACS fluxes and the published uncertainty
in its absolute magnitude [Vilenius2014; Tables 2, 4 and 5](@cite).

```@example varda_posterior
using Herschel

g = Geometry(47.62, 47.99, 1.11)
obs = [FluxObservation(70, g, 23.1, 1.7),
       FluxObservation(100, g, 26.2, 2.0),
       FluxObservation(160, g, 19.0, 2.1)]

p = thermal_posterior(NEATM(), obs; H=3.61, H_sigma=0.05,
                      diameter_bounds=(250, 1500), eta_bounds=(0.5, 2.5),
                      unit=:mJy, phase_integral=brucker_phase_integral)

for name in (:diameter, :albedo, :eta)
    s = p.summary[name]
    println(name, "  ", round(s.median; digits=3),
            "  [", round(s.lower; digits=3), ", ", round(s.upper; digits=3), "]")
end
```

The brackets contain equal-tailed 68.27% credible intervals. Set
`probability=0.95` for 95% intervals. Each summary also contains the mean and
standard deviation. The paper reports ``792^{+91}_{-84}`` km using its own
Monte Carlo analysis. The posterior shown here uses the tabulated independent
flux errors, a Gaussian uncertainty for H and uniform priors for D and η.
Instrument calibration and model systematics require separate uncertainty
analysis. The η posterior gives some weight to values near the lower bound
of 0.5, so that bound is part of the interpretation.

## Set priors and bounds

The diameter and η priors are uniform in linear units inside their bounds by
default. Choose bounds wide enough to include plausible values. Omit
`eta_bounds` to hold η at the supplied model value. Omit `H_sigma` to hold H
fixed. With positive `H_sigma`, the Gaussian prior for H propagates through the
diameter–albedo relation and the thermal model.

Use `logprior_diameter` and `logprior_eta` to supply alternative prior
densities. To use a Gaussian prior on η centered at 1.2 with a width of
0.35, pass `eta_prior...` in the call above in place of `eta_bounds`.

```julia
eta_prior = (; eta_bounds=(0.5, 2.5),
              logprior_eta=η -> -0.5 * ((η - 1.2) / 0.35)^2)
```

The bounds give the prior's support. The logarithmic prior can return
`-Inf` at forbidden values. Spherical models exclude diameter–H combinations
with Bond albedo at or above one.

## Include a flux upper limit

The default `:censored` likelihood uses
``\Phi((F_{\rm limit}-F_{\rm model})/\sigma)``, the probability that a noisy
measurement falls below the reported threshold. Give `FluxObservation` the
threshold and the underlying 1σ noise separately. For a 3σ limit of 6 mJy,
use `FluxObservation(λ, geometry, 6, 2; upper_limit=true)` with `unit=:mJy`
in the fit.

This example uses the two PACS detections and the 160 µm upper limit for
2005 RR43, holding η fixed at 1.20 [Vilenius2018; Tables 1, 3 and 5](@cite).

```@example rr43_posterior
using Herschel

g = Geometry(38.73, 38.88, 1.45)
obs = [FluxObservation(70, g, 2.6, 1.8),
       FluxObservation(100, g, 4.6, 2.4),
       FluxObservation(160, g, 2.8, 2.8; upper_limit=true)]
options = (; H=4.125, diameter_bounds=(160, 600), unit=:mJy,
            phase_integral=brucker_phase_integral, probability=0.90)
model = NEATM(; η=1.20)
with_limit = thermal_posterior(model, obs; options...)
detections = thermal_posterior(model, obs; options..., upper_limits=:ignore)

for (label, fit) in (("Censored", with_limit), ("Detections only", detections))
    interval = fit.summary.diameter
    println(label, "  ", round(interval.median; digits=1), " km",
            "  [", round(interval.lower; digits=1), ", ",
            round(interval.upper; digits=1), "]")
end
```

The brackets span the 5th to 95th percentiles when `probability=0.90`. Set
`upper_limits=:zero` to use the alternative zero ± σ measurement convention.
When every row is an upper limit, the lower end of the posterior can be
especially sensitive to the diameter and η priors.

## Draw and plot joint samples

Draw from the Varda posterior above with a seeded Julia random generator.

```@example varda_posterior
using Random: Xoshiro

samples = posterior_samples(p; n=2_000, rng=Xoshiro(42))
first(samples)
```

Each draw pairs diameter, albedo, η and H from a single posterior grid point.
Use those paired values together when propagating uncertainty. With Plots.jl
available in your Julia environment, plot the samples using

```julia
using Plots

scatter(getproperty.(samples, :diameter), getproperty.(samples, :eta);
        xlabel="Diameter (km)", ylabel="Beaming parameter η",
        label=false, markersize=2, markeralpha=0.25, markerstrokewidth=0)
```

Use `p.weights` for the normalized probability masses directly. Its axes are
`(diameter, eta, H)`, with coordinates in `p.diameter_grid`, `p.eta_grid` and
`p.H_grid`. The derived `p.albedo_grid` uses `(diameter, H)` order. Summing
over the third dimension gives the joint diameter–η marginal.

## Check numerical resolution and bound sensitivity

Increase `diameter_points`, `eta_points` or `H_points` and compare the credible
limits. A value near one in `p.effective_points` indicates that most marginal
mass sits in one grid cell. Refine that grid before quoting the interval.
`p.edge_mass` reports the marginal probability near each search bound.
Repeat the calculation with wider scientifically plausible bounds if the
edge mass is substantial.
