# Models and fitting

## Thermal flux

`Geometry(r, Δ, α)` describes one observing epoch. Use a new geometry for each
epoch or telescope when combining photometry. `STM()` [Lebofsky1986](@cite) uses η = 0.756
and a coefficient of 0.01 mag/deg. `NEATM()` [Harris1998](@cite) uses η = 1.2. Pass `η` explicitly when
matching a published solution.

Both models take the dayside temperature to be
``T(\mu) = T_{\rm ss}\mu^{1/4}``, with solar incidence cosine ``\mu\ge 0`` and

```math
T_{\rm ss} = \left[\frac{S_\odot (1-A)}{\eta\,\epsilon\,\sigma\,r^2}\right]^{1/4}.
```

STM integrates at opposition and multiplies the result by
``10^{-0.4\beta\alpha}``. The empirical phase correction was calibrated for
small main-belt phase angles. NEATM integrates the visible illuminated region
at the given phase. The projected area integral uses an analytic azimuthal
weight for each ring and adaptive quadrature in the solar incidence
coordinate. The spectral radiance includes the projected area of a sphere
of radius ``D/2`` and the inverse-square observer distance
[Harris1998, Delbo2002, Mueller2007](@cite).

The Bond albedo is ``A=p_Vq``. The default phase integral is
``q=0.29+0.684G`` [Bowell1989](@cite), with `G=0.15`. Many survey papers use
``q=0.479+0.336p_V`` [Brucker2009](@cite). Pass `phase_integral=brucker_phase_integral` for that law.
The underlying bolometric emissivity defaults to 0.9. Supply a function with
`spectral_emissivity=λ -> …` to change the emitted spectrum at fixed
bolometric emissivity. The default solar irradiance at 1 au is 1361 W m⁻²
[Mommert2012; Sect. 4](@cite).

The public flux API supports monochromatic thermal emission. Use color-corrected
photometry for a direct fit, or apply an instrument response and calibration
when comparing to in-band fluxes. Reflected sunlight, thermal inertia and spin
are outside the built-in models. `STM` and `NEATM` are spheres; for an
elongated body use the ellipsoidal NEATM below.

## Triaxial ellipsoids

`EllipsoidNEATM(axes, sun, observer; η, diameter)` generalizes NEATM to a
triaxial ellipsoid with semi-axes ``a, b, c`` along the body-frame x, y and z
axes, as [Brown1985](@citet) did for the STM. It is a separate model; `NEATM`
is unchanged and remains the spherical reference. Every illuminated surface
element has the NEATM temperature ``T_{\rm ss}\mu^{1/4}``, with ``\mu`` the
cosine of its own solar incidence angle, and is seen with its projected area.
The directions to the Sun and the observer are given in the body frame as
`(longitude, latitude)` in degrees or as 3-vectors. For a principal-axis
rotator spinning about z, the latitudes are the aspect angles and the
longitudes the rotational phase. Their separation must match the phase angle
of the `Geometry`; `phase_angle(model)` returns it.

A point ``\mathbf{x}=A\mathbf{u}`` with ``A={\rm diag}(a,b,c)`` and
``\mathbf{u}`` on the unit sphere has its normal along ``A^{-1}\mathbf{u}``.
The illuminated and visible parts are therefore hemispheres in ``\mathbf{u}``
about ``A^{-1}\hat{\mathbf{s}}`` and ``A^{-1}\hat{\mathbf{o}}``, and the
integral has the spherical NEATM domain with an effective phase angle. The
temperature then depends on azimuth as well. The solar-incidence integral is
adaptive and the azimuth integral uses 64-point Gauss–Legendre quadrature.

`diameter=:volume` (default) makes `D` the volume-equivalent diameter, which
does not depend on the viewing geometry. `diameter=:area` makes it the
diameter of a disk with the ellipsoid's projected area as seen by the
observer, matching an H measured at that rotational phase. The H–D–pV
relation uses the selected diameter. `projected_area(model, D)` returns the
silhouette area in km².

```@example ellipsoid
using Herschel
# 2:1.3:1 body seen equator-on at 1° phase angle, at 10 rotational phases.
fluxes = map(0:18:162) do lon
    model = EllipsoidNEATM((2, 1.3, 1), (lon + 1, 0), (lon, 0); η=1.0)
    flux(model, 70, 400, 0.08, Geometry(38.5, 38.0, phase_angle(model)); unit=:mJy)
end
round.(fluxes; digits=2)
```

For equal axes the model reproduces `NEATM` for any orientation. The
[Brown (1985) example](generated/brown_ellipsoids.md) compares it with the
published flux ratios and thermal light curves of ellipsoids.

When the orientation changes between observations, pass `fit_thermal` one
model per observation. The models share the diameter and η:

```@example ellipsoid
models = [EllipsoidNEATM((2, 1.3, 1), (lon + 1, 0), (lon, 0); η=1.0) for lon in (0, 45, 90)]
geometries = [Geometry(38.5, 38.0, phase_angle(m)) for m in models]
D, H = 400.0, 5.5
obs = [FluxObservation(λ, g, flux(m, λ, D, diam2p(D, H), g; unit=:mJy), 0.2)
       for (m, g) in zip(models, geometries) for λ in (70, 100)]
fit = fit_thermal(repeat(models; inner=2), obs; H, unit=:mJy,
                  diameter_bounds=(100, 1000), eta_bounds=(0.5, 2.5))
(fit.diameter, fit.eta)
```

`thermal_posterior` still takes a single model, that is one orientation for
all observations.

## Fit diameter and geometric albedo

```@example fit
using Herschel
g = Geometry(46.34, 46.27, 1.24)
obs = [
    FluxObservation(70, g, 17.0, 1.3),
    FluxObservation(100, g, 20.2, 1.7),
    FluxObservation(160, g, 15.3, 1.5),
]
fit = fit_thermal(NEATM(), obs; H=3.568, diameter_bounds=(350, 1200),
                  eta_bounds=(0.5, 2.5), unit=:mJy,
                  phase_integral=brucker_phase_integral)
(fit.diameter, fit.albedo, fit.eta, fit.chi2, fit.dof)
```

Omit `eta_bounds` for fixed η. Diameter bounds are in km and should span the
scientifically plausible interval. Boundary flags identify solutions at a
search limit. The built-in phase-integral laws yield a Bond albedo that
decreases as diameter increases at fixed H. A custom law used in fitting
should preserve that property. Supply `D0=1329` to match a paper using that
coefficient in the H–D–pV relation [Pravec2007](@cite). The package retains its original 1330 km
default. Each `FluxObservation` carries the measured value and its 1σ
uncertainty. Use one flux unit throughout and pass that unit to the fit.

An upper limit carries the reported bound as well as the underlying 1σ noise.
The default `upper_limits=:ignore` uses detections. Select `:zero` to fit the
non-detection as zero ± 1σ or `:hinge` for a penalty above the reported
limit. Use `fit.chi2` to compare residuals under the same fitting choices.
The least-squares fit holds H fixed and returns point estimates.

For uncertainty in H or η, upper-limit likelihoods, and marginal credible
intervals, see [Posteriors and uncertainty](posteriors.md).

## Define a model variation

An axisymmetric dayside temperature law can reuse the NEATM-style disk
integrator.

```@example custom
using Herschel

struct DaysidePowerLaw <: SphericalThermalModel
    eta::Float64
    power::Float64
end

Herschel.beaming_parameter(m::DaysidePowerLaw) = m.eta
Herschel.with_beaming(m::DaysidePowerLaw, η) = DaysidePowerLaw(η, m.power)
Herschel.surface_temperature(m::DaysidePowerLaw, T₀, μ) = T₀ * μ^m.power

flux(DaysidePowerLaw(1.2, 0.3), [70, 100, 160], 550, 0.12,
     Geometry(43.0, 43.3, 1.2); unit=:mJy)
```

Implement `disk_radiance` to customize the spherical integration domain or
emission geometry. For a model with its own shape or flux solver, subtype
`AbstractThermalModel` and implement `flux(model, λ::Real, D, pv, g::Geometry; unit)`.
The fitter works with that scalar entry point. Implement `with_beaming` and
`beaming_parameter` to enable fitting η.
