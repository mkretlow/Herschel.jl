# # Near-Earth asteroids: STM and NEATM (Wolters et al. 2008)
#
# [Wolters2008](@citet) observed four near-Earth asteroids with the Michelle
# spectrometer and imager at UKIRT. They fitted the STM, NEATM with a default η
# and NEATM with a fitted η. Their default is η = 1.0 below 45° phase
# [Delbo2003](@citep). The paper uses emissivity 0.9 and the H–D–pV relation with
# 1329 km [FowlerChillemi1992](@citep). The fits below therefore pass `D0=1329`.
#
# ![Thermal spectrum of (433) Eros with STM, default-η NEATM and fitted-η NEATM fits](../assets/figures/near-earth-asteroids.svg) #md
#
# The curves use the parameters fitted below. The error bars include the 7% #md
# calibration uncertainty. [PDF](../assets/figures/near-earth-asteroids.pdf) #md
#
# ## (433) Eros, 28 September 2002
#
# Table 2 lists the N-band spectrum in W m⁻² µm⁻¹. The paper estimates a 7%
# absolute calibration uncertainty, which this example adds in quadrature to
# each standard error. With the standard errors alone the fitted diameter is
# 23.34 km instead of 23.44 km. The geometry and H = 10.32
# come from Tables 1 and 3. The published diameters in Table 3 are 21.91 km
# (STM), 24.02 km (NEATM, η = 1.0) and 23.31 km with η = 0.95 (NEATM, fitted).

using Herschel

g = Geometry(1.589, 0.639, 18.2)
λ = [8.120, 8.369, 8.625, 8.884, 9.159, 10.166, 10.476, 10.783, 11.088, 11.393, 11.700, 12.011, 12.329]
f = 1e-13 .* [2.86, 2.99, 3.07, 3.17, 3.15, 3.22, 3.19, 3.12, 3.08, 3.06, 3.05, 2.99, 2.84]
standard_error = 1e-13 .* [0.032, 0.020, 0.022, 0.012, 0.013, 0.0097, 0.0089, 0.014, 0.012,
                           0.0066, 0.010, 0.011, 0.021]
σ = hypot.(standard_error, 0.07 .* f)
eros = [FluxObservation(x, g, y, s) for (x, y, s) in zip(λ, f, σ)]

options = (; H=10.32, D0=1329, unit=:SI, diameter_bounds=(5, 80))
eros_stm = fit_thermal(STM(), eros; options...)
eros_default = fit_thermal(NEATM(; η=1.0), eros; options...)
eros_fitted = fit_thermal(NEATM(), eros; options..., eta_bounds=(0.5, 2.5))
for (model, fit, published) in (("STM", eros_stm, 21.91), ("NEATM η = 1.0", eros_default, 24.02),
                                ("NEATM fitted η", eros_fitted, 23.31))
    println((; model, diameter=round(fit.diameter; digits=2), albedo=round(fit.albedo; digits=3),
             eta=round(fit.eta; digits=3), published))
    @assert isapprox(fit.diameter, published; rtol=0.01)
end
@assert isapprox(eros_fitted.eta, 0.95; atol=0.02)

# The three diameters span 10%, which shows how much the choice of thermal model
# matters for a near-Earth asteroid. The fitted η and diameter agree with the
# paper within 1%.
#
# ## (138258) 2000 GD2, 23 March 2002
#
# Three Michelle imaging fluxes at 28° phase, with H = 19.11 from the Minor Planet
# Center. Table 3 gives 0.29 km (STM), 0.30 km (NEATM, η = 1.0) and
# 0.27 ± 0.04 km with η = 0.74 ± 0.15 (NEATM, fitted).

g2 = Geometry(1.084, 0.101, 28.0)
gd2 = [FluxObservation(x, g2, y, s) for (x, y, s) in
       zip((10.3, 12.5, 18.5), 1e-15 .* (3.76, 3.70, 1.14), 1e-15 .* (0.4, 0.4, 0.2))]
options = (; H=19.11, D0=1329, unit=:SI, diameter_bounds=(0.05, 3))
gd2_stm = fit_thermal(STM(), gd2; options...)
gd2_default = fit_thermal(NEATM(; η=1.0), gd2; options...)
gd2_fitted = fit_thermal(NEATM(), gd2; options..., eta_bounds=(0.4, 3.0))
for (model, fit, published) in (("STM", gd2_stm, 0.29), ("NEATM η = 1.0", gd2_default, 0.30),
                                ("NEATM fitted η", gd2_fitted, 0.27))
    println((; model, diameter=round(fit.diameter; digits=3), albedo=round(fit.albedo; digits=2),
             eta=round(fit.eta; digits=2), published))
end
@assert isapprox(gd2_stm.diameter, 0.29; atol=0.01)
@assert isapprox(gd2_default.diameter, 0.30; atol=0.01)

# The STM and default-η diameters agree with Table 3 to the two published
# digits. The fitted η of three photometric points is less well determined.
# Here it gives η ≈ 0.63 and 0.25 km, within the paper's uncertainties of
# 0.74 ± 0.15 and 0.27 ± 0.04 km.
