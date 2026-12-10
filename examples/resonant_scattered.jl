# # In-band PACS fluxes (Part XV)
#
# Part XV compared in-band synthetic fluxes with the observations in Table 1.
# Here the three fluxes for 2003 UZ413 are used at their nominal wavelengths.
# This reproduces the scale and shape of the fixed-η solution in Table 4.
# The published analysis folds the spectrum through each PACS response curve.
# [FarkasTakacs2020](@citep)
#
# ![2003 UZ413 PACS fluxes with fixed and floating beaming fits](../assets/figures/resonant-scattered.svg) #md
#
# The square markers are the in-band measurements. The thin dashed curve #md
# evaluates the paper's fixed-η parameters monochromatically. #md
# [PDF](../assets/figures/resonant-scattered.pdf) #md

using Herschel

g = Geometry(42.61575, 42.30925, 1.265)
obs = [FluxObservation(λ, g, f, σ) for (λ, f, σ) in
       zip((70,100,160), (21.49,17.02,14.82), (1.45,1.71,3.53))]
result = fit_thermal(NEATM(; η=1.25), obs; H=4.38, unit=:mJy,
                     diameter_bounds=(250, 1000), phase_integral=brucker_phase_integral)
println((diameter=round(result.diameter; digits=1), albedo=round(result.albedo; digits=3),
         published_diameter=650, published_albedo=0.075))
@assert isapprox(result.diameter, 650; rtol=0.04)

# The exact Table 1 inputs are also available with
# `tno_fluxes("2003 UZ413"; source=:part_xv)`. The three-band normalization and
# the 70/100 µm color also support exploring a floating η over explicit bounds.
# Very low fitted values in this example are a reason to inspect the residuals
# and the model assumptions before adopting an unconstrained solution.
floating = fit_thermal(NEATM(), obs; H=4.38, unit=:mJy, diameter_bounds=(250, 1000),
                       eta_bounds=(0.5, 2.5), phase_integral=brucker_phase_integral)
println((diameter=round(floating.diameter; digits=1), eta=round(floating.eta; digits=3),
         chi2=round(floating.chi2; digits=3), eta_at_bound=floating.eta_at_bound))
