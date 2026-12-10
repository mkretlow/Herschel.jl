# # Centaurs and Haumea-family objects
#
# ![PACS spectral fits for 2008 FC76 and the Haumea-family object 2005 RR43](../assets/figures/centaurs-family.svg) #md
#
# The 2005 RR43 panel shows how changing fixed η changes the fitted spectrum #md
# and diameter. The downward triangle denotes the 160 µm upper limit. #md
# [PDF](../assets/figures/centaurs-family.pdf) #md
#
# ## 2008 FC76 (Part XI)
#
# Use the PACS-only photometry of a Centaur with fixed η. Table 4 reports
# 68 km and pV = 0.067. The geometry is from Table 3.
# [Duffard2014](@citep)

using Herschel

g = Geometry(10.599, 10.574, 5.5)
centaur_obs = [FluxObservation(λ, g, f, σ) for (λ, f, σ) in
       zip((70,100,160), (26.79,15.58,5.00), (1.43,1.72,1.65))]
centaur = fit_thermal(NEATM(), centaur_obs; H=9.44, unit=:mJy, diameter_bounds=(20, 160),
                       phase_integral=brucker_phase_integral)
println((diameter=centaur.diameter, albedo=centaur.albedo, eta=centaur.eta))
@assert isapprox(centaur.diameter, 68; atol=1)

# ## 2005 RR43 (Part XIV)
#
# Tables 1 and 3 provide the PACS fluxes and H. Table 5 gives diameters of
# 268 and 300 km for η = 1.20 and 1.74. The paper samples non-detections from a
# half-normal distribution. This example uses the simpler zero ± σ constraint
# for the 160 µm non-detection and compares both solutions to the quoted ranges.
# [Vilenius2018](@citep)

g = Geometry(38.73, 38.88, 1.45)
family = [
    FluxObservation(70, g, 2.6, 1.8),
    FluxObservation(100, g, 4.6, 2.4),
    FluxObservation(160, g, 2.8, 2.8; upper_limit=true),
]
family_fits = NamedTuple[]
for (η, published) in ((1.2, 268), (1.74, 300))
    result = fit_thermal(NEATM(; η), family; H=4.125, unit=:mJy, diameter_bounds=(160, 600),
                         upper_limits=:zero, phase_integral=brucker_phase_integral)
    println((; η, diameter=round(result.diameter; digits=1), albedo=round(result.albedo; digits=3), published))
    @assert isapprox(result.diameter, published; rtol=0.05)
    push!(family_fits, (; result, published))
end
