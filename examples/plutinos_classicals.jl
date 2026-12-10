# # Plutinos and classical TNOs
#
# Fit color-corrected flux densities using the observer geometry of each instrument.
# The absolute magnitude sets albedo through the H–D–pV relation. These fits use
# the tabulated weights and a fixed H. The papers provide confidence intervals
# from perturbing optical and infrared inputs.
#
# ![NEATM spectra and measured PACS and MIPS fluxes for Lempo and Varda](../assets/figures/plutinos-classicals.svg) #md
#
# Each Lempo curve uses the observing geometry of its instrument. Varda's #md
# dashed curve uses the published parameters. [PDF](../assets/figures/plutinos-classicals.pdf) #md
#
# ## Lempo and 2000 GN171 (Part V)
#
# Tables 2, 3, 5 and 6 supply the PACS and MIPS data, H, and comparison values.
# The paper's designation for Lempo is 1999 TC36.
# [Mommert2012](@citep)

using Herschel

measurements(λ, g, f, σ) = [FluxObservation(x, g, y, s) for (x,y,s) in zip(λ,f,σ)]
pacs(g, f, σ) = measurements((70, 100, 160), g, f, σ)
mips(g, f, σ) = measurements((23.68, 71.42), g, f, σ)
comparisons = NamedTuple[]
fit_cases = Dict{String,NamedTuple}()

lempo_pacs = pacs(Geometry(30.6722, 30.8956, 1.9), (27.2, 22.3, 11.0), (1.4, 1.9, 1.6))
lempo_mips = mips(Geometry(31.0977, 30.9436, 1.9), (1.233, 25.30), (0.022, 2.53))
gn171_pacs = pacs(Geometry(28.2876, 28.4320, 2.0), (3.2, 5.8, 3.2), (0.7, 1.1, 1.3))
gn171_mips = mips(Geometry(28.5040, 28.0070, 1.8), (0.258, 5.60), (0.031, 4.00))
for (target, obs, H, published) in (
    ("Lempo", [lempo_pacs; lempo_mips], 5.41, (393.1, 0.079, 1.10)),
    ("2000 GN171", [gn171_pacs; gn171_mips], 6.45, (147.1, 0.215, 1.11)),
)
    result = fit_thermal(NEATM(), obs; H, unit=:mJy, diameter_bounds=(60, 1000),
                         eta_bounds=(0.5, 2.5), phase_integral=brucker_phase_integral)
    fitted = round.((result.diameter, result.albedo, result.eta); digits=3)
    push!(comparisons, (; target, fitted, published))
    fit_cases[target] = (; obs, result, published)
    @assert isapprox(result.diameter, published[1]; rtol=0.02)
    @assert isapprox(result.eta, published[3]; rtol=0.03)
end
foreach(println, comparisons)

# ## 2002 MS4 and 2005 RN43 (Part VI)
#
# Use the PACS-only fits in Table 6 with η fixed at 1.2. The geometry below
# uses the mean of the two Table 2 visits. The fluxes and H are from Tables 3
# and 5. The three numbers printed are D in km, pV and η.
# [Vilenius2012](@citep)

for (target, g, f, σ, H, published) in (
    ("2002 MS4", Geometry(47.16715, 46.9166, 1.195), (26.3, 35.8, 21.6), (1.3, 1.5, 4.2), 4.0, (988, 0.046, 1.2)),
    ("2005 RN43", Geometry(40.6885, 41.145, 1.27), (24.8, 23.9, 13.9), (1.3, 1.8, 1.9), 3.89, (679, 0.107, 1.2)),
)
    obs = pacs(g, f, σ)
    result = fit_thermal(NEATM(), obs; H, unit=:mJy, diameter_bounds=(250, 1800),
                         phase_integral=brucker_phase_integral)
    fitted = round.((result.diameter, result.albedo, result.eta); digits=3)
    println((; target, fitted, published))
    fit_cases[target] = (; obs, result, published)
    @assert isapprox(result.diameter, published[1]; rtol=0.01)
end

# ## Varda and 2002 AW197 (Part X)
#
# These Herschel-only solutions leave η free. Tables 2 and 4 provide the PACS
# photometry and optical magnitudes, and Table 5 gives the fit results.
# [Vilenius2014](@citep)
#
# The [posterior guide](../posteriors.md) uses the Varda photometry to estimate #md
# credible intervals with uncertainty in its absolute magnitude. #md

for (target, g, f, σ, H, published) in (
    ("Varda", Geometry(47.62, 47.99, 1.11), (23.1, 26.2, 19.0), (1.7, 2.0, 2.1), 3.61, (792, 0.102, 0.84)),
    ("2002 AW197", Geometry(46.34, 46.27, 1.24), (17.0, 20.2, 15.3), (1.3, 1.7, 1.5), 3.568, (714, 0.130, 1.04)),
)
    obs = pacs(g, f, σ)
    result = fit_thermal(NEATM(), obs; H, unit=:mJy, diameter_bounds=(250, 1500),
                         eta_bounds=(0.5, 2.5), phase_integral=brucker_phase_integral)
    fitted = round.((result.diameter, result.albedo, result.eta); digits=3)
    println((; target, fitted, published))
    fit_cases[target] = (; obs, result, published)
    @assert isapprox(result.diameter, published[1]; rtol=0.01)
    @assert isapprox(result.eta, published[3]; rtol=0.02)
end
