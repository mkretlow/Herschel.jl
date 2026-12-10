# # Scattered-disc and detached objects (Part IV)
#
# Part IV measured 15 scattered-disc and detached objects with PACS
# [SantosSanz2012](@citep). Without Spitzer data the paper fixes η = 1.20, the mean
# Spitzer value for TNOs [Stansberry2008](@citep). Where MIPS 24 and 70 µm fluxes
# exist, η floats in a joint PACS and MIPS fit. The model uses the
# [Brucker2009](@citet) phase integral and emissivity 0.9.
#
# ![PACS and MIPS photometry with joint NEATM fits for Typhon and Ceto](../assets/figures/scattered-detached.svg) #md
#
# Each curve uses the observing geometry of its instrument. The PACS and MIPS #md
# epochs differ by up to four years. [PDF](../assets/figures/scattered-detached.pdf) #md
#
# ## PACS only, fixed η
#
# The PACS geometry is the mean of the two visits in Table 2. The fluxes are the
# color-corrected values in Table 3, and H comes from Table 1. Table 5 gives the
# published diameters. Eris is fitted with H = −1.12, which puts its albedo near 0.86.

using Herschel

pacs(g, f, σ) = [FluxObservation(λ, g, x, s) for (λ, x, s) in zip((70, 100, 160), f, σ)]
mips(g, f, σ) = [FluxObservation(λ, g, x, s) for (λ, x, s) in zip((23.68, 71.42), f, σ)]
visits(a, b) = Geometry(((a .+ b) ./ 2)...)

pacs_data = Dict(
    "1996 TL66"  => (visits((35.7245, 35.8103, 1.59), (35.7250, 35.8289, 1.59)), (9.6, 9.7, 9.2), (1.2, 1.1, 2.2), 5.39),
    "2002 XU93"  => (visits((21.1063, 21.4432, 2.58), (21.1064, 21.4399, 2.58)), (16.5, 15.0, 6.2), (0.9, 1.6, 2.1), 8.11),
    "2007 OR10"  => (visits((86.3285, 86.5992, 0.65), (86.3305, 86.5534, 0.66)), (3.7, 4.8, 6.7), (1.1, 1.4, 2.3), 1.96),
    "2007 UK126" => (visits((44.9448, 45.1702, 1.27), (44.9440, 45.1572, 1.27)), (13.7, 12.3, 7.2), (1.1, 1.3, 2.2), 3.69),
    "Eris"       => (visits((96.6522, 96.8807, 0.59), (96.6518, 96.8326, 0.60)), (2.0, 3.7, 5.6), (0.6, 1.0, 1.6), -1.12),
    "Ceto"       => (visits((31.6508, 31.8552, 1.81), (31.6524, 31.8666, 1.80)), (12.3, 10.5, 6.2), (0.7, 1.0, 4.8), 6.54),
    "Typhon"     => (visits((18.2160, 18.5731, 2.90), (18.2162, 18.5690, 2.91)), (28.5, 21.4, 9.1), (1.2, 1.2, 2.4), 7.72),
)
fit_cases = Dict{String,NamedTuple}()

for (target, published) in (("1996 TL66", 341), ("2002 XU93", 173), ("2007 OR10", 1280),
                            ("2007 UK126", 599), ("Eris", 2420))
    g, f, σ, H = pacs_data[target]
    obs = pacs(g, f, σ)
    result = fit_thermal(NEATM(), obs; H, unit=:mJy, diameter_bounds=(50, 4000),
                         phase_integral=brucker_phase_integral)
    println((; target, diameter=round(result.diameter; digits=1),
             albedo=round(result.albedo; digits=3), published))
    fit_cases[target] = (; obs, result, published=(published, 1.2))
    @assert isapprox(result.diameter, published; rtol=0.015)
end

# ## PACS and MIPS, floating η
#
# Table 4 gives the MIPS fluxes and their own geometry. Combining them with the
# PACS fluxes constrains the colour temperature, so η is fitted. The published
# values are the PACS/MIPS rows of Table 5.

mips_data = Dict(
    "1996 TL66" => (Geometry(35.4370, 34.9378, 1.4), (0.324, 10.12), (0.020, 1.40)),
    "2002 XU93" => (Geometry(21.0896, 20.8251, 2.7), (2.431, 14.12), (0.052, 1.19)),
    "Ceto"      => (Geometry(27.9924, 27.6753, 2.0), (1.419, 14.6), (0.047, 2.6)),
    "Typhon"    => (Geometry(17.6784, 17.5110, 3.3), (4.974, 27.46), (0.125, 3.43)),
)

for (target, published) in (("1996 TL66", (339, 1.15)), ("2002 XU93", (164, 1.12)),
                            ("Ceto", (281, 1.04)), ("Typhon", (185, 1.48)))
    g, f, σ, H = pacs_data[target]
    obs = [pacs(g, f, σ); mips(mips_data[target]...)]
    result = fit_thermal(NEATM(), obs; H, unit=:mJy, diameter_bounds=(50, 1000),
                         eta_bounds=(0.5, 2.5), phase_integral=brucker_phase_integral)
    fitted = round.((result.diameter, result.albedo, result.eta); digits=3)
    println((; target, fitted, published))
    fit_cases[target * " (PACS+MIPS)"] = (; obs, result, published)
    @assert isapprox(result.diameter, published[1]; rtol=0.01)
    @assert isapprox(result.eta, published[2]; atol=0.02)
end

# All nine diameters agree with Table 5 within 1.5%, and the fitted η values
# agree within 0.02. The [figure gallery](../figures.md) shows the diameter #md
# differences next to the other papers. #md
