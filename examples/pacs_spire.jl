# # Chiron and Quaoar across PACS and SPIRE (Part VIII)
#
# Fit Chiron's PACS and Spitzer/MIPS measurements from Tables 2 and 3.
# Table 4 gives 210.0 km, pV = 0.176, and η = 0.91 for this instrument selection.
# Evaluate the same model at SPIRE wavelengths to see how the fit extrapolates.
# [Fornasier2013](@citep)
#
# ![Chiron's fitted spectrum and Quaoar's measured-to-model flux ratios](../assets/figures/pacs-spire.svg) #md
#
# Chiron's hollow points mark the held-out SPIRE data. Downward triangles #md
# show the quoted 1σ noise levels for non-detections. Quaoar's error bars #md
# propagate the photometric errors through the flux ratio. [PDF](../assets/figures/pacs-spire.pdf) #md

using Herschel

g_pacs = Geometry(16.282, 16.635, 3.3)
g_mips = Geometry(13.462, 13.238, 4.2)
obs = [
    FluxObservation(70, g_pacs, 70.8, 3.1),
    FluxObservation(100, g_pacs, 46.2, 2.3),
    FluxObservation(160, g_pacs, 22.8, 2.9),
    FluxObservation(23.68, g_mips, 54.44, 1.641),
    FluxObservation(71.42, g_mips, 147.50, 10.701),
]
chiron = fit_thermal(NEATM(), obs; H=5.92, unit=:mJy, diameter_bounds=(120, 350),
                     eta_bounds=(0.5, 2.5), phase_integral=brucker_phase_integral)
println((diameter=chiron.diameter, albedo=chiron.albedo, eta=chiron.eta))
@assert isapprox(chiron.diameter, 210.0; atol=1)
@assert isapprox(chiron.eta, 0.91; atol=0.01)
println("SPIRE extrapolation (mJy) at 250, 350, and 500 μm")
chiron_spire = [
    FluxObservation(250, g_pacs, 11.1, 1.9),
    FluxObservation(350, g_pacs, 2.9, 2.9; upper_limit=true),
    FluxObservation(500, g_pacs, 3.2, 3.2; upper_limit=true),
]
println(flux(chiron.model, getproperty.(chiron_spire, :λ), chiron.diameter, chiron.albedo, g_pacs;
             unit=:mJy, phase_integral=brucker_phase_integral))
println("Paper's 250 μm detection is 11.1 ± 1.9 mJy. The 350 and 500 μm 1σ noise levels are 2.9 and 3.2 mJy.")

# ## Quaoar's long-wavelength residuals
#
# The paper reports a long-wavelength deficit for Quaoar. Predict PACS and SPIRE
# from the published MIPS+PACS parameters, and compare the six measured bands from
# Table 2. The output is observed divided by predicted flux. The 250 and 350 µm
# values fall below the grey model. The 500 µm measurement has a 2.5 mJy error.
g_quaoar = Geometry(43.136, 43.355, 1.2)
λ = [70, 100, 160, 250, 350, 500]
measured = [32.1, 41.5, 29.9, 17.3, 10.4, 7.3]
measured_sigma = [2.4, 3.1, 2.4, 1.9, 1.8, 2.5]
grey = flux(NEATM(; η=1.73), λ, 1073.6, 0.127, g_quaoar;
            unit=:mJy, phase_integral=brucker_phase_integral)
println(collect(zip(λ, round.(measured ./ grey; digits=2))))
@assert all(measured[4:5] .< grey[4:5])
