# # Phase dependence in Harris (1998)
#
# Table II gives flux relative to opposition for an STM and three NEATM
# wavelengths. The NEATM ratios depend on wavelength times the subsolar
# temperature. Use the paper's stated 425.3 K directly to isolate the geometry.
# [Harris1998](@citet), Table II.
#
# ![STM and NEATM phase curves with residuals against Harris Table II](../assets/figures/harris.svg) #md
#
# Curves use the package model and markers show Table II. Residuals are shown #md
# in units of the table's last reported decimal place. [PDF](../assets/figures/harris.pdf) #md

using Herschel, Printf

angles = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 180]
wavelengths = [4.8, 10.0, 20.0]
published_stm = [1.000, 0.912, 0.832, 0.759, 0.692, 0.631, 0.575, 0.525, 0.479,
                 0.437, 0.398, 0.363, 0.331, 0.191]
published = [
    1.000 1.000 1.000
    0.985 0.985 0.986
    0.940 0.943 0.948
    0.870 0.879 0.890
    0.778 0.797 0.817
    0.673 0.705 0.733
    0.561 0.605 0.642
    0.449 0.504 0.548
    0.344 0.406 0.454
    0.249 0.314 0.364
    0.170 0.232 0.281
    0.107 0.162 0.206
    0.061 0.105 0.142
    0.000 0.000 0.000
]

ratio(model, λ, α) = disk_radiance(model, λ, 425.3, α) / disk_radiance(model, λ, 425.3, 0)
computed = [ratio(NEATM(), λ, α) for α in angles, λ in wavelengths]
println("Phase     STM      NEATM 4.8 / 10 / 20 µm")
for (i, α) in enumerate(angles)
    @printf("%3d°      %.3f    %.3f / %.3f / %.3f\n", α, ratio(STM(), 10, α), computed[i, :]...)
end
@show maximum(abs.(computed - published))
@assert maximum(abs.(computed - published)) < 0.0006

# The STM coefficient gives a wavelength-independent reduction, whereas the
# NEATM wavelength dependence reflects the changing distribution of visible
# temperatures. The empirical STM phase law has its usual main-belt range
# of roughly 0–30°. Larger angles here reproduce the table's extrapolation.
