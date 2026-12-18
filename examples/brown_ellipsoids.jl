# # Ellipsoids in Brown (1985)
#
# [Brown1985](@citet) put triaxial ellipsoids into the standard radiometric model.
# At zero phase that model has the NEATM temperature law, `T = Tss μ^(1/4)`,
# so `EllipsoidNEATM` with a given subsolar temperature reproduces it directly.
# Fig. 7 also covers phase angles up to 120°. The paper gives figures, not tables. The
# markers below are curves digitized from the 300 dpi scans, independently of the
# model (`test/data/README.md`), and are accurate to about a line width.
#
# ![Brown (1985) Figs. 2, 6 and 7 reproduced with EllipsoidNEATM](../assets/figures/brown-ellipsoids.svg) #md
#
# Lines use the package model and markers show the digitized curves. In Fig. 7 the #md
# phase angle runs from 0° (orange, top) to 120° (blue, bottom) in 10° steps. #md
# [PDF](../assets/figures/brown-ellipsoids.pdf) #md

using Herschel, Printf

rows = [split(line, ',') for line in
        Iterators.drop(eachline(joinpath(pkgdir(Herschel), "test", "data", "brown1985_digitized.csv")), 1)]
number(s) = parse(Float64, s)

# ## Fig. 2: ellipsoid against a sphere of the same projected area
#
# The Sun and the observer are on the x axis, with axis `a` along the line of sight
# and `c = 1`. The ratio compares the ellipsoid with a sphere of radius √(bc),
# which has the same projected area. The silhouette of the unit-volume ellipsoid
# seen along x has area π·∛(ab)/a for c = 1.

function brown_ratio(T, λ, cb, ab)
    b = 1 / cb
    a = ab * b
    ellipsoid = disk_radiance(EllipsoidNEATM((a, b, 1), (0, 0), (0, 0)), λ, T) / (π * cbrt(a * b) / a)
    return ellipsoid / (disk_radiance(NEATM(), λ, T, 0) / π)
end

fig2 = [r for r in rows if r[1] == "2"]
residual2 = [number(r[8]) - brown_ratio(number.(r[2:5])...) for r in fig2]
@printf("Fig. 2: %d points, rms %.4f, max %.4f in f/F\n", length(residual2),
        sqrt(sum(abs2, residual2) / length(residual2)), maximum(abs, residual2))

# At small a/b the body becomes a disk facing the Sun at the subsolar temperature,
# and all curves for one temperature and wavelength meet:

for (T, λ) in ((394, 20), (249, 10), (197, 10))
    @printf("%d K, %2d µm: flat-disk limit %.3f\n", T, λ, brown_ratio(T, λ, 1, 1e-4))
end

# ## Fig. 6: rotational light curve at zero phase
#
# A 0.5 : 1 : 1 ellipsoid rotates about c at 249 K. At 0° the short axis points
# at the observer. An isothermal body would follow the projected area, from 1 down to 0.5.
# The equilibrium temperature law deepens the minimum, most strongly at short
# wavelengths.

curve(λ, φ) = disk_radiance(EllipsoidNEATM((0.5, 1, 1), (-φ, 0), (-φ, 0)), λ, 249)
fig6 = [r for r in rows if r[1] == "6"]
residual6 = [number(r[8]) - curve(number(r[3]), number(r[7])) / curve(number(r[3]), 0) for r in fig6]
for λ in (5, 10, 20)
    @printf("%2d µm: minimum %.3f of maximum\n", λ, curve(λ, 90) / curve(λ, 0))
end
@printf("Fig. 6: %d points, rms %.4f, max %.4f\n", length(residual6),
        sqrt(sum(abs2, residual6) / length(residual6)), maximum(abs, residual6))

# ## Fig. 7: light curves from 0° to 120° phase
#
# A 1 : 1.5 : 1 ellipsoid at 10 µm and 249 K, with the spin axis perpendicular to the
# line of sight. The Sun lies in the equatorial plane at longitude `α − φ`, the
# observer at `−φ`. Brown's flux scale is arbitrary, so a single scale factor is fitted
# to all 13 curves.

light_curve(α, φ) = disk_radiance(EllipsoidNEATM((1, 1.5, 1), (α - φ, 0), (-φ, 0)), 10, 249)
fig7 = [r for r in rows if r[1] == "7"]
model7 = [light_curve(number(r[6]), number(r[7])) for r in fig7]
data7 = [number(r[8]) for r in fig7]
scale7 = sum(model7 .* data7) / sum(abs2, model7)
residual7 = data7 .- scale7 .* model7
@printf("Fig. 7: %d points, rms %.3f, max %.3f on Brown's 0–100 scale\n", length(residual7),
        sqrt(sum(abs2, residual7) / length(residual7)), maximum(abs, residual7))
@assert maximum(abs, residual2) < 0.025 && maximum(abs, residual6) < 0.01 && maximum(abs, residual7) < 1

# The model matches all three figures to within the width of the printed lines.
# Fig. 7 tests the geometry at nonzero phase angles, including the sense of the
# Sun's longitude. Mirroring it, `(-α - φ, 0)`, gives a visibly different family of curves.
