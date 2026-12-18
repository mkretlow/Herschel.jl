module Herschel

using CSV: CSV
using Downloads: Downloads
using EzXML: EzXML
using LinearAlgebra: SymTridiagonal, eigen
using Optim: Optim
using QuadGK: quadgk
using Random: default_rng
using SpecialFunctions: erfc, erfcx

export about, diam2H, H2diam, diam2p, d1d2, Tss, flux_stm, flux_neatm, jy2w, w2jy, pv2A, B, ellipsoid_Δmag
export AbstractThermalModel, SphericalThermalModel, STM, NEATM, EllipsoidNEATM, Geometry, flux, disk_radiance,
       phase_angle, projected_area,
       surface_temperature, beaming_parameter, with_beaming, brucker_phase_integral
export FluxObservation, fit_thermal, tno_fluxes, download_tno_fluxes
export thermal_posterior, posterior_samples

const c = 299792458
const h = 6.62607015e-34
const k = 1.380649e-23
const σ = 5.670374419e-8
const S0 = 1361
const aum = 149597870700
const PLANCK_C1 = 2h * c^2 * 1e24
const PLANCK_C2 = h * c / k * 1e6

"""Print a short description of the package."""
about() = print("Radiometry of Small Solar System Bodies (STM,NEATM)")

"""Maximum light-curve amplitude in magnitudes for ellipsoid axes `a, b, c` and aspect angle `ψ` in radians."""
function ellipsoid_Δmag(a, b, c, ψ=π/2)
    h1 = sin(ψ)^2 * (a^2 / b^2 - 1)
    h2 = 1 + cos(ψ)^2 * (a^2 / c^2 - 1)
    return 1.25 * log10(1 + h1 / h2)
end

"""Convert flux density from W m⁻² µm⁻¹ to Jy at wavelength `λ` in µm."""
w2jy(fw, λ) = fw * λ^2 * 1e20 / c

"""Convert flux density from Jy to W m⁻² µm⁻¹ at wavelength `λ` in µm."""
jy2w(fj, λ) = fj / λ^2 * c / 1e20

"""Diameter in km from absolute magnitude `H` and geometric albedo `p` in the same band."""
H2diam(H, p=0.15, D0=1330) = D0 / sqrt(p) * 10^(-H/5)

"""Absolute magnitude from diameter `D` in km and same-band geometric albedo `p`."""
diam2H(D, p=0.15, D0=1330) = -5log10(sqrt(p) / D0 * D)

"""Geometric albedo from diameter `D` in km and absolute magnitude `H`."""
diam2p(D, H, D0=1330) = (D0 / D * 10^(-H/5))^2

"""Component diameters from effective diameter `d12` and secondary minus primary magnitude `dmag`, assuming equal albedos."""
function d1d2(d12, dmag)
    ratio = 10^(-dmag/5)
    return (d12 / hypot(1, ratio), d12 / hypot(1, inv(ratio)))
end

q(G) = 0.29 + 0.684G

"""Brucker et al. (2009) phase integral for a TNO with geometric albedo `pv`."""
brucker_phase_integral(pv) = 0.479 + 0.336pv

"""Bond albedo from geometric albedo `pv` and IAU H–G slope parameter `G`."""
pv2A(pv, G=0.15) = pv * q(G)

"""
    Tss(r, A, η=1, ϵ=0.9; solar_constant=1361)

Subsolar temperature in K at heliocentric distance `r` in au, with Bond albedo `A`,
beaming parameter `η`, and bolometric emissivity `ϵ`.
"""
function Tss(r, A, η=1.0, ϵ=0.9; solar_constant=S0)
    positive(r, "heliocentric distance")
    positive(η, "beaming parameter")
    positive(solar_constant, "solar constant")
    0 < ϵ <= 1 || throw(DomainError(ϵ, "emissivity must be in (0, 1]"))
    0 <= A <= 1 || throw(DomainError(A, "Bond albedo must be in [0, 1]"))
    return sqrt(sqrt(solar_constant * (1 - A) / (η * σ * ϵ * r^2)))
end

function positive(x, label)
    isfinite(x) && x > 0 || throw(DomainError(x, "$label must be finite and positive"))
    return x
end

"""
    B(λ, T)

Planck spectral radiance in W m⁻² sr⁻¹ µm⁻¹ for wavelength `λ` in µm and temperature `T` in K.
"""
function B(λ, T)
    positive(λ, "wavelength")
    isfinite(T) && T >= 0 || throw(DomainError(T, "temperature must be finite and nonnegative"))
    return planck(λ, T)
end

planck(λ, T) = iszero(T) ? zero(float(λ * T)) : PLANCK_C1 / (λ^5 * expm1(PLANCK_C2 / (λ*T)))

include("models.jl")
include("fit.jl")
include("posterior.jl")
include("catalog.jl")
include("part_xv.jl")

end
