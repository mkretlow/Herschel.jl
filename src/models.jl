"""Supertype for thermal models. Implement scalar `flux` to use a new model with `fit_thermal`."""
abstract type AbstractThermalModel end

"""Supertype for spherical models that integrate a temperature law about the subsolar axis."""
abstract type SphericalThermalModel <: AbstractThermalModel end

"""
    STM(; η=0.756, β=0.01)

Standard Thermal Model with beaming parameter `η` and linear thermal phase coefficient
`β` in mag/deg. The default coefficient follows the IRAS STM in Harris (1998).
"""
struct STM{T<:Real,S<:Real} <: SphericalThermalModel
    η::T
    β::S
    function STM(; η=0.756, β=0.01)
        positive(η, "beaming parameter")
        isfinite(β) && β >= 0 || throw(DomainError(β, "phase coefficient must be finite and nonnegative"))
        return new{typeof(η),typeof(β)}(η, β)
    end
end

"""
    NEATM(; η=1.2)

Near-Earth Asteroid Thermal Model with beaming parameter `η`. The default follows Harris (1998).
"""
struct NEATM{T<:Real} <: SphericalThermalModel
    η::T
    NEATM(; η=1.2) = new{typeof(η)}(positive(η, "beaming parameter"))
end

"""
    Geometry(r, Δ, α=0)

Observing geometry. `r` is the Sun–target distance in au, `Δ` the observer–target
distance in au, and `α` the Sun–target–observer angle in degrees.
"""
struct Geometry{T<:Real}
    r::T
    Δ::T
    α::T
    function Geometry(r::Real, Δ::Real, α::Real=0)
        positive(r, "heliocentric distance")
        positive(Δ, "observer distance")
        0 <= α <= 180 || throw(DomainError(α, "phase angle must be in [0, 180] degrees"))
        values = promote(float(r), float(Δ), float(α))
        return new{typeof(first(values))}(values...)
    end
end

"""Return the beaming parameter of a model."""
beaming_parameter(model::Union{STM,NEATM}) = model.η

"""Return a model with beaming parameter `η`. Extend this and `beaming_parameter` for custom floating-η fits."""
with_beaming(model::STM, η) = STM(; η, β=model.β)
with_beaming(::NEATM, η) = NEATM(; η)

"""
    surface_temperature(model, T₀, μ)

Temperature in K at a surface point with solar incidence cosine `μ` and reference temperature
`T₀`. For both STM and NEATM, the dayside law is `T₀ * μ^(1/4)`.
"""
surface_temperature(::Union{STM,NEATM}, T₀, μ) = T₀ * sqrt(sqrt(max(zero(μ), μ)))

# Integral of max(0, cos(emission angle)) over a ring at constant μ.
function projected_ring(μ, s, c)
    a = μ * c
    b = sqrt(max(zero(μ), 1 - μ^2)) * s
    a >= b && return 2π * a
    a <= -b && return zero(a)
    θ = acos(clamp(-a/b, -1, 1))
    return 2b * (sin(θ) - θ * cos(θ))
end

function check_disk_inputs(λ, T₀, α, rtol)
    positive(λ, "wavelength")
    isfinite(T₀) && T₀ >= 0 || throw(DomainError(T₀, "temperature must be finite and nonnegative"))
    0 <= α <= 180 || throw(DomainError(α, "phase angle must be in [0, 180] degrees"))
    positive(rtol, "relative integration tolerance")
end

"""
    disk_radiance(model, λ, T₀, α; rtol=1e-7)

Integrate spectral radiance over the projected unit disk. The generic spherical
method integrates the visible rings of the illuminated hemisphere. Extend
`surface_temperature` to change its temperature law, or `disk_radiance` to
change the integration domain or emission geometry. `α` is in degrees.
"""
function disk_radiance(model::SphericalThermalModel, λ, T₀, α; rtol=1e-7)
    check_disk_inputs(λ, T₀, α, rtol)
    α == 180 && return zero(float(T₀))
    s, c = sincosd(α)
    integrand(t) = 4t^3 * projected_ring(t^4, s, c) * planck(λ, surface_temperature(model, T₀, t^4))
    # Split at the ring that touches the limb. For α > 90°, rings beyond it are hidden.
    limb = sqrt(sqrt(max(zero(s), s)))
    intervals = α == 0 || α == 90 ? (0.0, 1.0) : α < 90 ? (0.0, limb, 1.0) : (0.0, limb)
    return first(quadgk(integrand, intervals...; rtol))
end

function disk_radiance(model::STM, λ, T₀, α; rtol=1e-7)
    check_disk_inputs(λ, T₀, α, rtol)
    integrand(t) = 8π * t^7 * planck(λ, surface_temperature(model, T₀, t^4))
    return first(quadgk(integrand, 0.0, 1.0; rtol)) * 10^(-0.4 * model.β * α)
end

"""
    flux(model, λ, D, pv, geometry; unit=:Jy, emissivity=0.9, spectral_emissivity=nothing,
         G=0.15, phase_integral=nothing, solar_constant=1361, rtol=1e-7)

Monochromatic thermal flux density for wavelength `λ` in µm, diameter `D` in km, and
geometric albedo `pv`. Pass an array or tuple of wavelengths for a spectrum.
Units are `:Jy`, `:mJy`, or `:SI` (W m⁻² µm⁻¹). The default phase integral uses the
IAU H–G slope `G`. Supply a number or a callable of `pv` to override it, such as
[`brucker_phase_integral`](@ref). The bolometric emissivity sets the temperature.
A callable `spectral_emissivity(λ)` can set the monochromatic emissivity separately.
"""
function flux(model::SphericalThermalModel, λ::Real, D, pv, geometry::Geometry;
              unit=:Jy, emissivity=0.9, spectral_emissivity=nothing, G=0.15,
              phase_integral=nothing, solar_constant=S0, rtol=1e-7)
    positive(λ, "wavelength")
    positive(D, "diameter")
    positive(rtol, "relative integration tolerance")
    isfinite(pv) && pv >= 0 || throw(DomainError(pv, "geometric albedo must be finite and nonnegative"))
    A = bond_albedo(pv; G, phase_integral)
    T₀ = Tss(geometry.r, A, beaming_parameter(model), emissivity; solar_constant)
    ελ = isnothing(spectral_emissivity) ? emissivity : spectral_emissivity(λ)
    0 <= ελ <= 1 || throw(DomainError(ελ, "spectral emissivity must be in [0, 1]"))
    radius_ratio = 500D / (aum * geometry.Δ)
    fλ = ελ * radius_ratio^2 * disk_radiance(model, λ, T₀, geometry.α; rtol)
    unit === :SI && return fλ
    unit === :Jy && return w2jy(fλ, λ)
    unit === :mJy && return 1000w2jy(fλ, λ)
    throw(ArgumentError("unit must be :Jy, :mJy or :SI"))
end

function bond_albedo(pv; G=0.15, phase_integral=nothing)
    integral = isnothing(phase_integral) ? q(G) :
               phase_integral isa Real ? phase_integral : phase_integral(pv)
    return pv * positive(integral, "phase integral")
end

model_bond_albedo(pv, kwargs) =
    bond_albedo(pv; G=get(kwargs, :G, 0.15), phase_integral=get(kwargs, :phase_integral, nothing))

function flux(model::AbstractThermalModel, wavelengths::Union{AbstractArray,Tuple}, D, pv, geometry::Geometry; kwargs...)
    return map(λ -> flux(model, λ, D, pv, geometry; kwargs...), wavelengths)
end

"""
    flux_stm(λ, D, pv, r, Δ, α, η; β=0.01, kwargs...)
    flux_stm(D, pv, r, Δ, α[, η]; wavelengths, β=0.01, kwargs...)

Evaluate the STM with `η=0.756` by default. With the `wavelengths` keyword, return a
two-column matrix of wavelengths and flux densities. See [`flux`](@ref) for units and options.
"""
flux_stm(λ, D, pv, r, Δ, α, η; β=0.01, kwargs...) =
    flux(STM(; η, β), λ, D, pv, Geometry(r, Δ, α); kwargs...)

function flux_stm(D, pv, r, Δ, α, η=0.756; wavelengths, β=0.01, kwargs...)
    λ = wavelengths isa Real ? [wavelengths] : collect(wavelengths)
    return hcat(λ, flux_stm(λ, D, pv, r, Δ, α, η; β, kwargs...))
end

"""
    flux_neatm(λ, D, pv, r, Δ, α, η; kwargs...)
    flux_neatm(D, pv, r, Δ, α[, η]; wavelengths, kwargs...)

Evaluate NEATM with `η=1.2` by default. With the `wavelengths` keyword, return a
two-column matrix of wavelengths and flux densities. See [`flux`](@ref) for units and options.
"""
flux_neatm(λ, D, pv, r, Δ, α, η; kwargs...) =
    flux(NEATM(; η), λ, D, pv, Geometry(r, Δ, α); kwargs...)

function flux_neatm(D, pv, r, Δ, α, η=1.2; wavelengths, kwargs...)
    λ = wavelengths isa Real ? [wavelengths] : collect(wavelengths)
    return hcat(λ, flux_neatm(λ, D, pv, r, Δ, α, η; kwargs...))
end
