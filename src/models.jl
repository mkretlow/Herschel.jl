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

# ---------------------------------------------------------------------------
# Ellipsoidal NEATM (eNEATM): separate from the spherical STM/NEATM code above.
# ---------------------------------------------------------------------------

"""
    EllipsoidNEATM(axes, sun, observer; η=1.2, diameter=:volume)

NEATM for a triaxial ellipsoid with semi-axes proportional to `axes = (a, b, c)`
along the body-frame x, y and z axes. Every illuminated surface element is in
instantaneous equilibrium, `T = Tss μ^(1/4)`, with `μ` the cosine of the local
solar incidence angle, and emits towards the observer with its projected area.
Rotation and thermal inertia enter only through the beaming parameter `η`.

`sun` and `observer` are the directions from the body centre to the Sun and to the
observer in the body frame: either `(longitude, latitude)` in degrees, measured from
the x axis in the x–y plane and from that plane towards +z, or a 3-vector.
For a principal-axis rotator with spin along z, the latitudes are the solar and
observer aspect angles measured from the equator and the longitude difference
gives the rotational phase. The angle between the two directions must agree with the
`Geometry` phase angle to within 0.05°; [`phase_angle`](@ref) returns it.

The diameter `D` passed to [`flux`](@ref) sets the size: with `diameter=:volume`, the
diameter of the sphere of equal volume, `abc = (D/2)^3`; with `diameter=:area`, the
diameter of the disk with the projected area of the whole ellipsoid seen by the
observer. The H–D–pV relation then uses this diameter. For `a = b = c` the model
equals [`NEATM`](@ref) for any orientation.
"""
struct EllipsoidNEATM{T<:Real} <: AbstractThermalModel
    η::T
    axes::NTuple{3,Float64}
    sun::NTuple{3,Float64}
    observer::NTuple{3,Float64}
    diameter::Symbol
    function EllipsoidNEATM(axes, sun, observer; η=1.2, diameter::Symbol=:volume)
        positive(η, "beaming parameter")
        length(axes) == 3 || throw(ArgumentError("axes must have three elements"))
        foreach(a -> positive(a, "semi-axis"), axes)
        diameter in (:volume, :area) || throw(ArgumentError("diameter must be :volume or :area"))
        return new{typeof(η)}(η, Tuple(float.(axes)), body_direction(sun, "sun"),
                              body_direction(observer, "observer"), diameter)
    end
end

function body_direction(v, label)
    if length(v) == 2
        lon, lat = v
        isfinite(lon) && -90 <= lat <= 90 ||
            throw(DomainError(v, "$label latitude must be in [-90, 90] degrees"))
        return (cosd(lat) * cosd(lon), cosd(lat) * sind(lon), sind(lat))
    end
    length(v) == 3 || throw(ArgumentError("$label direction must be (lon, lat) or a 3-vector"))
    n = sqrt(sum(abs2, v))
    isfinite(n) && n > 0 || throw(DomainError(v, "$label direction must be finite and nonzero"))
    return Tuple(float.(v) ./ n)
end

# Gauss–Legendre nodes and weights on [-1, 1] (Golub–Welsch).
const AZIMUTH_RULE = let n = 64
    β = [k / sqrt(4k^2 - 1) for k in 1:(n - 1)]
    decomposition = eigen(SymTridiagonal(zeros(n), β))
    (decomposition.values, 2 .* decomposition.vectors[1, :] .^ 2)
end

beaming_parameter(model::EllipsoidNEATM) = model.η
with_beaming(model::EllipsoidNEATM, η) =
    EllipsoidNEATM(model.axes, model.sun, model.observer; η, diameter=model.diameter)
surface_temperature(::EllipsoidNEATM, T₀, μ) = T₀ * sqrt(sqrt(max(zero(μ), μ)))

dot3(u, v) = u[1]*v[1] + u[2]*v[2] + u[3]*v[3]
norm3(u) = sqrt(dot3(u, u))
unit3(u) = u ./ norm3(u)
cross3(u, v) = (u[2]*v[3] - u[3]*v[2], u[3]*v[1] - u[1]*v[3], u[1]*v[2] - u[2]*v[1])
angle3(u, v) = atand(norm3(cross3(u, v)), dot3(u, v))

"""Sun–target–observer angle in degrees defined by the body-frame directions of an [`EllipsoidNEATM`](@ref)."""
phase_angle(model::EllipsoidNEATM) = angle3(model.sun, model.observer)

"""
    projected_area(model::EllipsoidNEATM, D)

Projected area in km² of the whole ellipsoid seen from the observer direction,
for the diameter `D` in km in the model's convention.
"""
function projected_area(model::EllipsoidNEATM, D)
    a, b, c = semi_axes(model, D)
    o = model.observer
    return π * a * b * c * norm3((o[1] / a, o[2] / b, o[3] / c))
end

function semi_axes(model::EllipsoidNEATM, D)
    a, b, c = model.axes
    o = model.observer
    scale = model.diameter === :volume ? D / 2 / cbrt(a * b * c) :
            D / 2 / sqrt(a * b * c * norm3((o[1] / a, o[2] / b, o[3] / c)))
    return (a * scale, b * scale, c * scale)
end

"""
    disk_radiance(model::EllipsoidNEATM, λ, T₀; rtol=1e-7)

Integral of spectral radiance times projected area over the illuminated, visible
surface of the ellipsoid with unit volume-equivalent radius, in W m⁻² µm⁻¹ sr⁻¹ per
unit radius squared; for a sphere it equals the spherical `disk_radiance`.
"""
disk_radiance(model::EllipsoidNEATM, λ, T₀; rtol=1e-7) =
    (check_disk_inputs(λ, T₀, 0, rtol);
     ellipsoid_integral(μ -> planck(λ, surface_temperature(model, T₀, μ)), model; rtol))

# ∫ f(μ) cos(e) dA over the illuminated, visible surface of the ellipsoid with
# a·b·c = 1, where μ is the cosine of the solar incidence and e the emission angle.
# The surface point `x = A u` with `A = diag(a, b, c)` and `u` on the unit sphere has
# its normal along `A⁻¹u`. Illumination and visibility are therefore hemispheres in
# `u` about `A⁻¹ŝ` and `A⁻¹ô`: the spherical NEATM domain with an effective phase
# angle, with μ depending on azimuth as well.
function ellipsoid_integral(f, model::EllipsoidNEATM; rtol=1e-7)
    a, b, c = model.axes ./ cbrt(prod(model.axes))
    Ainv(v) = (v[1] / a, v[2] / b, v[3] / c)
    s̃, õ = Ainv(model.sun), Ainv(model.observer)
    ks, ko = norm3(s̃), norm3(õ)
    e3, o′ = s̃ ./ ks, õ ./ ko
    α′ = angle3(e3, o′)
    α′ >= 180 - 1e-12 && return 0.0
    # Orthonormal frame about the effective subsolar pole e3, with o′ in the e1–e3 plane.
    perp = o′ .- dot3(o′, e3) .* e3
    if norm3(perp) < 1e-12
        trial = abs(e3[1]) < 0.9 ? (1.0, 0.0, 0.0) : (0.0, 1.0, 0.0)
        perp = trial .- dot3(trial, e3) .* e3
    end
    e1 = unit3(perp)
    e2 = cross3(e3, e1)
    s, cα = sincosd(α′)
    # The weight `a·b·c·|A⁻¹ô|` turns the solid angle in u into projected area; a·b·c = 1.
    # The azimuth integral is smooth and uses a fixed Gauss–Legendre rule; nesting
    # adaptive quadrature is accurate but takes minutes to compile.
    nodes, weights = AZIMUTH_RULE
    function ring(t)
        μ′ = t^4
        sinχ = sqrt(max(zero(μ′), 1 - μ′^2))
        p, q = μ′ * cα, sinχ * s
        p <= -q && return 0.0
        ψmax = p >= q ? float(π) : acos(clamp(-p / q, -1, 1))
        total = 0.0
        for (x, w) in zip(nodes, weights)
            sψ, cψ = sincos(ψmax * x)
            u = sinχ * cψ .* e1 .+ sinχ * sψ .* e2 .+ μ′ .* e3
            μ = ks * μ′ / norm3(Ainv(u))
            total += w * (p + q * cψ) * f(μ)
        end
        return 4t^3 * ψmax * total
    end
    limb = sqrt(sqrt(max(zero(s), s)))
    intervals = α′ == 0 || α′ == 90 ? (0.0, 1.0) : α′ < 90 ? (0.0, limb, 1.0) : (0.0, limb)
    return ko * first(quadgk(ring, intervals...; rtol))
end

function flux(model::EllipsoidNEATM, λ::Real, D, pv, geometry::Geometry;
              unit=:Jy, emissivity=0.9, spectral_emissivity=nothing, G=0.15,
              phase_integral=nothing, solar_constant=S0, rtol=1e-7)
    positive(λ, "wavelength")
    positive(D, "diameter")
    positive(rtol, "relative integration tolerance")
    isfinite(pv) && pv >= 0 || throw(DomainError(pv, "geometric albedo must be finite and nonnegative"))
    α = phase_angle(model)
    abs(α - geometry.α) <= 0.05 ||
        throw(ArgumentError("body-frame phase angle $(round(α; digits=3))° differs from geometry.α = $(geometry.α)°"))
    A = bond_albedo(pv; G, phase_integral)
    T₀ = Tss(geometry.r, A, model.η, emissivity; solar_constant)
    ελ = isnothing(spectral_emissivity) ? emissivity : spectral_emissivity(λ)
    0 <= ελ <= 1 || throw(DomainError(ελ, "spectral emissivity must be in [0, 1]"))
    radius = cbrt(prod(semi_axes(model, D)))
    radius_ratio = 1000radius / (aum * geometry.Δ)
    fλ = ελ * radius_ratio^2 * disk_radiance(model, λ, T₀; rtol)
    unit === :SI && return fλ
    unit === :Jy && return w2jy(fλ, λ)
    unit === :mJy && return 1000w2jy(fλ, λ)
    throw(ArgumentError("unit must be :Jy, :mJy or :SI"))
end
