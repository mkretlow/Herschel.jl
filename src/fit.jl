"""
    FluxObservation(λ, geometry, value, sigma; upper_limit=false)

One flux measurement at wavelength `λ` in µm. Use a common unit for all fluxes
and uncertainties in a fit. For an upper limit, `value` is the bound and `sigma`
is the underlying 1σ noise. A detection may have negative measured flux.
"""
struct FluxObservation{T<:Real,G<:Geometry}
    λ::T
    geometry::G
    value::T
    sigma::T
    upper_limit::Bool
    function FluxObservation(λ::Real, geometry::Geometry, value::Real, sigma::Real;
                             upper_limit::Bool=false)
        positive(λ, "wavelength")
        positive(sigma, "flux uncertainty")
        isfinite(value) && (!upper_limit || value > 0) ||
            throw(DomainError(value, "flux must be finite and an upper limit must be positive"))
        λ, value, sigma = promote(float(λ), float(value), float(sigma))
        return new{typeof(λ),typeof(geometry)}(λ, geometry, value, sigma, upper_limit)
    end
end

function fit_bounds(bounds, label)
    lo, hi = bounds
    positive(lo, "lower $label bound")
    positive(hi, "upper $label bound")
    lo < hi || throw(ArgumentError("$label bounds must be in ascending order"))
    return float(lo), float(hi)
end

function bounded_minimum(f, lo, hi)
    result = Optim.optimize(f, lo, hi, Optim.Brent(); abs_tol=1e-9, rel_tol=1e-9)
    Optim.converged(result) || error("thermal fit did not converge")
    x, fx = Optim.minimizer(result), Optim.minimum(result)
    left, right = f(lo), f(hi)
    left <= fx && left <= right && return lo, left
    right <= fx && return hi, right
    return x, fx
end

function thermal_residual(observation, prediction, limits)
    observation.upper_limit || return (prediction - observation.value) / observation.sigma
    limits === :zero && return prediction / observation.sigma
    return max(0, prediction - observation.value) / observation.sigma
end

"""
    fit_thermal(model, observations; H, diameter_bounds, eta_bounds=nothing,
                upper_limits=:ignore, unit=:Jy, D0=1330, kwargs...)

Fit diameter in km by weighted least squares, with geometric albedo derived from
the fixed visual absolute magnitude `H`. Supply `eta_bounds=(lo, hi)` to also fit
η. Bounds must be positive and cover the expected solution. Return the fitted
model, diameter, albedo, η (when defined), χ², degrees of freedom, and boundary flags.

Upper limits can be ignored (`:ignore`), enter as zero ± σ (`:zero`), or contribute
a one-sided quadratic penalty above the limit (`:hinge`). Supply at least one
positive detection and two distinct detected wavelengths for a floating-η fit.
Additional keywords are forwarded to [`flux`](@ref). Uncertainties on observations
are fit weights. Use [`thermal_posterior`](@ref) for credible intervals and uncertainty on `H`.
"""
function fit_thermal(model::AbstractThermalModel, observations;
                     H, diameter_bounds, eta_bounds=nothing, upper_limits=:ignore,
                     unit=:Jy, D0=1330, kwargs...)
    upper_limits in (:ignore, :hinge, :zero) ||
        throw(ArgumentError("upper_limits must be :ignore, :hinge or :zero"))
    isfinite(H) || throw(DomainError(H, "H must be finite"))
    positive(D0, "diameter scale")
    obs = FluxObservation[point for point in observations if upper_limits !== :ignore || !point.upper_limit]
    any(point -> !point.upper_limit && point.value > 0, obs) ||
        throw(ArgumentError("at least one positive flux detection is required"))
    log_dlo, log_dhi = log.(fit_bounds(diameter_bounds, "diameter"))
    if model isa Union{SphericalThermalModel,EllipsoidNEATM}
        # Search only the part of the interval with physical Bond albedo. The built-in
        # and documented custom phase laws assume Bond albedo increases with pV.
        bond(logD) = model_bond_albedo(diam2p(exp(logD), H, D0), kwargs)
        llo, lhi = log_dlo, log_dhi
        bond(lhi) < 1 || throw(ArgumentError("diameter bounds leave no solution with Bond albedo below 1"))
        if bond(llo) >= 1
            for _ in 1:48
                middle = (llo + lhi) / 2
                if bond(middle) >= 1
                    llo = middle
                else
                    lhi = middle
                end
            end
            log_dlo = lhi
        end
    end

    function objective(candidate, logD)
        D = exp(logD)
        pv = diam2p(D, H, D0)
        return sum(obs) do point
            prediction = flux(candidate, point.λ, D, pv, point.geometry; unit, kwargs...)
            thermal_residual(point, prediction, upper_limits)^2
        end
    end
    profile(candidate) = bounded_minimum(logD -> objective(candidate, logD), log_dlo, log_dhi)

    fitted = model
    eta_at_bound = false
    if eta_bounds !== nothing
        length(unique(point.λ for point in obs if !point.upper_limit)) >= 2 ||
            throw(ArgumentError("fitting η requires detections at two or more distinct wavelengths"))
        elo, ehi = fit_bounds(eta_bounds, "eta")
        η, _ = bounded_minimum(x -> last(profile(with_beaming(model, x))), elo, ehi)
        fitted = with_beaming(model, η)
        eta_at_bound = η == elo || η == ehi
    end
    logD, chi2 = profile(fitted)
    D = exp(logD)
    return (; model=fitted, diameter=D, albedo=diam2p(D, H, D0),
            eta=applicable(beaming_parameter, fitted) ? beaming_parameter(fitted) : nothing,
            chi2, dof=length(obs) - (eta_bounds === nothing ? 1 : 2),
            diameter_at_bound=logD == log_dlo || logD == log_dhi, eta_at_bound)
end
