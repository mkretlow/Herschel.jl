function midpoint_grid(bounds, points, label)
    points >= 2 || throw(ArgumentError("$label requires at least two grid points"))
    lo, hi = fit_bounds(bounds, label)
    step = (hi - lo) / points
    return collect(range(lo + step / 2; step, length=points))
end

function magnitude_grid(H, H_sigma, points)
    iszero(H_sigma) && return [float(H)], [1.0]
    points >= 2 || throw(ArgumentError("uncertain H requires at least two quadrature points"))
    # Golub–Welsch quadrature for a standard normal probability measure.
    nodes = eigen(SymTridiagonal(zeros(points), sqrt.(1.0:(points - 1))))
    return H .+ H_sigma .* nodes.values, abs2.(nodes.vectors[1, :])
end

function checked_logprior(f, value, label)
    lp = f(value)
    lp isa Real && (isfinite(lp) || lp == -Inf) ||
        throw(ArgumentError("$label log-prior must return a finite real number or -Inf"))
    return lp
end

# log Φ(z) stays finite for large negative z, where Φ(z) itself can underflow.
function log_normal_cdf(z)
    scaled = z / sqrt(2)
    z < 0 && return log(erfcx(-scaled)) - scaled^2 - log(2)
    return log1p(-erfc(scaled) / 2)
end

function photometry_loglikelihood(point, predicted, upper_limits)
    if point.upper_limit
        upper_limits === :zero && return -0.5 * (predicted / point.sigma)^2
        return log_normal_cdf((point.value - predicted) / point.sigma)
    end
    return -0.5 * ((point.value - predicted) / point.sigma)^2
end

function weighted_quantile(values, cdf, probability)
    # Interpolate between the midpoints of the probability masses at adjacent nodes.
    upper = searchsortedfirst(cdf, probability)
    upper <= 1 && return first(values)
    upper > length(values) && return last(values)
    lower = upper - 1
    fraction = (probability - cdf[lower]) / (cdf[upper] - cdf[lower])
    return values[lower] + fraction * (values[upper] - values[lower])
end

function marginal_summary(values, weights, probability)
    indices = findall(>(0), weights)
    sort!(indices; by=i -> values[i])
    v, w = values[indices], weights[indices]
    w ./= sum(w)
    μ = sum(v .* w)
    sd = sqrt(sum(w .* abs2.(v .- μ)))
    cdf = cumsum(w) .- w ./ 2
    tail = (1 - probability) / 2
    return (; mean=μ, sd, median=weighted_quantile(v, cdf, 0.5),
            lower=weighted_quantile(v, cdf, tail),
            upper=weighted_quantile(v, cdf, 1 - tail))
end

function boundary_mass(weights)
    cells = max(1, cld(length(weights), 20))
    return (; lower=sum(@view weights[1:cells]), upper=sum(@view weights[end-cells+1:end]))
end

"""
    thermal_posterior(model, observations; H, diameter_bounds, H_sigma=0,
                      eta_bounds=nothing, probability=0.6827, upper_limits=:censored,
                      diameter_points=161, eta_points=81, H_points=11,
                      logprior_diameter=D -> 0.0, logprior_eta=η -> 0.0,
                      unit=:Jy, D0=1330, kwargs...)
    thermal_posterior(models::AbstractVector, observations; kwargs...)

Compute a joint posterior over diameter in km, beaming parameter η and visual
absolute magnitude H. Diameter and floating η have uniform priors in linear
units within the supplied bounds. Supply log-prior functions to change their
relative density within those bounds. If `eta_bounds` is omitted, use the
model's fixed η. `H_sigma>0` gives H an independent Gaussian prior centered
on `H`, with the given 1σ uncertainty in magnitudes. Albedo follows from D and H.
For spherical models the posterior assigns zero mass where Bond albedo reaches
or exceeds one.

Detections have independent Gaussian measurement errors. By default, an
upper limit contributes the probability of measuring flux below its reported
threshold. Use `:ignore` to omit limits or `:zero` to treat them as zero ± σ
measurements. Forward-model keywords are the same as for [`flux`](@ref).

Return normalized joint `weights` indexed by `(diameter, eta, H)`, the
corresponding grids, a derived `albedo_grid` indexed by `(diameter, H)`,
and marginal `summary` entries with mean, standard deviation, median and
equal-tailed `lower` and `upper` credible limits. The `edge_mass` reports
the probability in the outer 5% of grid cells at either search bound.
`effective_points` reports the inverse sum of squared marginal masses for
each varying search dimension. A value near one signals an unresolved peak.
Check stability by refining the grid and, where appropriate, widening the bounds.

Pass a vector with one model per observation when the models differ between
observations, as for [`fit_thermal`](@ref). All models share the diameter and η.
"""
function thermal_posterior(model::AbstractThermalModel, observations; kwargs...)
    observations = collect(observations)
    return thermal_posterior_models(fill(model, length(observations)), observations; kwargs...)
end

function thermal_posterior(models::AbstractVector{<:AbstractThermalModel}, observations; kwargs...)
    observations = collect(observations)
    check_models(models, observations)
    return thermal_posterior_models(collect(models), observations; kwargs...)
end

function thermal_posterior_models(models, observations;
                                  H, diameter_bounds, H_sigma=0, eta_bounds=nothing,
                                  probability=0.6827, upper_limits=:censored,
                                  diameter_points::Integer=161, eta_points::Integer=81,
                                  H_points::Integer=11, logprior_diameter=D -> 0.0,
                                  logprior_eta=η -> 0.0, unit=:Jy, D0=1330, kwargs...)
    upper_limits in (:censored, :ignore, :zero) ||
        throw(ArgumentError("upper_limits must be :censored, :ignore or :zero"))
    isfinite(H) || throw(DomainError(H, "H must be finite"))
    isfinite(H_sigma) && H_sigma >= 0 ||
        throw(DomainError(H_sigma, "H_sigma must be finite and nonnegative"))
    0 < probability < 1 || throw(DomainError(probability, "probability must be in (0, 1)"))
    positive(D0, "diameter scale")
    keep = [upper_limits !== :ignore || !point.upper_limit for point in observations]
    obs = [point::FluxObservation for (point, k) in zip(observations, keep) if k]
    models = models[keep]
    isempty(obs) && throw(ArgumentError("at least one usable flux observation is required"))

    diameter_grid = midpoint_grid(diameter_bounds, diameter_points, "diameter")
    H_grid, H_weights = magnitude_grid(H, H_sigma, H_points)
    reference = first(models)
    fixed_eta = applicable(beaming_parameter, reference) ? beaming_parameter(reference) : nothing
    eta_grid = isnothing(eta_bounds) ? [fixed_eta] : midpoint_grid(eta_bounds, eta_points, "eta")
    model_sets = isnothing(eta_bounds) ? [models] : [[with_beaming(m, η) for m in models] for η in eta_grid]
    bond_bounded = all(bounded_by_bond_albedo, models)
    dprior = [checked_logprior(logprior_diameter, D, "diameter") for D in diameter_grid]
    eprior = isnothing(eta_bounds) ? [0.0] : [checked_logprior(logprior_eta, η, "eta") for η in eta_grid]
    albedo_grid = [diam2p(D, magnitude, D0) for D in diameter_grid, magnitude in H_grid]
    weights = fill(-Inf, length(diameter_grid), length(eta_grid), length(H_grid))

    for k in eachindex(H_grid), i in eachindex(diameter_grid)
        D, pv = diameter_grid[i], albedo_grid[i, k]
        prior = dprior[i] + log(H_weights[k])
        prior == -Inf && continue
        bond_bounded && model_bond_albedo(pv, kwargs) >= 1 && continue
        for j in eachindex(model_sets)
            eprior[j] == -Inf && continue
            likelihood = sum(zip(model_sets[j], obs)) do (candidate, point)
                prediction = flux(candidate, point.λ, D, pv, point.geometry; unit, kwargs...)
                isfinite(prediction) || throw(DomainError(prediction, "model must predict finite flux"))
                photometry_loglikelihood(point, prediction, upper_limits)
            end
            weights[i, j, k] = likelihood + prior + eprior[j]
        end
    end

    peak = maximum(weights)
    isfinite(peak) || throw(ArgumentError("no finite posterior mass on the grid. Check the bounds, priors and measurements."))
    weights .= exp.(weights .- peak)
    weights ./= sum(weights)
    dweights = vec(sum(weights; dims=(2, 3)))
    eweights = vec(sum(weights; dims=(1, 3)))
    hweights = vec(sum(weights; dims=(1, 2)))
    aweights = vec(sum(weights; dims=2))
    summary = (; diameter=marginal_summary(diameter_grid, dweights, probability),
               albedo=marginal_summary(vec(albedo_grid), aweights, probability),
               eta=isnothing(first(eta_grid)) ? nothing : marginal_summary(eta_grid, eweights, probability),
               H=marginal_summary(H_grid, hweights, probability))
    edge_mass = (; diameter=boundary_mass(dweights),
                 eta=isnothing(eta_bounds) ? nothing : boundary_mass(eweights))
    effective_points = (; diameter=inv(sum(abs2, dweights)),
                        eta=isnothing(eta_bounds) ? nothing : inv(sum(abs2, eweights)))
    return (; diameter_grid, eta_grid, H_grid, albedo_grid, weights, probability,
            summary, edge_mass, effective_points)
end

"""
    posterior_samples(posterior; n=1000, rng=default_rng())

Draw `n` joint samples from a [`thermal_posterior`](@ref) result. Each sample
contains `diameter`, `albedo`, `eta` and `H`. Draws select discrete quadrature
nodes and preserve the dependence between parameters.
"""
function posterior_samples(posterior; n::Integer=1000, rng=default_rng())
    n >= 0 || throw(ArgumentError("sample count must be nonnegative"))
    cdf = cumsum(vec(posterior.weights))
    cdf ./= last(cdf)
    indices = CartesianIndices(posterior.weights)
    return map(1:n) do _
        index = searchsortedlast(cdf, rand(rng)) + 1
        i, j, k = Tuple(indices[index])
        (; diameter=posterior.diameter_grid[i], albedo=posterior.albedo_grid[i, k],
           eta=posterior.eta_grid[j], H=posterior.H_grid[k])
    end
end
