using Herschel, Test
using Random: Xoshiro

@testset "Radiometry" begin
    @test B(10, 300) ≈ 9.92403333007069
    @test B(160, 0) == 0
    @test w2jy(jy2w(0.123, 70), 70) ≈ 0.123
    @test diam2H(H2diam(4.2, 0.1), 0.1) ≈ 4.2
    @test diam2p(H2diam(4.2, 0.1), 4.2) ≈ 0.1
    @test hypot(d1d2(743, 2.1)...) ≈ 743
    @test pv2A(0.12) ≈ 0.12 * (0.29 + 0.684 * 0.15)
    @test brucker_phase_integral(0.2) ≈ 0.5462
    @test Tss(4, 0.1) ≈ Tss(1, 0.1) / 2
    @test_throws DomainError Geometry(1, 1, 181)
    @test_throws DomainError Tss(1, 1.1)
end

@testset "STM and NEATM geometry" begin
    stm, neatm = STM(), NEATM(; η=0.756)
    g0 = Geometry(1, 0.6)
    g1 = Geometry(1, 0.6, 20)
    wavelengths = [4.8, 10, 20]
    opposition = flux(neatm, wavelengths, 5, 0.18, g0)
    @test flux(stm, wavelengths, 5, 0.18, g0) ≈ opposition
    @test flux(stm, wavelengths, 5, 0.18, g1) ./ opposition ≈ fill(10^-0.08, 3)
    @test flux(neatm, 10, 5, 0.18, Geometry(1, 0.6, 180)) == 0
    @test flux(neatm, wavelengths, 10, 0.18, g0) ≈ 4opposition
    @test flux(neatm, wavelengths, 5, 0.18, Geometry(1, 1.2)) ≈ opposition / 4
    @test flux_stm(5, 0.18, 1, 0.6, 0; wavelengths) ≈ hcat(wavelengths, opposition)
    @test flux_neatm(10, 5, 0.18, 1, 0.6, 0, 0.756) ≈ opposition[2]
    @test flux(neatm, 10, 5, 0.18, g0; spectral_emissivity=λ -> 0.45) ≈ opposition[2] / 2

    # Harris (1998), Table II, using the specified Tss = 425.3 K.
    for (α, published) in ((20, (0.940, 0.943, 0.948)), (90, (0.249, 0.314, 0.364)),
                          (120, (0.061, 0.105, 0.142)))
        for (λ, expected) in zip(wavelengths, published)
            ratio = disk_radiance(neatm, λ, 425.3, α) / disk_radiance(neatm, λ, 425.3, 0)
            @test isapprox(ratio, expected; atol=0.0006)
        end
    end

    for line in Iterators.drop(eachline(joinpath(@__DIR__, "data", "mueller_neatm.csv")), 1)
        H, G, α, r, Δ, λ, η, pv, expected = parse.(Float64, split(line, ','))
        value = flux(NEATM(; η), λ, H2diam(H, pv, 1329), pv, Geometry(r, Δ, α);
                     G, solar_constant=1367, unit=:SI)
        @test isapprox(value, expected; rtol=3e-3)
    end
end

struct IsothermalDayside <: SphericalThermalModel end
Herschel.beaming_parameter(::IsothermalDayside) = 1.0
Herschel.surface_temperature(::IsothermalDayside, T₀, μ) = T₀

@testset "Extensions and fitting" begin
    @test disk_radiance(IsothermalDayside(), 50, 90, 0) ≈ π * B(50, 90)
    @test disk_radiance(IsothermalDayside(), 50, 90, 90) ≈ π * B(50, 90) / 2
    model = NEATM(; η=1.15)
    g = Geometry(36, 35.8, 1.5)
    D, H = 460.0, 4.9
    wavelengths = [70, 100, 160]
    photometry = flux(model, wavelengths, D, diam2p(D, H), g; unit=:mJy,
                      phase_integral=brucker_phase_integral)
    obs = [FluxObservation(λ, g, f, 0.5) for (λ, f) in zip(wavelengths, photometry)]
    fixed = fit_thermal(model, obs; H, unit=:mJy, diameter_bounds=(1, 1200),
                        phase_integral=brucker_phase_integral)
    @test fixed.diameter ≈ D rtol=2e-7
    @test fixed.dof == 2
    floating = fit_thermal(NEATM(), obs; H, unit=:mJy, diameter_bounds=(1, 1200),
                           eta_bounds=(0.5, 2.5), phase_integral=brucker_phase_integral)
    @test floating.diameter ≈ D rtol=2e-7
    @test floating.eta ≈ 1.15 rtol=2e-7
    @test floating.chi2 < 1e-10
    @test !floating.diameter_at_bound && !floating.eta_at_bound
    @test floating.dof == 1
    @test_throws ArgumentError fit_thermal(model, [first(obs)]; H, diameter_bounds=(100, 1200),
                                          eta_bounds=(0.5, 2.5), unit=:mJy)
    at_bound = fit_thermal(model, obs; H, unit=:mJy, diameter_bounds=(300, 400),
                           phase_integral=brucker_phase_integral)
    @test at_bound.diameter_at_bound && at_bound.diameter ≈ 400
    with_limit = [obs; FluxObservation(160, g, 0.4, 0.2; upper_limit=true)]
    fit_limited = limit -> fit_thermal(model, with_limit; H, unit=:mJy,
                                      diameter_bounds=(100, 1200), upper_limits=limit,
                                      phase_integral=brucker_phase_integral)
    @test fit_limited(:ignore).diameter ≈ D rtol=2e-7
    repeated = fit_thermal(fill(model, length(obs)), obs; H, unit=:mJy, diameter_bounds=(1, 1200),
                           phase_integral=brucker_phase_integral)
    @test repeated.diameter == fixed.diameter && repeated.chi2 == fixed.chi2 && repeated.model == fill(model, 3)
    one = thermal_posterior(model, obs; H, unit=:mJy, diameter_bounds=(400, 520), diameter_points=31,
                            phase_integral=brucker_phase_integral)
    many = thermal_posterior(fill(model, length(obs)), obs; H, unit=:mJy, diameter_bounds=(400, 520),
                             diameter_points=31, phase_integral=brucker_phase_integral)
    @test many.weights == one.weights
    @test fit_limited(:zero).diameter < fit_limited(:hinge).diameter < D
end

@testset "Catalogs with a local cache" begin
    mktempdir() do dir
        @test_throws ArgumentError tno_fluxes(; source=:lesia, cache_dir=dir, offline=true)
        lesia = joinpath(dir, "input-lesia.csv")
        open(lesia, "w") do io
            println(io, join(Herschel.LESIA_COLUMNS, ','))
            for fields in (
                ("row1", "o1", "Example", "123#Example", "Herschel", "PACS", 2455000, 2455002,
                 4282749400000, 4282749400000, 1.2, 1.4, 1495978707, 1495978707, 2991957414,
                 2991957414, 5.3, 0.3, -0.2, 1, "example bibcode", ""),
                ("row2", "o2", "Example", "123#Example", "Herschel", "SPIRE", 2455000, 2455002,
                 599584916000, 599584916000, 1.3, 1.3, 1495978707, 1495978707, 2991957414,
                 2991957414, 1.2, "", "", 0, "example bibcode", ""),
            )
                println(io, join(fields, ','))
            end
        end
        file = download_tno_fluxes(:lesia; input=lesia, cache_dir=dir)
        @test file == download_tno_fluxes(:lesia; cache_dir=dir)
        bad_source = joinpath(dir, "bad.csv")
        write(bad_source, "unexpected,header\n1,2\n")
        @test_throws ErrorException download_tno_fluxes(:lesia; input=bad_source, cache_dir=dir)
        rows = tno_fluxes(123; source=:lesia, cache_dir=dir, offline=true)
        @test length(rows) == 2
        @test rows[1].wavelength ≈ 70
        @test rows[1].geometry.r ≈ 20
        @test rows[1].geometry.Δ ≈ 10
        @test rows[1].jd == 2455001
        @test rows[1].color_corrected && !rows[1].upper_limit
        @test rows[1].sigma_minus_mjy ≈ 0.2
        @test rows[2].wavelength ≈ 500
        @test rows[2].upper_limit && rows[2].limit_sigma == 1
        @test ismissing(rows[2].sigma_plus_mjy)
        @test only(tno_fluxes("example"; source=:all, instrument="spire",
                              cache_dir=dir, offline=true)).id == "row2"

        sbnaf = joinpath(dir, "input-sbnaf.csv")
        open(sbnaf, "w") do io
            println(io, join(Herschel.SBNAF_COLUMNS, ','))
            for (target, ref) in (("Example", "V14"), ("Other", "M12"))
                println(io, join((2000123, target, "123#Example", "HSO", "PACS", 1342000000,
                                  2455000, "blue", 70, 23.5, 23.9, -1.5, 4.5, 0.2, 1.005,
                                  4.4, 0.4, ref, "", "\"color-corrected, upper-limit\""), ','))
            end
        end
        download_tno_fluxes(:sbnaf; input=sbnaf, cache_dir=dir)
        row = only(tno_fluxes(; source=:sbnaf, cache_dir=dir, offline=true))
        @test ismissing(row.flux_mjy)
        @test row.raw.calibrated_inband_flux_Jy == "4.5"
        @test row.upper_limit && row.geometry.α == 1.5

        xv = joinpath(dir, "input-xv.html")
        write(xv, """
            <html><div id="annex"><table><thead><tr><th>OBSID</th></tr></thead><tbody>
            <tr><td>(123) Example</td><td>SDO</td><td>1342000000/...001</td><td>5</td><td>2455000</td><td>40</td>
            <td>41</td><td>1.3</td><td>4.51 &#177; 1.01</td><td>&lt;1.31</td><td>&#8211;</td></tr>
            <tr><td></td><td></td><td>B</td><td>5</td><td>2455002</td><td>40</td>
            <td>41.2</td><td>1.5</td><td></td></tr>
            </tbody></table></div></html>
            """)
        download_tno_fluxes(:part_xv; input=xv, cache_dir=dir)
        part_xv = tno_fluxes("123"; source=:part_xv, cache_dir=dir, offline=true)
        @test length(part_xv) == 3
        @test part_xv[1].sigma_plus_mjy == 1.01
        @test part_xv[1].geometry.Δ ≈ 41.1
        @test part_xv[2].upper_limit && part_xv[2].limit_sigma == 2
        @test part_xv[2].sigma_plus_mjy == 1.31 / 2
        @test ismissing(part_xv[3].flux_mjy)
        @test length(tno_fluxes("123"; cache_dir=dir, offline=true)) == 6

        write(xv, replace(read(xv, String),
                          "<div id=\"annex\">" => "<figure id=\"S2.T1\">", "</div>" => "</figure>",
                          "(123) Example" => "(123) Example<sup>**</sup>",
                          "&#177;" => "<math><mo>&#177;</mo><annotation>TeX</annotation></math>"))
        download_tno_fluxes(:part_xv; input=xv, cache_dir=dir)
        @test tno_fluxes("Example"; source=:part_xv, cache_dir=dir, offline=true)[1].sigma_plus_mjy == 1.01
    end
end

struct LinearFluxModel <: AbstractThermalModel end
Herschel.flux(::LinearFluxModel, λ::Real, D, pv, g::Geometry; unit=:Jy) = D

@testset "Joint thermal posterior" begin
    g = Geometry(1, 1)
    obs = [FluxObservation(70, g, 12, 2)]
    posterior = thermal_posterior(LinearFluxModel(), obs; H=15, H_sigma=0.4,
                                  diameter_bounds=(2, 22), diameter_points=301)
    @test sum(posterior.weights) ≈ 1
    @test size(posterior.weights) == (301, 1, 11)
    @test posterior.summary.diameter.mean ≈ 12
    @test posterior.summary.diameter.sd ≈ 2 atol=1e-4
    @test posterior.summary.diameter.lower ≈ 10 atol=0.01
    @test posterior.summary.diameter.upper ≈ 14 atol=0.01
    @test posterior.summary.H.mean ≈ 15
    @test posterior.summary.H.sd ≈ 0.4
    @test posterior.summary.eta === nothing
    @test posterior.effective_points.diameter > 20
    @test posterior.edge_mass.diameter.upper < 1e-4

    draws = posterior_samples(posterior; n=100, rng=Xoshiro(42))
    @test draws == posterior_samples(posterior; n=100, rng=Xoshiro(42))
    @test all(draw -> draw.albedo == diam2p(draw.diameter, draw.H), draws)
    @test isempty(posterior_samples(posterior; n=0))

    limit = FluxObservation(160, g, 8, 2; upper_limit=true)
    combined = thermal_posterior(LinearFluxModel(), [obs; limit]; H=15, diameter_bounds=(2, 22))
    @test combined.summary.diameter.median < posterior.summary.diameter.median
    limits_only = thermal_posterior(LinearFluxModel(), [limit]; H=15, diameter_bounds=(2, 22))
    @test limits_only.summary.diameter.upper < 10
    @test_throws ArgumentError thermal_posterior(LinearFluxModel(), [limit]; H=15,
                                                diameter_bounds=(2, 22), upper_limits=:ignore)
    restricted = thermal_posterior(LinearFluxModel(), obs; H=15, diameter_bounds=(2, 22),
                                   logprior_diameter=D -> D < 10 ? -Inf : 0.0)
    @test restricted.summary.diameter.lower > 10
    @test_throws ArgumentError thermal_posterior(LinearFluxModel(), obs; H=15,
                                                diameter_bounds=(2, 22), logprior_diameter=D -> -Inf)
    @test Herschel.log_normal_cdf(0) ≈ -log(2)
    @test isfinite(Herschel.log_normal_cdf(-45)) && Herschel.log_normal_cdf(-45) < -1000

    geometry = Geometry(36, 35.8, 1.5)
    model = NEATM(; η=1.15)
    D, H = 460.0, 4.9
    λ = [70.0, 100.0, 160.0]
    f = flux(model, λ, D, diam2p(D, H), geometry; unit=:mJy)
    measurements = [FluxObservation(wave, geometry, value, 0.3) for (wave, value) in zip(λ, f)]
    floating = thermal_posterior(NEATM(), measurements; H, unit=:mJy, diameter_bounds=(50, 650),
                                 eta_bounds=(0.6, 1.8), diameter_points=151, eta_points=81)
    @test floating.summary.diameter.lower < D < floating.summary.diameter.upper
    @test floating.summary.eta.lower < 1.15 < floating.summary.eta.upper
    @test all(iszero, floating.weights[floating.albedo_grid[:, 1] .>= 1 / pv2A(1), :, :])
    fixed = thermal_posterior(model, measurements; H, unit=:mJy, diameter_bounds=(350, 550))
    @test fixed.summary.eta.lower == fixed.summary.eta.upper == 1.15
    @test fixed.edge_mass.eta === nothing
end

# Independent check: midpoint rule over the ellipsoid surface (θ, φ) with explicit normals.
function brute_ellipsoid(axes, sun, observer, λ, T₀; n=400)
    a, b, c = axes ./ cbrt(prod(axes))
    unit(v) = v ./ sqrt(sum(abs2, v))
    s, o = unit(sun), unit(observer)
    dθ, dφ = π / n, π / n
    total = 0.0
    for i in 1:n, j in 1:2n
        θ, φ = (i - 0.5) * dθ, (j - 0.5) * dφ
        # ∂r/∂θ × ∂r/∂φ = sinθ (bc sinθ cosφ, ac sinθ sinφ, ab cosθ)
        N = sin(θ) .* (b * c * sin(θ) * cos(φ), a * c * sin(θ) * sin(φ), a * b * cos(θ))
        dA = sqrt(sum(abs2, N))
        μ, e = sum(N .* s) / dA, sum(N .* o) / dA
        μ > 0 && e > 0 && (total += B(λ, T₀ * μ^0.25) * e * dA * dθ * dφ)
    end
    return total
end

@testset "Triaxial ellipsoid NEATM" begin
    dir(lon, lat) = (cosd(lat) * cosd(lon), cosd(lat) * sind(lon), sind(lat))
    for (axes, sun, observer) in (((2, 1.3, 1), (0, 0), (0, 0)), ((2, 1.3, 1), (30, 10), (75, -20)),
                                  ((1.8, 1.2, 0.7), (200, 60), (120, 10)), ((3, 1, 1), (0, 0), (135, 0)))
        model = EllipsoidNEATM(axes, sun, observer)
        for λ in (10, 100)
            @test disk_radiance(model, λ, 300) ≈ brute_ellipsoid(axes, dir(sun...), dir(observer...), λ, 300) rtol=1e-3
        end
    end

    # Sphere limit, any orientation and both diameter conventions.
    g = Geometry(1.1, 0.3, 41)
    for diameter in (:volume, :area)
        @test phase_angle(EllipsoidNEATM((2, 2, 2), (10, 20), [cosd(41), sind(41), 0])) ≈
              acosd(cosd(20) * cosd(31))
        sphere = EllipsoidNEATM((2, 2, 2), (-10, 0), (31, 0); η=1.3, diameter)
        @test flux(sphere, [5, 10, 20], 2, 0.2, g) ≈ flux(NEATM(; η=1.3), [5, 10, 20], 2, 0.2, g)
    end

    # Relabelling the axes and rotating the directions accordingly leaves the flux unchanged.
    g = Geometry(2.5, 1.6, phase_angle(EllipsoidNEATM((2, 1.3, 1), (30, 10), (75, -20))))
    f = flux(EllipsoidNEATM((2, 1.3, 1), (30, 10), (75, -20)), 12, 3, 0.15, g)
    @test flux(EllipsoidNEATM((1.3, 2, 1), (120, 10), (165, -20)), 12, 3, 0.15, g) ≈ f rtol=1e-7

    # Projected area and the diameter conventions.
    pole_on = EllipsoidNEATM((2, 1, 1), (0, 90), (0, 90); diameter=:area)
    @test projected_area(pole_on, 100) ≈ π * 50^2
    @test projected_area(EllipsoidNEATM((2, 1, 1), (0, 90), (0, 90)), 100) ≈ π * 50^2 * cbrt(2)
    end_on = EllipsoidNEATM((2, 1, 1), (0, 0), (0, 0))
    broadside = EllipsoidNEATM((2, 1, 1), (90, 0), (90, 0))
    g0 = Geometry(3, 2)
    @test flux(broadside, 20, 10, 0.1, g0) > 1.5flux(end_on, 20, 10, 0.1, g0)

    @test flux(EllipsoidNEATM((2, 1, 1), (0, 0), (180, 0)), 10, 1, 0.1, Geometry(1, 1, 180)) == 0
    @test_throws ArgumentError flux(broadside, 20, 10, 0.1, Geometry(3, 2, 5))
    @test_throws DomainError EllipsoidNEATM((2, 1, 0), (0, 0), (0, 0))
    @test_throws ArgumentError EllipsoidNEATM((2, 1, 1), (0, 0), (0, 0); diameter=:mean)

    # Exact identities of the generic integral ∫ f(μ) cos(e) dA, with a·b·c = 1.
    unitvol(axes) = axes ./ cbrt(prod(axes))
    silhouette(axes, o) = π * sqrt(sum(abs2, Herschel.body_direction(o, "o") ./ unitvol(axes)))
    for (axes, sun, observer) in (((2, 1.3, 1), (30, 10), (30, 10)), ((3, 1, 0.5), (17, -40), (17, -40)),
                                  ((2, 1.3, 1), (30, 10), (75, -20)), ((3, 1, 0.5), (0, 80), (170, -30)))
        model = EllipsoidNEATM(axes, sun, observer)
        # Isothermal: the illuminated part of the silhouette. In u-space it is a lune of
        # the unit sphere, so it scales with (1 + cos α′)/2 for the effective angle α′.
        Ã(v) = Herschel.body_direction(v, "v") ./ unitvol(axes)
        α′ = Herschel.angle3(Ã(sun), Ã(observer))
        @test Herschel.ellipsoid_integral(μ -> 1.0, model) ≈ silhouette(axes, observer) * (1 + cosd(α′)) / 2 rtol=1e-9
    end
    # Sun and observer together: cos e = μ, so weighting by 1/μ gives half the surface area.
    prolate_area(a, b) = (e = sqrt(1 - b^2 / a^2); 2π * b^2 * (1 + a / (b * e) * asin(e)))
    oblate_area(a, c) = (e = sqrt(1 - c^2 / a^2); 2π * a^2 * (1 + (1 - e^2) / e * atanh(e)))
    for direction in ((0, 0), (35, 25), (90, 70), (0, 90))
        a, b = unitvol((3, 1, 1))[1:2]
        @test Herschel.ellipsoid_integral(μ -> 1 / μ, EllipsoidNEATM((3, 1, 1), direction, direction)) ≈
              prolate_area(a, b) / 2 rtol=1e-7
        a, c = unitvol((2, 2, 0.7))[[1, 3]]
        @test Herschel.ellipsoid_integral(μ -> 1 / μ, EllipsoidNEATM((2, 2, 0.7), direction, direction)) ≈
              oblate_area(a, c) / 2 rtol=1e-7
    end
    # Flat-disk limit of Brown (1985): a face-on disk of the same projected area as a
    # sphere is isothermal at the subsolar temperature.
    disk = EllipsoidNEATM((1e-4, 1, 1), (0, 0), (0, 0); diameter=:area)
    g0 = Geometry(2.5, 1.5)
    @test flux(disk, 10, 100, 0.1, g0) / flux(NEATM(), 10, 100, 0.1, g0) ≈
          π * B(10, Tss(2.5, pv2A(0.1), 1.2)) / disk_radiance(NEATM(), 10, Tss(2.5, pv2A(0.1), 1.2), 0) rtol=1e-3

    # Brown (1985), Figs. 2, 6 and 7, digitized (test/data/README.md): zero-phase flux of an
    # ellipsoid relative to a sphere of equal projected area, a rotational light curve, and
    # light curves at phase angles 0–120° in Brown's arbitrary flux units.
    rows = [split(line, ',') for line in Iterators.drop(eachline(joinpath(@__DIR__, "data", "brown1985_digitized.csv")), 1)]
    number(s) = parse(Float64, s)
    function brown_ratio(T, λ, cb, ab)
        b = 1 / cb; a = ab * b
        ellipsoid = disk_radiance(EllipsoidNEATM((a, b, 1), (0, 0), (0, 0)), λ, T) / (π * cbrt(a * b) / a)
        return ellipsoid / (disk_radiance(NEATM(), λ, T, 0) / π)
    end
    fig2 = [number(r[8]) - brown_ratio(number.(r[2:5])...) for r in rows if r[1] == "2"]
    @test length(fig2) == 150 && maximum(abs, fig2) < 0.025
    curve(λ, φ) = disk_radiance(EllipsoidNEATM((0.5, 1, 1), (-φ, 0), (-φ, 0)), λ, 249)
    fig6 = [number(r[8]) - curve(number(r[3]), number(r[7])) / curve(number(r[3]), 0) for r in rows if r[1] == "6"]
    @test length(fig6) == 30 && maximum(abs, fig6) < 0.01
    fig7 = [r for r in rows if r[1] == "7"]
    model7 = [disk_radiance(EllipsoidNEATM((1, 1.5, 1), (number(r[6]) - number(r[7]), 0), (-number(r[7]), 0)), 10, 249)
              for r in fig7]
    data7 = [number(r[8]) for r in fig7]
    scale = sum(model7 .* data7) / sum(abs2, model7)
    @test length(fig7) == 182 && maximum(abs, data7 .- scale .* model7) < 1

    # One model per observation: three epochs with different rotational phases.
    D, H, η = 300.0, 6.0, 1.15
    pv = diam2p(D, H)
    epochs = [((20.0, 10.0), (21.5, 10.0)), ((110.0, 10.0), (111.5, 10.0)), ((65.0, 10.0), (66.5, 10.0))]
    models = [EllipsoidNEATM((2, 1.2, 1), sun, observer; η) for (sun, observer) in epochs]
    geometries = [Geometry(20, 19.5, phase_angle(m)) for m in models]
    obs, per_obs = FluxObservation[], EllipsoidNEATM[]
    for (m, g) in zip(models, geometries), λ in (24, 70, 160)
        push!(obs, FluxObservation(λ, g, flux(m, λ, D, pv, g; unit=:mJy), 0.05))
        push!(per_obs, m)
    end
    start = [with_beaming(m, 1.6) for m in per_obs]
    multi = fit_thermal(start, obs; H, unit=:mJy, diameter_bounds=(50, 900), eta_bounds=(0.5, 2.5))
    @test multi.diameter ≈ D rtol=1e-6
    @test multi.eta ≈ η rtol=1e-6
    @test multi.model isa Vector && length(multi.model) == length(obs)
    @test multi.model[4].sun == per_obs[4].sun
    @test beaming_parameter(multi.model[4]) ≈ η rtol=1e-6
    # A single orientation for all epochs cannot reproduce the light curve.
    single = fit_thermal(first(start), obs; H, unit=:mJy, diameter_bounds=(50, 900), eta_bounds=(0.5, 2.5))
    @test single.chi2 > 1e3 * max(multi.chi2, 1e-6)
    # The posterior takes the same per-observation models.
    post = thermal_posterior(per_obs, obs; H, unit=:mJy, diameter_bounds=(250, 350), eta_bounds=(0.9, 1.4),
                             diameter_points=101, eta_points=51)
    @test post.summary.diameter.lower < D < post.summary.diameter.upper
    @test post.summary.eta.lower < η < post.summary.eta.upper
    @test_throws DimensionMismatch thermal_posterior(per_obs[1:2], obs; H, unit=:mJy, diameter_bounds=(250, 350))
    # Dropped upper limits keep the models aligned with their observations.
    with_limit = [obs[1:3]; FluxObservation(70, geometries[2], 1.0, 0.5; upper_limit=true); obs[4:end]]
    limit_models = [per_obs[1:3]; EllipsoidNEATM((1, 1, 1), (0, 0), (0, 0); η); per_obs[4:end]]
    @test fit_thermal(limit_models, with_limit; H, unit=:mJy, diameter_bounds=(50, 900)).diameter ≈ D rtol=1e-6
    @test_throws DimensionMismatch fit_thermal(per_obs[1:2], obs; H, unit=:mJy, diameter_bounds=(50, 900))
    @test_throws ArgumentError fit_thermal([per_obs[1:end-1]; with_beaming(per_obs[end], 2.0)], obs;
                                           H, unit=:mJy, diameter_bounds=(50, 900))

    # Recover diameter and η from noiseless fluxes.
    model = EllipsoidNEATM((1.6, 1.2, 1), (40, 15), (52, 12); η=1.1)
    g = Geometry(40, 39.2, phase_angle(model))
    D, H = 500.0, 4.5
    wavelengths = [70, 100, 160]
    photometry = flux(model, wavelengths, D, diam2p(D, H), g; unit=:mJy)
    obs = [FluxObservation(λ, g, value, 0.5) for (λ, value) in zip(wavelengths, photometry)]
    fit = fit_thermal(with_beaming(model, 1.4), obs; H, unit=:mJy, diameter_bounds=(100, 1500),
                      eta_bounds=(0.5, 2.5))
    @test fit.diameter ≈ D rtol=1e-6
    @test fit.eta ≈ 1.1 rtol=1e-6
end
