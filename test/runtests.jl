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
