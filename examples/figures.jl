module PaperFigures

using CairoMakie, Herschel, Printf

const INK = "#213447"
const BLUE = "#275e9b"
const TEAL = "#14796f"
const RUST = "#ab4b25"
const MUTED = "#64788b"
const GRID = "#e1e8ee"
const PHASE_COLORS = (BLUE, TEAL, RUST)
const PHASE_MARKERS = (:circle, :rect, :diamond)
const PACS_TICKS = [50, 70, 100, 160, 220]

const PAPER_THEME = Theme(;
    fontsize=17, textcolor=INK,
    Axis=(titlealign=:left, titlesize=20, xgridcolor=GRID, ygridcolor=GRID,
          topspinevisible=false, rightspinevisible=false,
          leftspinecolor=MUTED, bottomspinecolor=MUTED),
    Legend=(framevisible=false, backgroundcolor=:transparent, labelsize=14, padding=(4, 4, 4, 4)),
)

function paper_example(name)
    example = Module(gensym(:HerschelExample))
    redirect_stdout(devnull) do
        Base.include(example, joinpath(@__DIR__, name * ".jl"))
    end
    return example
end

function save_figure(directory, name, fig)
    for format in ("svg", "pdf")
        save(joinpath(directory, name * "." * format), fig)
    end
end

function plot_phase(e)
    fig = Figure(; size=(820, 650))
    phase = Axis(fig[1, 1]; title="Thermal phase curves", ylabel="Relative flux  F(α)/F(0)",
                 xticks=0:30:180, yticks=0:0.25:1)
    residual = Axis(fig[2, 1]; xlabel="Solar phase angle α (deg)",
                     ylabel="Difference (×10⁻³)", xticks=0:30:180,
                     yticks=(-0.5:0.5:0.5))
    hlines!(residual, [0]; color=MUTED, linewidth=1)
    dense = range(0, 180; length=361)
    for (i, λ) in enumerate(e.wavelengths)
        color, marker = PHASE_COLORS[i], PHASE_MARKERS[i]
        lines!(phase, dense, e.ratio.(Ref(NEATM()), λ, dense);
               color, linewidth=2.6, label=@sprintf("NEATM %g µm", λ))
        scatter!(phase, e.angles, e.published[:, i];
                 color=:white, strokecolor=color, strokewidth=1.7, markersize=9, marker)
        scatter!(residual, e.angles, 1000 .* (e.computed[:, i] .- e.published[:, i]);
                 color, marker, markersize=8)
    end
    lines!(phase, dense, e.ratio.(Ref(STM()), 10, dense);
           color=INK, linestyle=:dash, linewidth=2, label="STM")
    scatter!(phase, e.angles, e.published_stm; color=INK, marker=:cross, markersize=9)
    scatter!(residual, e.angles, 1000 .* (e.ratio.(Ref(STM()), 10, e.angles) .- e.published_stm);
             color=INK, marker=:cross, markersize=9)
    axislegend(phase; position=:rt)
    linkxaxes!(phase, residual)
    hidexdecorations!(phase; grid=false)
    xlims!(residual, -4, 184)
    ylims!(phase, -0.04, 1.06)
    ylims!(residual, -0.65, 0.65)
    rowsize!(fig.layout, 2, Relative(0.31))
    return fig
end

function plot_spectrum!(ax, model, D, pv, geometry, wavelength;
                        color=BLUE, linestyle=:solid, linewidth=2.5, label)
    values = flux(model, wavelength, D, pv, geometry;
                  unit=:mJy, phase_integral=brucker_phase_integral)
    return lines!(ax, wavelength, values; color, linestyle, linewidth, label)
end

plot_spectrum!(ax, fit, geometry, wavelength; kwargs...) =
    plot_spectrum!(ax, fit.model, fit.diameter, fit.albedo, geometry, wavelength; kwargs...)

function plot_photometry!(ax, observations; color=INK, marker=:circle, filled=true, label)
    detections = filter(o -> !o.upper_limit, observations)
    limits = filter(o -> o.upper_limit, observations)
    if !isempty(detections)
        λ = getproperty.(detections, :λ)
        f = getproperty.(detections, :value)
        errorbars!(ax, λ, f, getproperty.(detections, :sigma); color, whiskerwidth=9, linewidth=1.3)
        scatter!(ax, λ, f; color=filled ? color : :white, strokecolor=color, strokewidth=1.5,
                 markersize=11, marker, label)
    end
    if !isempty(limits)
        scatter!(ax, getproperty.(limits, :λ), getproperty.(limits, :value);
                 color=:white, strokecolor=color, strokewidth=1.7, markersize=14,
                 marker=:dtriangle, label="Upper limit")
    end
end

function spectrum_axis(slot, title, ticks; log_flux=false, yticks=CairoMakie.Makie.automatic)
    return Axis(slot; title, xlabel="Wavelength (µm)", ylabel="Flux density (mJy)",
                xscale=log10, yscale=log_flux ? log10 : identity, xticks=ticks, yticks)
end

function plot_plutinos(e)
    fig = Figure(; size=(1080, 470))
    lempo = e.fit_cases["Lempo"]
    ax = spectrum_axis(fig[1, 1], "Lempo · joint PACS and MIPS fit", [24, 40, 70, 100, 160, 220];
                       log_flux=true, yticks=[1, 3, 10, 30, 100])
    plot_spectrum!(ax, lempo.result, first(e.lempo_pacs).geometry, range(53, 230; length=130);
                   color=BLUE, label="PACS geometry")
    plot_spectrum!(ax, lempo.result, first(e.lempo_mips).geometry, range(21, 83; length=130);
                   color=RUST, linestyle=:dash, label="MIPS geometry")
    plot_photometry!(ax, e.lempo_pacs; color=BLUE, label="PACS photometry")
    plot_photometry!(ax, e.lempo_mips; color=RUST, label="MIPS photometry", marker=:rect)
    xlims!(ax, 20, 245)
    ylims!(ax, 0.6, 120)
    axislegend(ax; position=:rb, nbanks=2)

    varda = e.fit_cases["Varda"]
    ax = spectrum_axis(fig[1, 2], "Varda · PACS-only fit", PACS_TICKS)
    geometry = first(varda.obs).geometry
    D, pv, η = varda.published
    wave = range(46, 235; length=160)
    plot_spectrum!(ax, varda.result, geometry, wave; color=BLUE, label="Herschel.jl fit")
    plot_spectrum!(ax, NEATM(; η), D, pv, geometry, wave;
                   color=RUST, linestyle=:dash, linewidth=1.8, label="Published parameters")
    plot_photometry!(ax, varda.obs; label="PACS photometry")
    xlims!(ax, 45, 240)
    ylims!(ax, 9, 39)
    axislegend(ax; position=:rt)
    return fig
end

function plot_pacs_spire(e)
    fig = Figure(; size=(1080, 470))
    ticks = [24, 40, 70, 100, 160, 250, 350, 500]
    ax = spectrum_axis(fig[1, 1], "Chiron · fit and SPIRE extrapolation", ticks;
                       log_flux=true, yticks=[3, 10, 30, 100, 300])
    plot_spectrum!(ax, e.chiron, e.g_pacs, range(52, 540; length=180); color=BLUE, label="PACS/SPIRE geometry")
    plot_spectrum!(ax, e.chiron, e.g_mips, range(21, 85; length=100);
                   color=RUST, linestyle=:dash, label="MIPS geometry")
    plot_photometry!(ax, e.obs[1:3]; color=BLUE, label="PACS")
    plot_photometry!(ax, e.obs[4:5]; color=RUST, marker=:rect, label="MIPS")
    plot_photometry!(ax, e.chiron_spire; color=TEAL, filled=false, label="SPIRE held out")
    xlims!(ax, 20, 550)
    ylims!(ax, 2, 520)
    axislegend(ax; position=:rt, nbanks=2)

    ax = Axis(fig[1, 2]; title="Quaoar · tests of grey emissivity",
              xlabel="Wavelength (µm)", ylabel="Observed flux / model flux",
              xscale=log10, xticks=e.λ, yticks=0.6:0.2:1.4)
    hlines!(ax, [1]; color=MUTED, linestyle=:dash)
    for (selection, color, marker, label) in ((1:3, BLUE, :circle, "PACS"), (4:6, TEAL, :diamond, "SPIRE"))
        ratio = e.measured[selection] ./ e.grey[selection]
        sigma = e.measured_sigma[selection] ./ e.grey[selection]
        errorbars!(ax, e.λ[selection], ratio, sigma; color, whiskerwidth=10)
        scatter!(ax, e.λ[selection], ratio; color, marker, label, markersize=11)
    end
    xlims!(ax, 60, 550)
    ylims!(ax, 0.5, 1.51)
    axislegend(ax; position=:lt, orientation=:horizontal)
    return fig
end

function plot_centaurs(e)
    fig = Figure(; size=(1080, 455))
    ax = spectrum_axis(fig[1, 1], "2008 FC76 · Centaur", PACS_TICKS)
    wave = range(46, 235; length=160)
    plot_spectrum!(ax, e.centaur, first(e.centaur_obs).geometry, wave;
                   color=BLUE, label="NEATM · η = 1.20")
    plot_photometry!(ax, e.centaur_obs; label="PACS photometry")
    xlims!(ax, 45, 240)
    ylims!(ax, 0, 48)
    axislegend(ax; position=:rt)

    ax = spectrum_axis(fig[1, 2], "2005 RR43 · Haumea family", PACS_TICKS)
    for (case, color, style) in zip(e.family_fits, (BLUE, TEAL), (:solid, :dash))
        fit = case.result
        label = @sprintf("η = %.2f · %.0f km", fit.eta, fit.diameter)
        plot_spectrum!(ax, fit, first(e.family).geometry, wave; color, linestyle=style, label)
    end
    plot_photometry!(ax, e.family; label="PACS photometry")
    xlims!(ax, 45, 240)
    ylims!(ax, 0, 10)
    axislegend(ax; position=:rt, nbanks=2)
    return fig
end

function plot_resonant(e)
    fig = Figure(; size=(840, 490))
    ax = spectrum_axis(fig[1, 1], "2003 UZ413 · nominal PACS wavelengths", PACS_TICKS)
    wave = range(46, 235; length=160)
    plot_spectrum!(ax, e.result, e.g, wave; color=BLUE, label="Fixed η = 1.25")
    plot_spectrum!(ax, e.floating, e.g, wave; color=TEAL, label="Floating fit · η at 0.50 bound")
    plot_spectrum!(ax, NEATM(; η=1.25), 650, 0.075, e.g, wave;
                   color=RUST, linestyle=:dash, linewidth=1.6, label="Published fixed-η parameters")
    plot_photometry!(ax, e.obs; label="In-band PACS photometry", marker=:rect)
    xlims!(ax, 45, 240)
    ylims!(ax, 3, 42)
    axislegend(ax; position=:rt)
    return fig
end

function plot_scattered(e)
    fig = Figure(; size=(1080, 470))
    for (slot, target, ylimits) in ((fig[1, 1], "Typhon", (1, 60)), (fig[1, 2], "Ceto", (0.5, 40)))
        case = e.fit_cases[target * " (PACS+MIPS)"]
        pacs_obs, mips_obs = case.obs[1:3], case.obs[4:5]
        title = @sprintf("%s · PACS and MIPS · η = %.2f", target, case.result.eta)
        ax = spectrum_axis(slot, title, [24, 40, 70, 100, 160, 220]; log_flux=true,
                           yticks=[1, 3, 10, 30])
        plot_spectrum!(ax, case.result, first(pacs_obs).geometry, range(53, 230; length=130);
                       color=BLUE, label="PACS geometry")
        plot_spectrum!(ax, case.result, first(mips_obs).geometry, range(21, 83; length=130);
                       color=RUST, linestyle=:dash, label="MIPS geometry")
        plot_photometry!(ax, pacs_obs; color=BLUE, label="PACS photometry")
        plot_photometry!(ax, mips_obs; color=RUST, marker=:rect, label="MIPS photometry")
        xlims!(ax, 20, 245)
        ylims!(ax, ylimits...)
        axislegend(ax; position=:rb, nbanks=2)
    end
    return fig
end

function plot_nea(e)
    fig = Figure(; size=(840, 490))
    ax = Axis(fig[1, 1]; title="(433) Eros · UKIRT Michelle spectrum",
              xlabel="Wavelength (µm)", ylabel="Flux density (10⁻¹³ W m⁻² µm⁻¹)")
    wave = range(7.8, 12.6; length=120)
    for (fit, color, style, name) in ((e.eros_stm, INK, :dash, "STM"),
                                      (e.eros_default, TEAL, :dot, "NEATM · default η = %.2f"),
                                      (e.eros_fitted, BLUE, :solid, "NEATM · fitted η = %.2f"))
        values = 1e13 .* flux(fit.model, wave, fit.diameter, fit.albedo, e.g; unit=:SI)
        label = (name == "STM" ? "STM" : Printf.format(Printf.Format(name), fit.eta)) *
                @sprintf(" · %.1f km", fit.diameter)
        lines!(ax, wave, values; color, linestyle=style, linewidth=2.4, label)
    end
    errorbars!(ax, e.λ, 1e13 .* e.f, 1e13 .* e.σ; color=INK, whiskerwidth=8, linewidth=1.2)
    scatter!(ax, e.λ, 1e13 .* e.f; color=INK, markersize=9, label="Table 2")
    xlims!(ax, 7.8, 12.6)
    ylims!(ax, 2.0, 4.0)
    axislegend(ax; position=:rb)
    return fig
end

function plot_diameter_comparison(plutinos, centaurs, pacs_spire, resonant, scattered, nea)
    cases = plutinos.fit_cases
    pair(target) = (cases[target].result.diameter, first(cases[target].published))
    part_iv(target) = (scattered.fit_cases[target].result.diameter, first(scattered.fit_cases[target].published))
    rows = [
        ("Lempo · V", pair("Lempo"), false), ("2000 GN171 · V", pair("2000 GN171"), false),
        ("2002 MS4 · VI", pair("2002 MS4"), false), ("2005 RN43 · VI", pair("2005 RN43"), false),
        ("Chiron · VIII", (pacs_spire.chiron.diameter, 210.0), false),
        ("Varda · X", pair("Varda"), false), ("2002 AW197 · X", pair("2002 AW197"), false),
        ("2008 FC76 · XI", (centaurs.centaur.diameter, 68.0), false),
        [(@sprintf("2005 RR43 (η = %.2f) · XIV", x.result.eta), (x.result.diameter, x.published), true)
         for x in centaurs.family_fits]...,
        ("2003 UZ413 · XV", (resonant.result.diameter, 650.0), true),
        ("1996 TL66 · IV", part_iv("1996 TL66 (PACS+MIPS)"), false),
        ("2002 XU93 · IV", part_iv("2002 XU93 (PACS+MIPS)"), false),
        ("Ceto · IV", part_iv("Ceto (PACS+MIPS)"), false),
        ("Typhon · IV", part_iv("Typhon (PACS+MIPS)"), false),
        ("2007 OR10 · IV", part_iv("2007 OR10"), false),
        ("2007 UK126 · IV", part_iv("2007 UK126"), false),
        ("Eris · IV", part_iv("Eris"), false),
        ("(433) Eros · NEA", (nea.eros_fitted.diameter, 23.31), false),
    ]
    names = first.(rows)
    diff = [100 * (fitted / published - 1) for (_, (fitted, published), _) in rows]
    y = reverse(eachindex(names))
    fig = Figure(; size=(885, 860))
    ax = Axis(fig[1, 1]; title="Diameter differences from published solutions",
              xlabel="Difference from published diameter (%)", xticks=-6:2:6,
              yticks=(collect(reverse(y)), reverse(names)), ygridvisible=false)
    vlines!(ax, [0]; color=MUTED, linewidth=1.2)
    for (i, (x, yi)) in enumerate(zip(diff, y))
        color = rows[i][3] ? RUST : BLUE
        lines!(ax, [0, x], [yi, yi]; color, linewidth=2)
        scatter!(ax, [x], [yi]; color, markersize=12)
        text!(ax, x + (x < 0 ? -0.18 : 0.18), yi; text=@sprintf("%+.1f%%", x),
              align=(x < 0 ? :right : :left, :center), color, fontsize=15)
    end
    xlims!(ax, -6, 6)
    ylims!(ax, 0.35, length(names) + 0.65)
    return fig
end

function plot_brown(e)
    num = e.number
    fig = Figure(; size=(1180, 430))
    ratio = Axis(fig[1, 1]; title="Fig. 2: 249 K, 10 µm", xlabel="a/b",
                 ylabel="Flux ratio to equal-area sphere")
    dense = range(0.06, 2; length=120)
    cbs = (0.25, 0.5, 1.0, 2.0, 4.0)
    for (i, cb) in enumerate(cbs)
        color = (BLUE, TEAL, INK, RUST, MUTED)[i]
        lines!(ratio, dense, e.brown_ratio.(249, 10, cb, dense); color, linewidth=2.2, label="c/b = $cb")
        points = [r for r in e.fig2 if num(r[2]) == 249 && num(r[3]) == 10 && num(r[4]) == cb]
        scatter!(ratio, num.(getindex.(points, 5)), num.(getindex.(points, 8));
                 color=:white, strokecolor=color, strokewidth=1.5, markersize=8)
    end
    axislegend(ratio; position=:rt)
    rotation = Axis(fig[1, 2]; title="Fig. 6: 0.5 : 1 : 1, zero phase", xlabel="Rotational phase (deg)",
                    ylabel="Normalized flux", xticks=0:45:180)
    phases = 0:2:180
    for (i, λ) in enumerate((5, 10, 20))
        color, marker = PHASE_COLORS[i], PHASE_MARKERS[i]
        lines!(rotation, phases, e.curve.(λ, phases) ./ e.curve(λ, 0); color, linewidth=2.2, label="$λ µm")
        points = [r for r in e.fig6 if num(r[3]) == λ]
        scatter!(rotation, num.(getindex.(points, 7)), num.(getindex.(points, 8));
                 color=:white, strokecolor=color, strokewidth=1.5, markersize=8, marker)
    end
    axislegend(rotation; position=:ct)
    phase = Axis(fig[1, 3]; title="Fig. 7: 1 : 1.5 : 1, 10 µm", xlabel="Rotational phase (deg)",
                 ylabel="Flux (Brown's units)", xticks=0:45:180)
    for α in 0:10:120
        color = α == 0 ? RUST : α == 120 ? BLUE : MUTED
        lines!(phase, phases, e.scale7 .* e.light_curve.(α, phases); color, linewidth=1.6)
        points = [r for r in e.fig7 if num(r[6]) == α]
        scatter!(phase, num.(getindex.(points, 7)), num.(getindex.(points, 8));
                 color=:white, strokecolor=color, strokewidth=1.2, markersize=6)
    end
    return fig
end

function build_figures(directory)
    mkpath(directory)
    harris = paper_example("harris")
    plutinos = paper_example("plutinos_classicals")
    pacs_spire = paper_example("pacs_spire")
    centaurs = paper_example("centaurs_family")
    resonant = paper_example("resonant_scattered")
    scattered = paper_example("scattered_detached")
    nea = paper_example("near_earth_asteroids")
    brown = paper_example("brown_ellipsoids")
    # The example modules create methods dynamically on the first build.
    function render()
        save_figure(directory, "harris", plot_phase(harris))
        save_figure(directory, "plutinos-classicals", plot_plutinos(plutinos))
        save_figure(directory, "pacs-spire", plot_pacs_spire(pacs_spire))
        save_figure(directory, "centaurs-family", plot_centaurs(centaurs))
        save_figure(directory, "resonant-scattered", plot_resonant(resonant))
        save_figure(directory, "scattered-detached", plot_scattered(scattered))
        save_figure(directory, "near-earth-asteroids", plot_nea(nea))
        save_figure(directory, "brown-ellipsoids", plot_brown(brown))
        save_figure(directory, "diameter-comparisons",
                    plot_diameter_comparison(plutinos, centaurs, pacs_spire, resonant, scattered, nea))
    end
    Base.invokelatest(with_theme, render, PAPER_THEME)
end

end
