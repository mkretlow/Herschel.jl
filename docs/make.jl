using Documenter, DocumenterCitations, Herschel, Literate

include(joinpath(@__DIR__, "..", "examples", "figures.jl"))
figure_dir = joinpath(@__DIR__, "src", "assets", "figures")
PaperFigures.build_figures(figure_dir)
cp(joinpath(@__DIR__, "..", "examples", "varda.ipynb"),
   joinpath(figure_dir, "varda.ipynb"); force=true)

examples = [
    "Harris (1998) phase curves" => "harris",
    "Scattered-disc and detached objects" => "scattered_detached",
    "Plutinos and classical TNOs" => "plutinos_classicals",
    "PACS and SPIRE" => "pacs_spire",
    "Centaurs and Haumea-family objects" => "centaurs_family",
    "Part XV in-band fluxes" => "resonant_scattered",
    "Near-Earth asteroids" => "near_earth_asteroids",
    "Ellipsoids (Brown 1985)" => "brown_ellipsoids",
]

for (_, name) in examples
    Literate.markdown(joinpath(@__DIR__, "..", "examples", name * ".jl"),
                      joinpath(@__DIR__, "src", "generated"); credit=false)
end

const BIB = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style=:authoryear)

makedocs(;
    sitename="Herschel.jl",
    modules=[Herschel],
    root=@__DIR__,
    format=Documenter.HTML(; prettyurls=get(ENV, "CI", "false") == "true",
                           edit_link=nothing, repolink="https://github.com/mkretlow/Herschel.jl"),
    remotes=nothing,
    authors="Mike Kretlow",
    pages=[
        "Home" => "index.md",
        "Models and fitting" => "models.md",
        "Posteriors and uncertainty" => "posteriors.md",
        "Herschel flux catalogs" => "catalogs.md",
        "Paper examples" => [title => "generated/" * name * ".md" for (title, name) in examples],
        "Figure gallery" => "figures.md",
        "API" => "api.md",
        "References" => "references.md",
    ],
    plugins=[BIB],
)

deploydocs(; repo="github.com/mkretlow/Herschel.jl.git", devbranch="main", push_preview=false)
