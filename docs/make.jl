using Documenter, WorldCoordinates
using Documenter.Remotes: GitHub

DocMeta.setdocmeta!(WorldCoordinates, :DocTestSetup, :(using WorldCoordinates); recursive = true)

makedocs(;
    modules = [WorldCoordinates],
    sitename = "WorldCoordinates.jl",
    authors = "Paul Barrett",
    repo = GitHub("JuliaAstro/WorldCoordinates.jl"),
    format = Documenter.HTML(;
        sidebar_sitename = true,
        collapselevel = 1,
        warn_outdated = true,
        size_threshold_warn = 300 * 2^10,
        size_threshold = 600 * 2^10,
        canonical = "https://juliaastro.org/WorldCoordinates.jl/stable/",
    ),
    warnonly = [:missing_docs],
    pages = [
        "WorldCoordinates" => "index.md",
        "Pipelines" => "pipelines.md",
        "Projections" => "projections.md",
        "Spectral coordinates" => "spectral.md",
        "Lookups and distortions" => "lookups.md",
        "Frames and graphs" => "frames.md",
        "API reference" => "api.md",
    ],
)

deploydocs(;
    repo = "github.com/JuliaAstro/WorldCoordinates.jl",
    devbranch = "main",
    push_preview = true,
    versions = ["stable" => "v^", "v#.#"], # Restrict to minor releases
)
