get!(ENV, "GKSwstype", "100")  # Render examples without a display.
using VisDyn
using Documenter

makedocs(;
    modules=[VisDyn],
    authors="Hao Li",
    repo="https://github.com/HaoLi111/VisDyn.jl/blob/{commit}{path}#L{line}",
    sitename="VisDyn.jl",
    format=Documenter.HTML(;
        repolink="https://github.com/HaoLi111/VisDyn.jl",
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://HaoLi111.github.io/VisDyn.jl",
        assets=String[],
    ),
    pages=[
        "From equations to trajectories" => "index.md",
        "Function reference" => "reference.md",
    ],
)

deploydocs(;
    repo="github.com/HaoLi111/VisDyn.jl",
)
