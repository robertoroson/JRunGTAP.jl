using Documenter
using JRunGTAP

makedocs(;
    sitename = "JRunGTAP",
    authors  = "Roberto Roson",
    modules  = [JRunGTAP],
    checkdocs = :exports,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        edit_link  = "main",
        canonical  = "https://robertoroson.github.io/JRunGTAP.jl",
    ),
    pages = [
        "Home"                   => "index.md",
        "Getting started"        => "getting_started.md",
        "Experiments"            => "experiments.md",
        "Shocks and closures"    => "closures.md",
        "Results"                => "output.md",
        "Methods and validation" => "methods.md",
        "Internals"              => "internals.md",
        "API"                    => "api.md",
    ],
)

deploydocs(; repo = "github.com/robertoroson/JRunGTAP.jl", devbranch = "main")
