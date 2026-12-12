using CLASSmodel
using Documenter

DocMeta.setdocmeta!(CLASSmodel, :DocTestSetup, :(using CLASSmodel); recursive = true)

makedocs(;
    modules = [CLASSmodel],
    checkdocs = :exports,
    authors = "Thomas Struys",
    sitename = "CLASSmodel.jl",
    format = Documenter.HTML(;
        canonical = "https://EnvDroneSense.github.io/CLASSmodel.jl",
        edit_link = "main",
        assets = String[]
    ),
    pages = [
        "Home" => "index.md",
        "Using the model" => [
            "First run" => "using/tutorial.md",
            "Running the model" => "using/running.md",
            "Inputs" => "using/inputs.md",
            "Outputs" => "using/outputs.md"
        ],
        "Model description" => [
            "Switches" => "model/switches.md",
            "Flux shapes" => "model/fluxes.md",
            "Species and chemistry" => "model/chemistry.md"
        ],
        "Reference" => ["API" => "reference/api.md"],
        "About" => [
            "Known limits" => "about/limits.md",
            "Source versions" => "about/sources.md"
        ]
    ]
)

deploydocs(;
    repo = "github.com/EnvDroneSense/CLASSmodel.jl",
    devbranch = "main"
)
