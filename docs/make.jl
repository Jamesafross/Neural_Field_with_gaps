# Build the documentation site: `make docs` (output in docs/build/).
# On GitHub, .github/workflows/docs.yml runs this and publishes the site to
# GitHub Pages (branch gh-pages).
using Documenter
using NextGenExplorer

DocMeta.setdocmeta!(NextGenExplorer, :DocTestSetup, :(using NextGenExplorer); recursive = true)

makedocs(
    sitename = "NextGenExplorer",
    modules = [NextGenExplorer],
    format = Documenter.HTML(prettyurls = get(ENV, "CI", "false") == "true",
                             edit_link = "master", size_threshold = 400_000),
    checkdocs = :exports,
    pages = [
        "Home" => "index.md",
        "Getting started" => "getting-started.md",
        "Guides" => [
            "Parameters" => "parameters.md",
            "The model" => "model.md",
            "Named models" => "models.md",
            "Extracellular K⁺" => "potassium.md",
            "Bifurcation diagrams" => "bifurcation-pipeline.md",
            "Field instabilities" => "field.md",
            "Simulations" => "simulation.md",
            "Exploring parameter space" => "exploring-parameter-space.md",
            "Pipeline" => "pipeline.md",
            "Reproducing the thesis" => "reproducing.md",
        ],
        "Code layout" => "architecture.md",
        "API" => [
            "Core (model-agnostic)" => "api/core.md",
            "Model" => "api/model.md",
            "Analyses" => "api/analysis.md",
            "Commands and config" => "api/cli.md",
        ],
        "Roadmap" => "roadmap.md",
    ],
)

deploydocs(repo = "github.com/Jamesafross/Neural_Field_with_gaps.git", devbranch = "master",
           push_preview = false)
