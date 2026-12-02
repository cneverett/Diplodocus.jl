using Documenter
using DocumenterVitepress
using DocumenterCitations
using Diplodocus
using DiplodocusCollisions
using DiplodocusTransport
#using DiplodocusPlots

push!(LOAD_PATH,"../src/")
push!(LOAD_PATH,"/docs/")

bib = CitationBibliography(
    joinpath(@__DIR__,"src","refs.bib");
    style = :authoryear
)

# build local docs but don't deploy
makedocs(;
    modules = [Diplodocus,DiplodocusCollisions],
    plugins = [bib],
    authors = "Christopher Everett",
    sitename = "Diplodocus.jl",
    format = DocumenterVitepress.MarkdownVitepress(
        repo = "https://github.com/cneverett/Diplodocus.jl",
        devurl = "dev",
        devbranch = "main",
        #deploy_url = "https://cneverett.github.io/Diplodocus.jl/",
        # for liveServer, COMMENT OUT BEFORE DEPLOYING
        #md_outpath = ".",
        #build_vitepress = false,
    ),
    draft = false,
    source = "src",
    build = "build",
    pages=[
        "Get Started" => [
            "Overview" => "Get Started/overview.md",
            "Installation" => "Get Started/installation.md",
            "Conventions" => "Get Started/conventions.md",
        ],
        "Tutorials" => [
            "Overview" => "Tutorials/overview.md",
            "Tutorial 1. Hard Spheres" => [
                "1. Overview" => "Tutorials/Tutorial1/tutorial1_overview.md",
                "1a. Generating the Collision Matrix" => "Tutorials/Tutorial1/tutorial1_collisions.md",
                "1b. Running the Simulation" => "Tutorials/Tutorial1/tutorial1_transport.md",
                "1c. Plotting the Results" => "Tutorials/Tutorial1/tutorial1_plots.md",
            ],
            "Tutorial 2. Catastrophe" => [
                "2. Overview" => "Tutorials/Tutorial2/tutorial2_overview.md",
                "2a. Generating the Collision Matrix" => "Tutorials/Tutorial2/tutorial2_binary_collisions.md",
                "2b. Generating Emission Matrix" => "Tutorials/Tutorial2/tutorial2_emission_collisions.md",
                "2c. Running the Simulation" => "Tutorials/Tutorial2/tutorial2_transport.md",
                "2d. Plotting the Results" => "Tutorials/Tutorial2/tutorial2_plots.md",
            ],
        ],
        "Collisions" => [
            "Overview" => "DiplodocusCollisions/overview.md",
            "Implemented Collisions" => "DiplodocusCollisions/implemented collisions.md",
            "Adding New Collisions" => "DiplodocusCollisions/adding new collisions.md",
        ],
        "Transport" => [
            "Overview" => "DiplodocusTransport/overview.md",
            "Metrics, Coordinates, and Tetrads" => "DiplodocusTransport/metrics_coordinates_tetrads.md",
            "Characteristic Scales" => "DiplodocusTransport/characteristic_scales.md",
            "Forces" => "DiplodocusTransport/forces.md",
            "Initial and Injection Conditions" => "DiplodocusTransport/initial_injection.md",
        ],
        "Plots" => [
            "Overview" => "DiplodocusPlots/overview.md"
        ],
    ],
    #linkcheck = true,
    doctest = false,
    warnonly = [:missing_docs],
    clean = true,
    checkdocs = :none
    # for liveServer, COMMENT OUT BEFORE DEPLOYING
    #clean = false,
)

DocumenterVitepress.deploydocs(;
    repo= "github.com/cneverett/Diplodocus.jl",    
    target = joinpath(@__DIR__, "build"),
    devbranch = "main",
    branch = "gh-pages",
    push_preview = true,

    #devurl = "dev",
    #versions = ["stable" => "v^", "v#.#","dev"=>"dev"]
)
