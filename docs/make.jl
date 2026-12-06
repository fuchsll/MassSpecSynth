# Build the local HTML documentation (output: docs/build/index.html).
#
# In the Julia REPL, from the package folder:
#
#     pkg> activate docs
#     pkg> instantiate          # first time only
#     julia> include("docs/make.jl")
#     pkg> activate .
#
# The build runs every `jldoctest` block in the docstrings and stops with an
# error if one of them produces different output than the one written down.

project_root = dirname(@__DIR__)

using Documenter

# Lets the docs environment load the package from the folder above.
push!(LOAD_PATH, project_root)
using MassSpecSynth

# A doctest block runs in a clean module that does not know the package. This line
# runs `using MassSpecSynth` before every doctest (without it: `UndefVarError`).
DocMeta.setdocmeta!(MassSpecSynth, :DocTestSetup, :(using MassSpecSynth); recursive = true)
DocMeta.setdocmeta!(MassSpecSynth.DataExport, :DocTestSetup, :(using MassSpecSynth); recursive = true)

makedocs(
    root   = project_root,
    source = joinpath(project_root, "docs", "src"),
    build  = joinpath(project_root, "docs", "build"),

    modules  = [MassSpecSynth, MassSpecSynth.DataExport],
    sitename = "MassSpecSynth",

    # Local documentation only: no links to a remote repository.
    remotes = nothing,

    format = Documenter.HTML(
        prettyurls = false,   # plain .html files that open directly in a browser
        edit_link  = nothing,
    ),

    pages = [
        "Home" => "index.md",
        "Function reference" => "api.md",
    ],

    doctest = true,
)
