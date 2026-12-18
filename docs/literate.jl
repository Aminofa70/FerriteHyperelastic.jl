# Convert every example script in `examples/` into a Markdown page in `docs/src/examples/`
# using Literate.jl. The examples are NOT executed (they need GLMakie, meshes and long solves);
# the pages show the annotated source code.
#
# Run from the repository root:
#     julia --project=docs docs/literate.jl
using Literate

const EXAMPLES_DIR = joinpath(@__DIR__, "..", "examples")
const OUTPUT_DIR = joinpath(@__DIR__, "src", "examples")

# Folder names in `examples/` contain spaces (e.g. "curve fitting"); use clean names for the docs.
clean(name) = replace(strip(name), r"\s+" => "_")

rm(OUTPUT_DIR; force=true, recursive=true)
for (root, _, files) in walkdir(EXAMPLES_DIR)
    for file in sort(files)
        endswith(file, ".jl") || continue
        rel = relpath(root, EXAMPLES_DIR)
        outdir = rel == "." ? OUTPUT_DIR : joinpath(OUTPUT_DIR, map(clean, splitpath(rel))...)
        Literate.markdown(joinpath(root, file), outdir;
            execute=false,
            flavor=Literate.CommonMarkFlavor(),
            credit=true)
    end
end
