# Use the docs environment (docs/Project.toml) no matter how Julia was started,
# so `include("make.jl")` also works from a plain REPL.
using Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using FerriteHyperelastic
using Documenter
using DocumenterVitepress

# Regenerate the example pages (docs/src/examples/*.md) from examples/*.jl with Literate.jl
include(joinpath(@__DIR__, "literate.jl"))

DocMeta.setdocmeta!(FerriteHyperelastic, :DocTestSetup, :(using FerriteHyperelastic); recursive=true)

makedocs(
    modules=[FerriteHyperelastic],
    sitename="FerriteHyperelastic.jl",
    authors="Aminofa70 <amin.alibakhshi@upm.es> and contributors",
    format=DocumenterVitepress.MarkdownVitepress(
        repo="github.com/Aminofa70/FerriteHyperelastic.jl",
        devbranch="main",
        devurl="dev",
    ),
    pages=[
        "Home" => "index.md",
        "FEM Theory" => [
            "Linear Elasticity" => [
                "Strong Form" => "theory/linear_elasticity/strong_form.md",
                "Weak Form" => "theory/linear_elasticity/weak_form.md",
                "Shape Functions" => "theory/linear_elasticity/shape_functions.md",
                "Assembly" => "theory/linear_elasticity/assembly.md",
            ],
            "Hyperelasticity" => [
                "Strong Form" => "theory/hyperelasticity/strong_form.md",
                "Weak Form" => "theory/hyperelasticity/weak_form.md",
                "Shape Functions" => "theory/hyperelasticity/shape_functions.md",
                "Assembly" => "theory/hyperelasticity/assembly.md",
                "Material Models" => [
                    "Neo-Hookean Model" => "theory/neo_hookean.md",
                    "Mooney-Rivlin Model" => "theory/mooney_rivlin.md",
                    "Ogden Model" => "theory/ogden.md",
                ],
            ],
        ],
        "Curve Fitting" => [
            "Instruction Curve Fitting" => "tutorials/tutorial_curve_fitting.md",
            "Fitting Mooney-Rivlin Constants to Tabulated Biaxial Data" => "examples/curve_fitting/demo_0001_curve_fitting.md",
            "Mooney-Rivlin Fit to Treloar's Uniaxial Data" => "examples/curve_fitting/demo_0002_curve_fitting_mooney_rivlin.md",
            "Neo-Hookean Fit to Treloar's Uniaxial Data" => "examples/curve_fitting/demo_0003_curve_fitting_neo_hookean.md",
            "Yeoh Fit to Treloar's Uniaxial Data" => "examples/curve_fitting/demo_0004_curve_fitting_yeoh.md",
            "Three-Term Ogden Fit to Treloar's Uniaxial Data" => "examples/curve_fitting/demo_0005_curve_fitting_ogden.md",
            "Comparison of Hyperelastic Fits: Uniaxial Tension" => "examples/curve_fitting/demo_0006_curve_fitting_comparison_uniaxial.md",
            "Comparison of Hyperelastic Fits: Equibiaxial Tension" => "examples/curve_fitting/demo_0007_curve_fitting_comparison_equibiaxial.md",
            "Comparison of Hyperelastic Fits: Pure Shear" => "examples/curve_fitting/demo_0008_curve_fitting_comparison_pure_shear.md",
        ],
        "FEM Ferrite Solver" => [
            "2D" => [
                "Uniaxial Plane Stress Under Prescribed Displacement" => "examples/FEM_Ferrite_Solver/2D/compressible/demo_0001_uniaxial_plane_stress_displacement.md",
                "Uniaxial Plane Strain Under Follower Traction" => "examples/FEM_Ferrite_Solver/2D/compressible/demo_0002_uniaxial_plane_strain_traction.md",
                "Cook's Membrane in Plane Strain Under Follower Shear Traction" => "examples/FEM_Ferrite_Solver/2D/compressible/demo_0003_Cook_membrane_plane_strain_traction.md",
            ],
            "3D" => [
                "Compressible" => [
                    "Compressible Neo-Hookean cube under uniaxial displacement" => "examples/FEM_Ferrite_Solver/3D/compressible/demo_0001_cube_uniaxial_displacement.md",
                    "Compressible Neo-Hookean cube under uniaxial traction" => "examples/FEM_Ferrite_Solver/3D/compressible/demo_0002_cube_uniaxial_traction.md",
                    "Compressible Neo-Hookean cantilever beam under end traction" => "examples/FEM_Ferrite_Solver/3D/compressible/demo_0003_beam_traction.md",
                    "Large torsion of a compressible neo-Hookean beam" => "examples/FEM_Ferrite_Solver/3D/compressible/demo_0004_beam_torsion.md",
                    "Uniaxial tension of a neo-Hookean block (displacement control, NonlinearSolve.jl)" => "examples/FEM_Ferrite_Solver/3D/compressible/demo_0005_uniaxial_tension_displacement.md",
                    "Torsion of a neo-Hookean beam about its centroidal axis" => "examples/FEM_Ferrite_Solver/3D/compressible/demo_0006_beam_torsion_case_2.md",
                ],
                "Nearly-Incompressible" => [
                    "Nearly incompressible Mooney–Rivlin cube under uniaxial displacement (three-field formulation)" => "examples/FEM_Ferrite_Solver/3D/nearly_incompressible/demo_0001_cube_uniaxial_displacement_mooney_rivlin.md",
                    "Twisting a nearly incompressible Ogden beam (three-field formulation)" => "examples/FEM_Ferrite_Solver/3D/nearly_incompressible/demo_0002_beam_twist_ogden.md",
                ],
                "Incompressible" => [
                    "Incompressible neo-Hookean cube under uniaxial displacement (mixed u–p formulation)" => "examples/FEM_Ferrite_Solver/3D/incompressible/demo_0001_cube_uniaxial_displacement.md",
                ],
            ],
        ],
        "FEM FESolvers Package" => [
            "Uniaxial displacement of a compressible Neo-Hookean cube (FESolvers.jl)" => "examples/FEM_FESolvers/demo_0001_cube_uniaxial_displacement_compressible.md",
            "Uniaxial traction on a compressible Neo-Hookean cube (FESolvers.jl)" => "examples/FEM_FESolvers/demo_0002_cube_uniaxial_traction_compressible.md",
            "Follower pressure on a compressible Neo-Hookean cube (FESolvers.jl)" => "examples/FEM_FESolvers/demo_0003_cube_uniaxial_pressure_compressible.md",
            "Nearly incompressible Mooney–Rivlin cube with a three-field formulation (FESolvers.jl)" => "examples/FEM_FESolvers/demo_0004_cube_uniaxial_displacement-nearly_incompressible.md",
            "Cook's membrane: nearly incompressible neo-Hookean solid with a mixed u-p-Θ formulation" => "examples/FEM_FESolvers/demo_0005_cook_membrane_nearly_incompressible_traction.md",
            "Fiber-reinforced cube under uniaxial displacement: neo-Hookean matrix with exponential fibers" => "examples/FEM_FESolvers/demo_0006_cube_displacememnt_exponential_fiber.md",
            "Neo-Hookean cube under uniaxial loading with reaction force curves" => "examples/FEM_FESolvers/demo_0007_cube_uniaxial_traction_force_plot.md",
            "Compression of a gyroid lattice: TPMS geometry, tetrahedral meshing and a neo-Hookean solve" => "examples/FEM_FESolvers/demo_0008_gyroid_set.md",
        ],
        "Biomedical Applications" => [
            "Gravity loading of a breast model with a nearly incompressible Ogden material" => "examples/biomedical_applications/demo_0001_breast_nearly_incompressible_Ogden.md",
            "Prostate growth in benign prostatic hyperplasia with a compressible neo-Hookean model" => "examples/biomedical_applications/demo_0002_BPH_prostate_compressible_neo_Hookean.md",
        ],
        "Mesh Checks" => [
            "Checking the urethra and exterior boundary sets of a prostate mesh" => "examples/check_mesh/demo_check_prostate_boundary_condition.md",
            "Inspecting the tetrahedral mesh of a patient-specific prostate" => "examples/check_mesh/demo_check_prostate_mesh.md",
        ],
        "API Reference" => "api.md",
    ]
)

DocumenterVitepress.deploydocs(;
    repo="github.com/Aminofa70/FerriteHyperelastic.jl.git",
    target=joinpath(@__DIR__, "build"),
    branch="gh-pages",
    devbranch="main",
    push_preview=true
)