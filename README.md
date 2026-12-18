# FerriteHyperelastic

<!-- [![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://Aminofa70.github.io/FerriteHyperelastic.jl/stable/) -->
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://Aminofa70.github.io/FerriteHyperelastic.jl/dev/)
[![Build Status](https://github.com/Aminofa70/FerriteHyperelastic.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/Aminofa70/FerriteHyperelastic.jl/actions/workflows/CI.yml?query=branch%3Amain)
<!-- [![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl) -->

# About FerriteHyperelastic.jl

A Julia Package for finite element analysis and curve fitting of hyperelastic materials.

Built on top of [Ferrite.jl](https://ferrite-fem.github.io/Ferrite.jl/stable/)

This project uses the following Julia packages:

- [Comodo.jl](https://github.com/COMODO-research/Comodo.jl) – for general mesh generation.
- [ComodoFerrite.jl](https://github.com/COMODO-research/ComodoFerrite.jl) – for ferrite simulations and specialized meshes.

Please see the examples in [examples](https://github.com/Aminofa70/FerriteHyperelastic.jl/tree/main/examples)

<img src="https://github.com/Aminofa70/FerriteHyperelastic.jl/blob/main/assets/anim/beam_twist.gif" alt="ComodoFerrite torsion loading of a cube" width="60%"/>

Supports:


- [x] Plane Stress

- [x] Plane Strain

- [x] 3D

- [x] Curve fitting

The package covers the following deformation

- [x] Compressible
- [x] Nearly-incompressible
- [x] Fully-incompressible

Thanks to [FESolvers.jl](https://github.com/KnutAM/FESolvers.jl), in the package, the following options are available:

- [x] Standard Newton-Raphson solver
- [x] Quasi-Newton solver
- [x] Adaptive newton solver
- [x] Descent solver
- [x] FixedTimeStepper
- [x] AdaptiveTimeStepper

Boundary condition types:
- [x] Prescribed displacements
- [x] Nodal forces
- [x] Surface tractions
- [x] Pressure forces
- [x] Body forces


To install

```
julia> ]

(@v1.11) pkg> add https://github.com/Aminofa70/FerriteHyperelastic.jl
```

## Material models

The examples implement the following strain energy functions. Stresses and tangents are obtained by
automatic differentiation of the strain energy (`Tensors.hessian`), so a new model only needs its
strain energy function.

| Model | Formulation used in the examples |
|---|---|
| Neo-Hookean (compressible) | displacement only |
| Neo-Hookean (nearly incompressible) | three-field u–p–Θ (Hu–Washizu) |
| Neo-Hookean (fully incompressible) | mixed u–p |
| Mooney–Rivlin | three-field u–p–Θ, and curve fitting |
| Ogden | three-field u–p–Θ, and curve fitting |
| Yeoh | curve fitting |
| Neo-Hookean matrix + exponential fibres | displacement only (fibre-reinforced, anisotropic) |

The theory (strong form, weak form, shape functions and assembly for linear elasticity and Total
Lagrangian hyperelasticity, including dead and follower loads) is described in the
[documentation](https://Aminofa70.github.io/FerriteHyperelastic.jl/dev/).

## Examples

All examples live in [`examples/`](https://github.com/Aminofa70/FerriteHyperelastic.jl/tree/main/examples)
and are fully commented. Each one is also rendered as a documentation page with
[Literate.jl](https://github.com/fredrikekre/Literate.jl).

### Curve fitting — [`examples/curve fitting`](examples/curve%20fitting)

Fit hyperelastic constants to Treloar's (1944) rubber data and compare the fitted nominal stress with the
experiment.

| Demo | What it does |
|---|---|
| `demo_0001` | Mooney–Rivlin constants from tabulated biaxial data |
| `demo_0002` – `demo_0005` | Mooney–Rivlin, neo-Hookean, Yeoh and three-term Ogden fits to uniaxial data |
| `demo_0006` – `demo_0008` | All models compared in uniaxial tension, equibiaxial tension and pure shear |

### Ferrite solver — [`examples/FEM_Ferrite_Solver`](examples/FEM_Ferrite_Solver)

Finite element problems with a hand-written Newton–Raphson loop on top of Ferrite.jl.

| Folder | Demos |
|---|---|
| `2D/compressible` | Uniaxial plane stress (displacement), uniaxial plane strain (traction), Cook's membrane in plane strain |
| `3D/compressible` | Cube under uniaxial displacement and traction, cantilever beam under end traction, beam torsion (two variants), block in uniaxial tension solved with NonlinearSolve.jl |
| `3D/incompressible` | Fully incompressible neo-Hookean cube (mixed u–p) |
| `3D/nearly_incompressible` | Mooney–Rivlin cube (u–p–Θ) and a 360° twist of an Ogden beam with the reaction torque curve |

### FESolvers.jl — [`examples/FEM_FESolvers`](examples/FEM_FESolvers)

The same kind of problems solved through the FESolvers.jl interface (problem/solver/time-stepper objects).

| Demo | What it does |
|---|---|
| `demo_0001` – `demo_0003` | Compressible neo-Hookean cube under displacement, traction and follower pressure |
| `demo_0004` | Nearly incompressible Mooney–Rivlin cube (u–p–Θ) |
| `demo_0005` | Cook's membrane, nearly incompressible neo-Hookean (u–p–Θ) |
| `demo_0006` | Fibre-reinforced cube (neo-Hookean matrix + exponential fibres) |
| `demo_0007` | Neo-Hookean cube with reaction-force curves |
| `demo_0008` | Compression of a gyroid (TPMS) lattice meshed with TetGen |

### Biomedical applications — [`examples/biomedical_applications`](examples/biomedical_applications)

| Demo | What it does |
|---|---|
| `demo_0001` | Breast model under gravity, nearly incompressible Ogden material (u–p–Θ) |
| `demo_0002` | Prostate growth in benign prostatic hyperplasia (BPH): compressible neo-Hookean with volumetric growth and elastic springs on the surface |

### Mesh checks — [`examples/check_mesh`](examples/check_mesh)

Inspect a patient-specific prostate mesh and its boundary sets (urethra and exterior) before running a simulation.

## How an example is built

Most finite element examples follow the same steps:

1. **Mesh** — create the geometry with Comodo (`hexbox`, TetGen, surface remeshing) or Ferrite
   (`generate_grid`) and define node/facet sets for the boundary conditions.
2. **Finite element values** — choose the interpolation (e.g. linear Lagrange) and quadrature rules
   (`CellValues`, `FacetValues`).
3. **Degrees of freedom** — set up the `DofHandler` with the displacement field `:u` (plus `:p` and `:Θ`
   for mixed formulations).
4. **Boundary conditions** — prescribed displacements in a `ConstraintHandler`; tractions, pressure and
   body forces are integrated in the assembly.
5. **Material model** — define the strain energy `Ψ`; the stress `P = ∂Ψ/∂F` and tangent `∂²Ψ/∂F²` come
   from automatic differentiation.
6. **Assembly** — loop over cells and quadrature points to build the residual and the tangent stiffness.
7. **Solver** — apply the load in steps and solve each step with Newton–Raphson iterations, using a
   sparse direct solver (`K \ g`) for the linear systems (or the FESolvers.jl solvers).
8. **Post-processing** — interactive GLMakie figure with a slider through the load steps, the deformed
   mesh coloured by displacement magnitude, and force or torque curves where relevant.

## Running an example

From the repository root:

```julia
julia --project=.
julia> using Pkg; Pkg.instantiate()
julia> include("examples/FEM_Ferrite_Solver/3D/compressible/demo_0001_cube_uniaxial_displacement.jl")
```

The examples open an interactive GLMakie window, so a graphical display (or `xvfb` on a headless machine)
is needed.

## Documentation

The [documentation](https://Aminofa70.github.io/FerriteHyperelastic.jl/dev/) contains the FEM theory, the
curve-fitting tutorial and every example as a commented page. To build it locally:

```julia
# from the docs folder
julia
julia> include("make.jl")
```

`make.jl` activates the docs environment and regenerates the example pages from `examples/` with
Literate.jl before building.
