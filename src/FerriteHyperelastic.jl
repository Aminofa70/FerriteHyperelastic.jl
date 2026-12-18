module FerriteHyperelastic
## the packages calling
using Ferrite , Tensors, LinearAlgebra, Printf
using GeometryBasics , Roots, IterativeSolvers , BlockArrays
using SparseArrays, Statistics, GLMakie, CairoMakie
using ComodoFerrite , FESolvers,  HyperData , ForwardDiff
using NonlinearSolve, FEBio, Geogram, InTriGeom, Mammo
## export the package to be used in the FerriteHyperelastic 
export Ferrite, Tensors, Printf, Mammo
export GeometryBasics, Roots, IterativeSolvers
export BlockArrays, SparseArrays, Statistics
export LinearAlgebra, GLMakie, CairoMakie
export ComodoFerrite, FEBio, FESolvers, InTriGeom 
export HyperData, ForwardDiff, NonlinearSolve, Geogram
## export the functions for the curve-fitting
export calc_init_shear_mod
export calc_mat_constants_hyper_biaxial
export calc_mat_constants_hyper_ogden_linear
export calc_residual_and_jacobian
export calc_mat_constants_hyper_ogden
export calc_mat_constants_hyper_shear
export calc_mat_constants_hyper_uniaxial
export drucker_stability_biaxial
export drucker_stability_hyper
export drucker_stability_ogden
export drucker_stability_shear
export drucker_stability_uniaxial
export solver_constants_hyper
include("utils_fitting.jl")


export FerriteHyperelastic_dir
function FerriteHyperelastic_dir()
    pkgdir(@__MODULE__)
end 


export comodo_to_matrix
export add_boundary
export flag_interior_qpoints
include("mesh_utils.jl")
end # end of modulus
