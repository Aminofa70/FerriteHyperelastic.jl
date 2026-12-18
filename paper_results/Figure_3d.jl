# Figure 3d: Cook's membrane, nearly incompressible neo-Hookean, plane strain and plane stress.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# - Geometry/mesh: Cook's tapered panel with corners (0,0), (48,44), (48,60), (0,44) mm,
#   32 x 32 bilinear quadrilaterals.
# - Material: neo-Hookean, Psi = mu/2 (I1bar - 3) + kappa/4 (J^2 - 1 - 2 ln J), mu = 80.1938 MPa,
#   nu = 0.4999, kappa from mu and nu.
# - Loading: left edge (x = 0) clamped; uniform vertical dead-load traction on the right edge
#   (x = 48), increased linearly to 40 N/mm^2 in 40 equal steps.
# - Plane strain: three-field u-p-Theta mixed formulation (Q1 displacement, constant pressure and
#   dilatation per element), solved with the FESolvers quasi-static Newton solver.
# - Plane stress: displacement-only formulation; the thickness stretch is solved from P33 = 0 at
#   each Gauss point and condensed out of the tangent; solved with a hand-written Newton loop.
# - Output: vertical displacement u2 of the tip point A = (48, 60) versus load, compared with
#   digitized reference values (Ahmadi et al.) with the RMSE of each case; saved as Figure_3d
#   in svg, pdf and png under assets/paper_figures.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.FEBio
using FerriteHyperelastic.FEBio.XML
using FerriteHyperelastic.Printf
using FerriteHyperelastic.BlockArrays
using FerriteHyperelastic.LinearAlgebra
using FerriteHyperelastic.FESolvers
using FerriteHyperelastic.ForwardDiff
using FerriteHyperelastic.Roots
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# Ferrite's Vec, aliased because Vec is also exported by GeometryBasics/Makie.
const FVec = Ferrite.Vec

# --- Mesh ---
# Cook's membrane grid with nx x ny quadrilaterals. Facet sets: "clamped" (x = 0) and
# "traction" (x = 48); node set "pointA" is the top-right corner (48, 60).
function create_cook_grid(nx, ny)
    corners = [
        FVec{2}((0.0, 0.0)),
        FVec{2}((48.0, 44.0)),
        FVec{2}((48.0, 60.0)),
        FVec{2}((0.0, 44.0)),
    ]
    grid = generate_grid(Quadrilateral, (nx, ny), corners)
    addfacetset!(grid, "clamped", x -> norm(x[1]) ≈ 0.0)
    addfacetset!(grid, "traction", x -> norm(x[1]) ≈ 48.0)
    addnodeset!(grid, "pointA", x -> x[1] ≈ 48.0 && x[2] ≈ 60.0)
    return grid
end

grid = create_cook_grid(32, 32)

# --- Parameters ---
# Shear modulus (MPa), Poisson's ratio and bulk modulus kappa = 2 mu (1 + nu) / (3 (1 - 2 nu)).
μ = 80.1938
ν = 0.4999
κ = 2.0 * μ * (1.0 + ν) / (3.0 * (1.0 - 2.0 * ν))

# Final traction 40 N/mm^2 applied in 40 steps, so each step load (1, 2, ..., 40 N/mm^2)
# matches a digitized reference point.
traction_value = 40.0
num_steps = 40

# =====================================================================
# Plane strain: three-field u-p-Theta formulation
# =====================================================================

# --- Material model ---
# Neo-Hookean parameters: shear modulus mu and bulk modulus kappa.
struct NeoHookean
    μ::Float64
    κ::Float64
end

# --- FE setup ---
# Bilinear displacement, piecewise-constant pressure p and dilatation Theta, 2x2 Gauss points.
# Returns the cell values for u, p, Theta and the facet values for u.
function create_values()
    ipu = Lagrange{RefQuadrilateral, 1}()^2
    ipp = DiscontinuousLagrange{RefQuadrilateral, 0}()
    ipΘ = DiscontinuousLagrange{RefQuadrilateral, 0}()
    qr = QuadratureRule{RefQuadrilateral}(2)
    qr_face = FacetQuadratureRule{RefQuadrilateral}(2)
    cvu = CellValues(qr, ipu)
    cvp = CellValues(qr, ipp)
    cvΘ = CellValues(qr, ipΘ)
    fv = FacetValues(qr_face, ipu)
    return cvu, cvp, cvΘ, fv
end

# DofHandler with fields :u (2D vector), :p and :Θ (one value per element each).
function create_dofhandler(grid)
    dh = DofHandler(grid)
    add!(dh, :u, Lagrange{RefQuadrilateral, 1}()^2)
    add!(dh, :p, DiscontinuousLagrange{RefQuadrilateral, 0}())
    add!(dh, :Θ, DiscontinuousLagrange{RefQuadrilateral, 0}())
    close!(dh)
    return dh
end

# --- Boundary conditions ---
# Clamp both displacement components on the left edge.
function create_bc(dh)
    ch = ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "clamped"), (x, t) -> [0.0, 0.0], [1, 2]))
    close!(ch)
    return ch
end

# Three-field energy density for a 3D deformation gradient F3d, dilatation Θ and pressure p:
#   Psi = mu/2 (I1bar - 3) + kappa/4 (Theta^2 - 1 - 2 ln Theta) + p (J - Theta).
function Ψ(F3d::Tensor{2, 3}, Θ::Number, p_field::Number, mp::NeoHookean)
    μ_val, κ_val = mp.μ, mp.κ
    J = det(F3d)

    # Isochoric part: Fbar = J^(-1/3) F, I1bar = tr(Fbar^T Fbar).
    F̃ = J^(-1 / 3) * F3d
    C̃ = tdot(F̃)
    Ī₁ = tr(C̃)

    Ψiso = μ_val / 2.0 * (Ī₁ - 3.0)
    Ψvol = κ_val / 4.0 * (Θ^2 - 1.0 - 2.0 * log(Θ))
    # Lagrange-multiplier term that enforces J = Theta weakly.
    Ψcoup = p_field * (J - Θ)

    return Ψiso + Ψvol + Ψcoup
end

# Returns dPsi/dF and d2Psi/dF2 (automatic differentiation, p and Theta fixed) and the
# analytic derivatives dPsi/dTheta = kappa/2 (Theta - 1/Theta) - p and
# d2Psi/dTheta2 = kappa/2 (1 + 1/Theta^2).
function constitutive_driver(F3d, Θ, p_field, mp::NeoHookean)
    ∂²Ψ∂F², ∂Ψ∂F = Tensors.hessian(
        y -> Ψ(y, Θ, p_field, mp), F3d, :all
    )

    κ_val = mp.κ
    ∂Ψ∂Θ = κ_val / 2.0 * (Θ - 1.0 / Θ) - p_field
    ∂²Ψ∂Θ² = κ_val / 2.0 * (1.0 + 1.0 / (Θ^2))

    return ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ²
end

# --- Assembly ---
# Element residual fe and tangent Ke, both blocked as (u, p, Theta), for element unknowns
# ue, pe, Θe. The traction tn on facets in ΓN is scaled by the load factor time.
function assemble_element!(
        Ke, fe, cell, cvu, cvp, cvΘ, fv,
        mp, ue, pe, Θe, ΓN, tn, time
    )
    reinit!(cvu, cell)
    reinit!(cvp, cell)
    reinit!(cvΘ, cell)

    fill!(Ke, 0.0)
    fill!(fe, 0.0)

    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)

    # Volume integrals.
    for qp in 1:getnquadpoints(cvu)
        dΩ = getdetJdV(cvu, qp)

        # Plane strain: embed the 2D displacement gradient in a 3D F with F33 = 1.
        ∇u2d = function_gradient(cvu, qp, ue)
        F_qp = Tensor{2, 3, Float64}(
            (
                1.0 + ∇u2d[1, 1], ∇u2d[1, 2], 0.0,
                ∇u2d[2, 1], 1.0 + ∇u2d[2, 2], 0.0,
                0.0, 0.0, 1.0,
            )
        )

        p̂ = function_value(cvp, qp, pe)
        Θ̂ = function_value(cvΘ, qp, Θe)

        ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ² =
            constitutive_driver(F_qp, Θ̂, p̂, mp)

        Finv = inv(F_qp)
        J = det(F_qp)

        # Momentum equation (u rows): internal force, K_uu, and the u-p coupling
        # through dJ = J tr(F^-1 grad(dN)), added symmetrically to K_up and K_pu.
        for i in 1:nu
            ∇Nᵢ2d = shape_gradient(cvu, qp, i)
            ∇Nᵢ = Tensor{2, 3, Float64}(
                (
                    ∇Nᵢ2d[1, 1], ∇Nᵢ2d[1, 2], 0.0,
                    ∇Nᵢ2d[2, 1], ∇Nᵢ2d[2, 2], 0.0,
                    0.0, 0.0, 0.0,
                )
            )

            fe[BlockIndex((1,), (i,))] += (∇Nᵢ ⊡ ∂Ψ∂F) * dΩ

            for j in 1:nu
                ∇Nⱼ2d = shape_gradient(cvu, qp, j)
                ∇Nⱼ = Tensor{2, 3, Float64}(
                    (
                        ∇Nⱼ2d[1, 1], ∇Nⱼ2d[1, 2], 0.0,
                        ∇Nⱼ2d[2, 1], ∇Nⱼ2d[2, 2], 0.0,
                        0.0, 0.0, 0.0,
                    )
                )
                Ke[BlockIndex((1, 1), (i, j))] += (∇Nᵢ ⊡ ∂²Ψ∂F² ⊡ ∇Nⱼ) * dΩ
            end

            δJ_i = J * tr(Finv ⋅ ∇Nᵢ)
            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)
                Ke[BlockIndex((1, 2), (i, j))] += δJ_i * Nⱼᵖ * dΩ
                Ke[BlockIndex((2, 1), (j, i))] += δJ_i * Nⱼᵖ * dΩ
            end
        end

        # Constraint equation (p rows): residual of J - Theta = 0 and its Theta derivative.
        for i in 1:np
            Nᵢᵖ = shape_value(cvp, qp, i)
            fe[BlockIndex((2,), (i,))] += Nᵢᵖ * (J - Θ̂) * dΩ

            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((2, 3), (i, j))] -= Nᵢᵖ * NⱼΘ * dΩ
            end
        end

        # Dilatation equation (Theta rows): residual dPsi/dTheta and its Theta and p derivatives.
        for i in 1:nΘ
            NᵢΘ = shape_value(cvΘ, qp, i)
            fe[BlockIndex((3,), (i,))] += NᵢΘ * ∂Ψ∂Θ * dΩ

            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((3, 3), (i, j))] += NᵢΘ * ∂²Ψ∂Θ² * NⱼΘ * dΩ
            end

            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)
                Ke[BlockIndex((3, 2), (i, j))] -= NᵢΘ * Nⱼᵖ * dΩ
            end
        end
    end

    # Dead-load traction on the Neumann edge (reference configuration), subtracted from the u residual.
    tn_current = time * tn
    for facet in 1:nfacets(cell)
        if FacetIndex(cellid(cell), facet) in ΓN
            reinit!(fv, cell, facet)
            for qp in 1:getnquadpoints(fv)
                dΓ0 = getdetJdV(fv, qp)
                for i in 1:nu
                    δui = shape_value(fv, qp, i)
                    fe[BlockIndex((1,), (i,))] -= (δui ⋅ tn_current) * dΓ0
                end
            end
        end
    end
    return
end

# Assemble the global tangent K and residual f for the full unknown vector w. Each cell's dofs
# are ordered u, p, Theta, which is used to split w into ue, pe and Θe.
function assemble_global!( K, f,cvu, cvp, cvΘ, fv, dh, mp, w, ΓN, tn, time)
    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)
    ntot = nu + np + nΘ

    fe = BlockedArray(zeros(ntot), [nu, np, nΘ])
    ke = BlockedArray(zeros(ntot, ntot), [nu, np, nΘ], [nu, np, nΘ])

    assembler = start_assemble(K, f)

    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        @assert length(global_dofs) == ntot

        ue = w[global_dofs[1:nu]]
        pe = w[global_dofs[(nu + 1):(nu + np)]]
        Θe = w[global_dofs[(nu + np + 1):end]]

        assemble_element!(
            ke, fe, cell, cvu, cvp, cvΘ, fv,
            mp, ue, pe, Θe, ΓN, tn, time
        )
        assemble!(assembler, global_dofs, ke, fe)
    end
    return
end

# --- FESolvers problem definition ---
# Stores the converged solution vector and time of every load step.
mutable struct CookPost
    solutions::Vector{Vector{Float64}}
    times::Vector{Float64}
end
CookPost() = CookPost(Vector{Float64}[], Float64[])

# Model definition: dof handler, constraints, material, traction facets ΓN and full traction tn.
struct CookModel{DH, CH, FS}
    dh::DH
    ch::CH
    material::NeoHookean
    ΓN::FS
    tn::FVec{2, Float64}
end

# Work buffers: cell/facet values, tangent K, residual r, unknowns u and current time.
struct CookBuffer{CVU, CVP, CVΘ, FV, KT, T}
    cvu::CVU
    cvp::CVP
    cvΘ::CVΘ
    fv::FV
    K::KT
    r::Vector{T}
    u::Vector{T}
    time::Vector{T}
end

# Allocate the buffers. The unknowns start at the undeformed state: u = 0, p = 0 and
# Theta = 1 (Theta = 0 would make ln Theta undefined).
function build_buffer(model::CookModel)
    cvu, cvp, cvΘ, fv = create_values()
    K = allocate_matrix(model.dh)
    nd = ndofs(model.dh)
    r = zeros(nd)
    u = zeros(nd)

    Θ_dof_range = dof_range(model.dh, :Θ)
    for cell in CellIterator(model.dh)
        gdofs = celldofs(cell)
        for d in gdofs[Θ_dof_range]
            u[d] = 1.0
        end
    end

    return CookBuffer(cvu, cvp, cvΘ, fv, K, r, u, [0.0])
end

# Problem passed to FESolvers: model definition, work buffers and post-processing storage.
struct CookProblem{PD, PB, PP}
    def::PD
    buf::PB
    post::PP
end

function build_problem(def::CookModel)
    return CookProblem(def, build_buffer(def), CookPost())
end

# FESolvers interface: access to unknowns, residual and Jacobian.
FESolvers.getunknowns(p::CookProblem) = p.buf.u
FESolvers.getresidual(p::CookProblem) = p.buf.r
FESolvers.getjacobian(p::CookProblem) = p.buf.K

# New load step: update the time (load factor) and apply the Dirichlet values to u.
function FESolvers.update_to_next_step!(p::CookProblem, time)
    p.buf.time .= time
    Ferrite.update!(p.def.ch, time)
    return apply!(p.buf.u, p.def.ch)
end

# Newton update: add the increment (zero on constrained dofs), then reassemble K and r
# and zero the constrained rows and columns.
function FESolvers.update_problem!(p::CookProblem, Δu, _)
    if !isnothing(Δu)
        apply_zero!(Δu, p.def.ch)
        p.buf.u .+= Δu
    end
    assemble_global!(
        p.buf.K, p.buf.r,
        p.buf.cvu, p.buf.cvp, p.buf.cvΘ, p.buf.fv,
        p.def.dh, p.def.material, p.buf.u,
        p.def.ΓN, p.def.tn, p.buf.time[1]
    )
    return apply_zero!(p.buf.K, p.buf.r, p.def.ch)
end

# Convergence measure: norm of the residual on the free dofs.
function FESolvers.calculate_convergence_measure(p::CookProblem, args...)
    return norm(FESolvers.getresidual(p)[Ferrite.free_dofs(p.def.ch)])
end

# After each converged step, store the solution and time.
function FESolvers.postprocess!(p::CookProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    push!(p.post.times, p.buf.time[1])
    return println("Time step $(length(p.post.times)) completed, t = $(p.buf.time[1])")
end

FESolvers.handle_converged!(::CookProblem) = nothing

# --- Solver (plane strain) ---
# Vertical traction tn = (0, 40) N/mm^2 at t = 1; num_steps equal steps from t = 0 to 1.
mp = NeoHookean(μ, κ)

dh = create_dofhandler(grid)
ch = create_bc(dh)

ΓN = getfacetset(grid, "traction")
tn = FVec{2}((0.0, traction_value))

def = CookModel(dh, ch, mp, ΓN, tn)
problem = build_problem(def)

solver = QuasiStaticSolver(
    NewtonSolver(; tolerance = 1.0e-6, maxiter = 30),
    FixedTimeStepper(; num_steps = num_steps, Δt = 1.0 / num_steps, t_start = 0.0)
)

solve_problem!(problem, solver)

# --- Post-processing (plane strain) ---
# Global [u1, u2] dofs of point A, found with a temporary constraint handler.
ch_A = ConstraintHandler(dh)
add!(ch_A, Dirichlet(:u, getnodeset(grid, "pointA"), (x, t) -> [0.0, 0.0], [1, 2]))
close!(ch_A)
pointA_dofs = ch_A.prescribed_dofs

numStored = length(problem.post.times)
u2_A_strain = zeros(numStored)
for step in 1:numStored
    u = problem.post.solutions[step]
    u2_A_strain[step] = u[pointA_dofs[2]]
end

# Load at each stored step f = t * traction_value; prepend the unloaded state if t = 0 was not stored.
f_strain = traction_value .* problem.post.times
if f_strain[1] > 0.0
    f_strain = vcat(0.0, f_strain)
    u2_A_strain = vcat(0.0, u2_A_strain)
end

# =====================================================================
# Plane stress: displacement-only formulation with S33 = 0 at each Gauss point.
# Same strain energy, written in J: Psi = mu/2 (I1bar - 3) + kappa/4 (J^2 - 1 - 2 ln J).
# =====================================================================

# --- Material model ---
struct NeoHookeanPS
    μ::Float64
    κ::Float64
end

# Strain energy for a 3D deformation gradient F, with I1bar = J^(-2/3) tr(F^T F).
function Ψ_ps(F::Tensor{2, 3}, mp::NeoHookeanPS)
    J = det(F)
    Ī₁ = J^(-2 / 3) * tr(tdot(F))
    return mp.μ / 2.0 * (Ī₁ - 3.0) + mp.κ / 4.0 * (J^2 - 1.0 - 2.0 * log(J))
end

# Returns P = dPsi/dF and A = d2Psi/dF2 by automatic differentiation.
function constitutive_driver_ps(F, mp::NeoHookeanPS)
    ∂²Ψ∂F², ∂Ψ∂F = Tensors.hessian(y -> Ψ_ps(y, mp), F, :all)
    return ∂Ψ∂F, ∂²Ψ∂F²
end

# Build the 3D deformation gradient from the 2D in-plane F2d and the thickness stretch λ3.
function F3d_ps(F2d, λ3::T) where {T}
    return Tensor{2, 3, T}((i, j) -> (i <= 2 && j <= 2) ? T(F2d[i, j]) : (i == j == 3 ? λ3 : zero(T)))
end

# Embed a 2D shape-function gradient in 3D (zero out-of-plane components).
grad3d(∇N2d) = Tensor{2, 3, Float64}((i, j) -> (i <= 2 && j <= 2) ? ∇N2d[i, j] : 0.0)

# Solve P33(λ3) = 0 (equivalent to S33 = 0) for the thickness stretch with Newton's method
# (Roots.jl, derivative by ForwardDiff). Returns λ3.
function solve_lambda3_ps(F2d, mp::NeoHookeanPS; tol = 1.0e-10, maxit = 25)
    # Start from the incompressible guess λ3 = 1 / det(F2d).
    λ3₀ = inv(det(F2d))
    residual(λ3) = Tensors.gradient(y -> Ψ_ps(y, mp), F3d_ps(F2d, λ3))[3, 3]
    jacobian(λ3) = ForwardDiff.derivative(residual, λ3)
    return find_zero((residual, jacobian), λ3₀, Roots.Newton(); xatol = tol, maxiters = maxit)
end

# --- FE setup ---
# Bilinear 2D displacement with 2x2 Gauss points. Returns (cell values, facet values).
function create_values_ps()
    ip = Lagrange{RefQuadrilateral, 1}()^2
    qr = QuadratureRule{RefQuadrilateral}(2)
    qr_face = FacetQuadratureRule{RefQuadrilateral}(2)
    return CellValues(qr, ip), FacetValues(qr_face, ip)
end

# DofHandler with a single 2D displacement field :u.
function create_dofhandler_ps(grid)
    dh = DofHandler(grid)
    add!(dh, :u, Lagrange{RefQuadrilateral, 1}()^2)
    close!(dh)
    return dh
end

# --- Boundary conditions ---
# Clamp both displacement components on the left edge.
function create_bc_ps(dh)
    ch = ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "clamped"), (x, t) -> [0.0, 0.0], [1, 2]))
    close!(ch)
    return ch
end

# --- Assembly ---
# Element residual ge and plane-stress tangent ke for displacements ue under the traction
# tn_current on the facets in ΓN.
function assemble_element_ps!(ke, ge, cell, cv, fv, mp, ue, ΓN, tn_current)
    reinit!(cv, cell)
    fill!(ke, 0.0)
    fill!(ge, 0.0)
    ndofs = getnbasefunctions(cv)

    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)
        ∇u2d = function_gradient(cv, qp, ue)
        F2d = one(∇u2d) + ∇u2d

        λ3 = solve_lambda3_ps(F2d, mp)
        F = F3d_ps(F2d, λ3)

        P, A = constitutive_driver_ps(F, mp)

        # Consistent plane-stress tangent: eliminate dF33 using dP33 = 0,
        #   A_ps_ijkl = A_ijkl - A_ij33 A_33kl / A_3333 for in-plane indices.
        A_ps = Tensor{4, 3, Float64}((i, j, k, l) ->
            (i <= 2 && j <= 2 && k <= 2 && l <= 2) ?
            A[i, j, k, l] - A[i, j, 3, 3] * A[3, 3, k, l] / A[3, 3, 3, 3] : 0.0)

        for i in 1:ndofs
            ∇δui = grad3d(shape_gradient(cv, qp, i))
            ge[i] += (∇δui ⊡ P) * dΩ
            ∇δuiA = ∇δui ⊡ A_ps
            for j in 1:ndofs
                ∇δuj = grad3d(shape_gradient(cv, qp, j))
                ke[i, j] += (∇δuiA ⊡ ∇δuj) * dΩ
            end
        end
    end

    # Dead-load traction on the loaded edge, subtracted from the residual.
    for facet in 1:nfacets(cell)
        if FacetIndex(cellid(cell), facet) in ΓN
            reinit!(fv, cell, facet)
            for qp in 1:getnquadpoints(fv)
                dΓ0 = getdetJdV(fv, qp)
                for i in 1:ndofs
                    δui = shape_value(fv, qp, i)
                    ge[i] -= (δui ⋅ tn_current) * dΓ0
                end
            end
        end
    end
    return
end

# Assemble the global tangent K and residual g for the displacement vector u.
function assemble_global_ps!(K, g, dh, cv, fv, mp, u, ΓN, tn_current)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    ge = zeros(n)
    assembler = start_assemble(K, g)
    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        ue = u[global_dofs]
        assemble_element_ps!(ke, ge, cell, cv, fv, mp, ue, ΓN, tn_current)
        assemble!(assembler, global_dofs, ke, ge)
    end
    return
end

# --- Solver (plane stress) ---
# Incremental Newton solve: the load is raised to traction_value in num_steps equal steps.
# Returns the load at each step (starting at 0) and the u2 displacement of point A.
function solve_plane_stress(grid, mp, traction_value, num_steps;
                            NEWTON_TOL = 1.0e-6, NEWTON_MAXITER = 30)
    dh = create_dofhandler_ps(grid)
    ch = create_bc_ps(dh)
    cv, fv = create_values_ps()
    ΓN = getfacetset(grid, "traction")

    # Global [u1, u2] dofs of point A.
    ch_A = ConstraintHandler(dh)
    add!(ch_A, Dirichlet(:u, getnodeset(grid, "pointA"), (x, t) -> [0.0, 0.0], [1, 2]))
    close!(ch_A)
    dofs_A = ch_A.prescribed_dofs

    # un: converged solution of the previous step; Δu: increment within the current step.
    nd = ndofs(dh)
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    K = allocate_matrix(dh)
    g = zeros(nd)

    f_curve = zeros(num_steps + 1)
    u2A = zeros(num_steps + 1)

    apply!(un, ch)
    for step in 1:num_steps
        f = traction_value * step / num_steps
        tn_current = FVec{2}((0.0, f))
        println("\n=== Plane stress: step $step / $num_steps, f = $f ===")

        Δu .= 0.0
        newton_itr = 0
        while true
            u .= un .+ Δu
            apply!(u, ch)
            assemble_global_ps!(K, g, dh, cv, fv, mp, u, ΓN, tn_current)
            normg = norm(g[Ferrite.free_dofs(ch)])
            println("  Newton iteration $newton_itr: residual = $normg")
            if normg < NEWTON_TOL
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Plane stress: Newton failed to converge at f = $f")
            end
            apply_zero!(K, g, ch)
            ΔΔu = K \ g
            apply_zero!(ΔΔu, ch)
            Δu .-= ΔΔu
            newton_itr += 1
        end
        un .= u

        f_curve[step + 1] = f
        u2A[step + 1] = u[dofs_A[2]]
    end
    return f_curve, u2A
end

mp_ps = NeoHookeanPS(μ, κ)
f_stress, u2_A_stress = solve_plane_stress(grid, mp_ps, traction_value, num_steps)

# =====================================================================
# Reference data and error
# =====================================================================

# Digitized reference: u2 of point A (mm) at loads f = 0, 1, ..., 40 N/mm^2.
f_ref = collect(0.0:1.0:40.0)

# Plane stress reference.
u2_stress = [0.00, 1.61, 3.11, 4.55, 5.84, 7.04, 8.16, 9.18, 10.13, 11.03,
             11.86, 12.65, 13.39, 14.07, 14.75, 15.34, 15.95, 16.54, 17.08, 17.58,
             18.10, 18.59, 19.05, 19.51, 19.96, 20.40, 20.84, 21.23, 21.65, 22.06,
             22.44, 22.83, 23.24, 23.61, 23.98, 24.35, 24.74, 25.07, 25.44, 25.80,
             26.12]

# Plane strain reference.
u2_strain = [0.00, 1.18, 2.48, 3.65, 4.74, 5.77, 6.74, 7.66, 8.52, 9.35,
             10.13, 10.88, 11.59, 12.27, 12.92, 13.54, 14.14, 14.71, 15.27, 15.80,
             16.32, 16.82, 17.30, 17.77, 18.22, 18.66, 19.09, 19.51, 19.92, 20.32,
             20.71, 21.10, 21.47, 21.84, 22.21, 22.57, 22.92, 23.27, 23.61, 23.95,
             24.29]

# Piecewise-linear interpolation of y(x) at the points xq (x sorted, linear extrapolation outside).
function interp_linear(xq, x, y)
    return [begin
        k = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
        y[k] + (y[k+1] - y[k]) * (xi - x[k]) / (x[k+1] - x[k])
    end for xi in xq]
end
# Root-mean-square error between two equal-length vectors.
rmse(a, b) = sqrt(sum(abs2, a .- b) / length(a))

# RMSE of each FerriteHyperelastic curve against its reference, using only reference loads
# inside the simulated load range.
mask_strain = f_ref .<= maximum(f_strain)
mask_stress = f_ref .<= maximum(f_stress)
err_strain = rmse(interp_linear(f_ref[mask_strain], f_strain, u2_A_strain), u2_strain[mask_strain])
err_stress = rmse(interp_linear(f_ref[mask_stress], f_stress, u2_A_stress), u2_stress[mask_stress])
@printf("Plane strain: RMSE = %.4e\n", err_strain)
@printf("Plane stress: RMSE = %.4e\n", err_stress)

# =====================================================================
# Plot: u2 of point A versus load, plane strain and plane stress
# =====================================================================

# Colours: blue for plane strain, red for plane stress (fill and marker edge).
c_strain = RGB(0.15, 0.35, 1.0)
c_strain_edge = colorant"navy"
c_stress = RGB(0.9, 0.15, 0.15)
c_stress_edge = colorant"darkred"
fmt(x) = @sprintf("%g", x)
rm_strain = @sprintf("%.2f", err_strain)
rm_stress = @sprintf("%.2f", err_stress)

# Draw shaded "ball" markers: a filled circle plus a small white highlight at its upper left.
function balls!(ax, x, y, col, edge)
    scatter!(ax, x, y, color=col, strokecolor=edge, strokewidth=0.8, markersize=13)
    scatter!(ax, x, y, color=(:white, 0.8), strokewidth=0, markersize=4,
             marker_offset=Vec2f(-2.5, 2.5))
end
# Matching legend entry for the ball markers.
ball_element(col, edge) =
    [MarkerElement(marker=:circle, color=col, strokecolor=edge, strokewidth=0.8, markersize=13,
                   points=Point2f[(0.5, 0.5)]),
     MarkerElement(marker=:circle, color=(:white, 0.8), strokewidth=0, markersize=4,
                   points=Point2f[(0.42, 0.62)])]

# Axis with the same default grid and size as Figures 3a-3c.
fig = Figure(size=(900, 750), fontsize=22, backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=650, height=480,
          xlabel=L"f\ [\mathrm{N}/\mathrm{mm}^2]", ylabel=L"u_2^A\ [\mathrm{mm}]",
          xlabelsize=24, ylabelsize=24, xticklabelsize=20, yticklabelsize=20,
          xticks=0:8:40, yticks=0:4:28)

limits!(ax, 0, 42, 0, 28)

# FerriteHyperelastic results as solid lines, drawn first; reference points on top.
lines!(ax, f_strain, u2_A_strain, color=c_strain, linewidth=3)
lines!(ax, f_stress, u2_A_stress, color=c_stress, linewidth=3)
balls!(ax, f_ref, u2_strain, c_strain, c_strain_edge)
balls!(ax, f_ref, u2_stress, c_stress, c_stress_edge)

# One framed legend at the top left: the material parameters as title, colour patches for the
# two cases with their RMSE, then the marker / line styles for reference and FerriteHyperelastic.
axislegend(ax,
    [PolyElement(color=c_strain),
     PolyElement(color=c_stress),
     ball_element(:gray60, :black),
     LineElement(color=:black, linewidth=3)],
    [L"\mathrm{Plane\ strain},\ \mathrm{RMSE} = %$(rm_strain)",
     L"\mathrm{Plane\ stress},\ \mathrm{RMSE} = %$(rm_stress)",
     L"\mathrm{Ahmadi\ et\ al.}",
     L"\mathrm{FerriteHyperelastic}"],
    L"\mu = %$(fmt(μ))\ \mathrm{MPa},\ \nu = %$(fmt(ν))",
    titlefont=:regular, titlesize=18, titlehalign=:left,
    position=:lt, labelsize=18, rowgap=2,
    framevisible=true, framecolor=:black, framewidth=1.0,
    backgroundcolor=:white,
    padding=(8, 8, 6, 6),
    margin=(8, 8, 8, 8))

# A caption label "(d) Cook's membrane" below the axis can be added here if needed.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as svg, pdf and png (4x resolution) under assets/paper_figures.
Fig_case = "Figure_3d"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
