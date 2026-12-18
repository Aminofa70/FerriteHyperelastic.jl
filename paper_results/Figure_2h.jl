# Figure 2h: deformed state of Cook's membrane (plane strain, nearly incompressible).
# From the paper "FerriteHyperelastic: A Julia Package for Finite Element Analysis
# of Hyperelastic Materials".
#
# - Geometry/mesh: Cook's membrane with corners (0,0), (48,44), (48,60), (0,44) mm,
#   32 x 32 bilinear quadrilaterals (setup shown in Figure 2g).
# - Formulation: plane-strain three-field (u-p-Θ) mixed formulation with Q1 displacement and
#   element-wise constant (P0) pressure p and dilatation Θ.
# - Material: nearly incompressible Neo-Hookean, μ = 80.1938 MPa, ν = 0.4999, with the
#   bulk modulus κ computed from μ and ν.
# - Boundary conditions: left edge (x = 0) clamped; right edge (x = 48) loaded by a vertical
#   dead-load traction of 40 N/mm², ramped linearly in time.
# - Solver: FESolvers quasi-static Newton–Raphson, 40 fixed load steps.
# - Output: undeformed mesh outline and final deformed mesh coloured by |u|; saved as
#   Figure_2h SVG, PDF and PNG in assets/paper_figures/.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.Printf
using FerriteHyperelastic.BlockArrays
using FerriteHyperelastic.LinearAlgebra
using FerriteHyperelastic.FESolvers
using FerriteHyperelastic.ForwardDiff
using FerriteHyperelastic.Roots

# Use the vector (Cairo) backend and LaTeX-style fonts for publication output.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# Short alias for Ferrite's tensor vector type.
const FVec = Ferrite.Vec

# --- Mesh ---
# Build the Cook's membrane grid with nx x ny quadrilaterals. Adds the facet sets "clamped"
# (x = 0) and "traction" (x = 48) and the node set "pointA" (48, 60). Returns the grid.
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

# --- Material and load parameters ---
# Shear modulus μ [MPa], Poisson's ratio ν, and bulk modulus κ = 2 μ (1 + ν) / (3 (1 - 2ν)).
μ = 80.1938
ν = 0.4999
κ = 2.0 * μ * (1.0 + ν) / (3.0 * (1.0 - 2.0 * ν))

# Final traction 40 N/mm² applied in 40 steps, so the load increases by 1 N/mm² per step.
traction_value = 40.0
num_steps = 40

# --- Material model ---
# Nearly incompressible Neo-Hookean parameters: shear modulus μ and bulk modulus κ.
struct NeoHookean
    μ::Float64
    κ::Float64
end

# --- FE setup ---
# Q1 vector interpolation for u, P0 (one value per element) for p and Θ, 2x2 Gauss
# quadrature on cells and 2-point quadrature on facets. Returns (cvu, cvp, cvΘ, fv).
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

# DofHandler with fields :u (2D displacement), :p (pressure) and :Θ (dilatation).
# The field order fixes the dof order within each cell: u, then p, then Θ.
function create_dofhandler(grid)
    dh = DofHandler(grid)
    add!(dh, :u, Lagrange{RefQuadrilateral, 1}()^2)
    add!(dh, :p, DiscontinuousLagrange{RefQuadrilateral, 0}())
    add!(dh, :Θ, DiscontinuousLagrange{RefQuadrilateral, 0}())
    close!(dh)
    return dh
end

# --- Boundary conditions ---
# Clamp both displacement components on the left edge (x = 0).
function create_bc(dh)
    ch = ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "clamped"), (x, t) -> [0.0, 0.0], [1, 2]))
    close!(ch)
    return ch
end

# Three-field energy density for the 3D deformation gradient F3d, dilatation Θ and pressure p:
#   Psi = μ/2 (I1_bar - 3) + κ/4 (Θ^2 - 1 - 2 ln Θ) + p (J - Θ),
# where I1_bar = tr(C_bar) with C_bar = F_bar^T F_bar and F_bar = J^(-1/3) F (isochoric part).
function Ψ(F3d::Tensor{2, 3}, Θ::Number, p_field::Number, mp::NeoHookean)
    μ_val, κ_val = mp.μ, mp.κ
    J = det(F3d)

    F̃ = J^(-1 / 3) * F3d
    C̃ = tdot(F̃)
    Ī₁ = tr(C̃)

    Ψiso = μ_val / 2.0 * (Ī₁ - 3.0)
    Ψvol = κ_val / 4.0 * (Θ^2 - 1.0 - 2.0 * log(Θ))
    # Lagrange-multiplier term enforcing J = Θ.
    Ψcoup = p_field * (J - Θ)

    return Ψiso + Ψvol + Ψcoup
end

# Derivatives of Psi. The F-derivatives (first Piola–Kirchhoff stress dPsi/dF and its
# tangent) come from automatic differentiation; the Θ-derivatives are written by hand:
#   dPsi/dΘ = κ/2 (Θ - 1/Θ) - p,   d2Psi/dΘ2 = κ/2 (1 + 1/Θ^2).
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
# Element tangent Ke and residual fe (block-structured as u, p, Θ) for element unknowns
# ue, pe, Θe. Residuals:
#   u: ∫ grad(N_i) : dPsi/dF dΩ - ∫ N_i . t dΓ
#   p: ∫ N_i^p (J - Θ) dΩ
#   Θ: ∫ N_i^Θ dPsi/dΘ dΩ
# ΓN is the traction facet set, tn the final traction vector and time the load factor.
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

        # u-equation: residual, u-u stiffness, and the symmetric u-p coupling blocks.
        for i in 1:nu
            # Test-function gradient padded to 3x3 (zero out-of-plane terms).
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

            # Linearised change of J in direction N_i: δJ = J tr(F^-1 grad(N_i)).
            δJ_i = J * tr(Finv ⋅ ∇Nᵢ)
            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)
                Ke[BlockIndex((1, 2), (i, j))] += δJ_i * Nⱼᵖ * dΩ
                Ke[BlockIndex((2, 1), (j, i))] += δJ_i * Nⱼᵖ * dΩ
            end
        end

        # p-equation: residual (J - Θ) and the p-Θ coupling (d/dΘ of (J - Θ) = -1).
        for i in 1:np
            Nᵢᵖ = shape_value(cvp, qp, i)
            fe[BlockIndex((2,), (i,))] += Nᵢᵖ * (J - Θ̂) * dΩ

            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((2, 3), (i, j))] -= Nᵢᵖ * NⱼΘ * dΩ
            end
        end

        # Θ-equation: residual dPsi/dΘ, Θ-Θ stiffness, and the Θ-p coupling (-1).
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

    # Dead-load traction on the Neumann boundary: the traction is scaled by the load
    # factor time and integrated over the reference facet; it does not change Ke.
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

# Assemble the global tangent K and residual f for the global unknown vector w.
# Each cell's dofs are split into u, p and Θ parts using the field order u, p, Θ.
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
# Storage for the converged unknown vector and time of every step.
mutable struct CookPost
    solutions::Vector{Vector{Float64}}
    times::Vector{Float64}
end
CookPost() = CookPost(Vector{Float64}[], Float64[])

# Model definition: DofHandler, constraints, material, traction facet set ΓN and final traction tn.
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

# Allocate the buffers. Displacements and pressures start at 0; the dilatation Θ starts
# at 1 (undeformed state), which also keeps log(Θ) in Psi finite.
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

# Start of a new step: update the time (load factor) and apply the Dirichlet values to u.
function FESolvers.update_to_next_step!(p::CookProblem, time)
    p.buf.time .= time
    Ferrite.update!(p.def.ch, time)
    return apply!(p.buf.u, p.def.ch)
end

# Newton iteration: add the increment Δu (zeroed on constrained dofs), then reassemble
# K and r at the current time and zero the constrained rows/columns.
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

# Convergence measure: norm of the residual on the free dofs only.
function FESolvers.calculate_convergence_measure(p::CookProblem, args...)
    return norm(FESolvers.getresidual(p)[Ferrite.free_dofs(p.def.ch)])
end

# After each converged step, store a copy of the unknowns and the time.
function FESolvers.postprocess!(p::CookProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    push!(p.post.times, p.buf.time[1])
    return println("Time step $(length(p.post.times)) completed, t = $(p.buf.time[1])")
end

FESolvers.handle_converged!(::CookProblem) = nothing

# --- Solver ---
# Build the model with a vertical (+y) traction on the right edge and solve with
# Newton–Raphson over num_steps equal steps of t from 0 to 1.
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

# --- Post-processing ---
# Comodo faces F and vertices V of the undeformed mesh, for plotting.
F, V = FerriteToComodo(grid)

# Extract the nodal displacement field :u from every stored step. Returns, per step, the
# nodal displacement vectors UT, their magnitudes UT_mag, and the maximum magnitude ut_mag_max.
function extract_solution(prob, grid)
    disp = prob.post.solutions
    numSteps = length(prob.post.times)
    dh = create_dofhandler(grid)

    UT = Vector{Vector{Point{2, Float64}}}(undef, numSteps)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps)
    ut_mag_max = zeros(Float64, numSteps)

    for step in 1:numSteps
        U = disp[step]
        u_nodes = evaluate_at_grid_nodes(dh, U, :u)
        n_nodes = length(u_nodes)
        ux = [u_nodes[j][1] for j in 1:n_nodes]
        uy = [u_nodes[j][2] for j in 1:n_nodes]
        disp_points = [Point{2, Float64}(ux[j], uy[j]) for j in 1:n_nodes]
        UT[step] = disp_points
        UT_mag[step] = [sqrt(ux[j]^2 + uy[j]^2) for j in 1:n_nodes]
        ut_mag_max[step] = maximum(UT_mag[step])
    end
    return UT, UT_mag, ut_mag_max
end

UT, UT_mag, ut_mag_max = extract_solution(problem, grid)

numInc = length(UT)
scale = 1.0

# Undeformed nodes VV and final deformed nodes V_def (2D, displacement scale factor 1).
VV = [Point{2, Float64}(e[1], e[2]) for e in V]
V_def = VV .+ scale .* UT[end]
u_mag = UT_mag[end]

# Axis limits: at least the Figure 2g window, widened with a margin if the deformed
# shape extends beyond it. The axis height keeps a 1:1 data aspect ratio.
xmin = min(-8.0, minimum(p[1] for p in V_def) - 2.0)
xmax = max(63.0, maximum(p[1] for p in V_def) + 2.0)
ymin = -5.0
ymax = max(66.0, maximum(p[2] for p in V_def) + 4.0)

ax_width = 700
ax_height = ax_width * (ymax - ymin) / (xmax - xmin)

# --- Plotting ---
fig = Figure(size=(1000, 1300), fontsize=24, backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=ax_width, height=ax_height,
          xlabel=L"x\ [\mathrm{mm}]", ylabel=L"y\ [\mathrm{mm}]",
          xlabelsize=32, ylabelsize=32,
          xticklabelsize=26, yticklabelsize=26,
          xtickwidth=1.5, ytickwidth=1.5, spinewidth=1.5)
limits!(ax, xmin, xmax, ymin, ymax)

# Undeformed mesh as a thin grey wireframe.
poly!(ax, GeometryBasics.Mesh(VV, F), color=:transparent,
      strokecolor=(:gray50, 0.6), strokewidth=1.2)

# Deformed mesh coloured by |u|, with the element edges on top; the colour range runs
# from 0 to the largest |u| over all steps.
hp = meshplot!(ax, F, V_def;
               color = u_mag, colormap = :balance,
               colorrange = (0, maximum(ut_mag_max)),
               strokecolor = :black, strokewidth = 1.0,
               transparency = false, rasterize = 4)

Colorbar(fig[1, 2], hp.plots[1], label=L"\Vert \mathbf{u} \Vert\ [\mathrm{mm}]",
         labelsize=32, ticklabelsize=26, height=ax_height,
         width=30, ticksize=8, tickwidth=1.5, spinewidth=1.5)

# No caption is drawn (the paper sets it); a "(h) Deformed state" caption Label in a row
# below can be added here if a standalone figure is wanted.
resize_to_layout!(fig)

# --- Save ---
# Write SVG, PDF and a 4x-resolution PNG to assets/paper_figures/, creating the folders if needed.
Fig_case = "Figure_2h"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

fig
