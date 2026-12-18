# Cook's membrane: nearly incompressible neo-Hookean solid with a mixed u-p-Θ formulation

This example solves the classical **Cook's membrane** benchmark, a tapered plate that is clamped on
its left edge and loaded by a vertical shear traction on its right edge. The material is a nearly
incompressible neo-Hookean solid (``\nu = 0.4999``) in **plane strain**.

Standard displacement-only bilinear elements lock severely in this regime, so the problem is
discretized with a three-field **u-p-Θ** mixed formulation (Simo-Taylor-Pister type):

- ``\mathbf{u}``: displacement, continuous bilinear (Q1) interpolation,
- ``p``: pressure (Lagrange multiplier), element-wise constant (P0),
- ``\Theta``: independent volume-change variable, element-wise constant (P0).

The traction is applied as a dead load, ramped linearly in pseudo-time from 0 to 1. The nonlinear
equations are solved with Newton's method using the **FESolvers.jl** package, which drives the
time stepping and Newton iterations through a small set of interface functions that we implement
for our problem type. The result is the deformed membrane coloured by displacement magnitude,
together with the tip displacement at the upper-right corner (point A).

````julia
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.GLMakie.Colors
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.Statistics
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.FESolvers
using FerriteHyperelastic.SparseArrays
using FerriteHyperelastic.BlockArrays

# GLMakie setting
GLMakie.activate!()
GLMakie.closeall()
````

## Geometry and mesh

The membrane is a quadrilateral with corners ``(0,0)``, ``(48,44)``, ``(48,60)`` and ``(0,44)``
(in mm), meshed with `nx × ny` bilinear quadrilaterals. Three sets are defined: the clamped left
edge (``x = 0``), the loaded right edge (``x = 48``) and the node at point A ``(48, 60)`` where the
tip displacement is monitored.

````julia
function create_cook_grid(nx, ny)
    corners = [
        Ferrite.Vec{2}((0.0, 0.0)),
        Ferrite.Vec{2}((48.0, 44.0)),
        Ferrite.Vec{2}((48.0, 60.0)),
        Ferrite.Vec{2}((0.0, 44.0)),
    ]
    grid = generate_grid(Quadrilateral, (nx, ny), corners)
    addfacetset!(grid, "clamped", x -> norm(x[1]) ≈ 0.0)
    addfacetset!(grid, "traction", x -> norm(x[1]) ≈ 48.0)
    addnodeset!(grid, "pointA", x -> x[1] ≈ 48.0 && x[2] ≈ 60.0)
    return grid
end

grid = create_cook_grid(32, 32)
````

## Material parameters

The shear modulus ``\mu`` is given in MPa and the Poisson's ratio is very close to 0.5. The bulk
modulus follows from the linear-elastic relation

```math
\kappa = \frac{2\mu(1+\nu)}{3(1-2\nu)},
```

which becomes very large as ``\nu \to 0.5``. The applied traction magnitude is in N/mm² (MPa).

````julia
μ = 80.1938   # MPa
ν = 0.4999
κ = 2.0 * μ * (1.0 + ν) / (3.0 * (1.0 - 2.0 * ν))

traction_value = 24.0  # N/mm²

struct NeoHookean
    μ::Float64
    κ::Float64
end
````

## Interpolations and FE values

The displacement uses vector-valued bilinear Lagrange shape functions, while pressure and
volume variable are piecewise constant per element (`DiscontinuousLagrange` of order 0).
A 2×2 Gauss rule is used in the cells and a 2-point rule on the facets for the traction integral.

````julia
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
````

## Degrees of freedom and boundary conditions

The three fields are added to one `DofHandler`, so each cell owns the local DOF vector
``[\mathbf{u}_e, p_e, \Theta_e]`` in that order; this ordering is used for the block structure of the
element matrices below. The left edge is clamped in both directions.

````julia
function create_dofhandler(grid)
    dh = DofHandler(grid)
    add!(dh, :u, Lagrange{RefQuadrilateral, 1}()^2)
    add!(dh, :p, DiscontinuousLagrange{RefQuadrilateral, 0}())
    add!(dh, :Θ, DiscontinuousLagrange{RefQuadrilateral, 0}())
    close!(dh)
    return dh
end

function create_bc(dh)
    ch = ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "clamped"), (x, t) -> [0.0, 0.0], [1, 2]))
    close!(ch)
    return ch
end
````

## Mixed strain energy

The energy is split into an isochoric part, a volumetric part written in terms of the independent
variable ``\Theta``, and a Lagrange-multiplier term that enforces ``J = \Theta`` weakly:

```math
\Psi(\mathbf{F}, \Theta, p) = \frac{\mu}{2}\left(\bar{I}_1 - 3\right)
  + \frac{\kappa}{4}\left(\Theta^2 - 1 - 2\ln\Theta\right)
  + p\,(J - \Theta),
```

where ``J = \det\mathbf{F}``, ``\bar{\mathbf{F}} = J^{-1/3}\mathbf{F}`` and
``\bar{I}_1 = \mathrm{tr}(\bar{\mathbf{F}}^T\bar{\mathbf{F}})``. The function works with the full
3D deformation gradient, which for plane strain has ``F_{33} = 1``.

````julia
function Ψ(F3d::Tensor{2, 3}, Θ::Number, p_field::Number, mp::NeoHookean)
    μ_val, κ_val = mp.μ, mp.κ
    J = det(F3d)

    # Isochoric deformation gradient
    F̃ = J^(-1 / 3) * F3d
    C̃ = tdot(F̃)
    Ī₁ = tr(C̃)

    # ψ_iso = μ/2 (Ī₁ - 3)
    Ψiso = μ_val / 2.0 * (Ī₁ - 3.0)
    # U(Θ) = κ/4 (Θ² - 1 - 2 ln Θ)
    Ψvol = κ_val / 4.0 * (Θ^2 - 1.0 - 2.0 * log(Θ))
    # p(J - Θ)
    Ψcoup = p_field * (J - Θ)

    return Ψiso + Ψvol + Ψcoup
end
````

## Constitutive driver

The first Piola-Kirchhoff stress ``\mathbf{P} = \partial\Psi/\partial\mathbf{F}`` and its tangent
``\partial^2\Psi/\partial\mathbf{F}^2`` are obtained by automatic differentiation
(`Tensors.hessian`). The derivatives with respect to ``\Theta`` are simple enough to write by hand:

```math
\frac{\partial\Psi}{\partial\Theta} = \frac{\kappa}{2}\left(\Theta - \frac{1}{\Theta}\right) - p,
\qquad
\frac{\partial^2\Psi}{\partial\Theta^2} = \frac{\kappa}{2}\left(1 + \frac{1}{\Theta^2}\right).
```

````julia
function constitutive_driver(F3d, Θ, p_field, mp::NeoHookean)
    ∂²Ψ∂F², ∂Ψ∂F = Tensors.hessian(
        y -> Ψ(y, Θ, p_field, mp), F3d, :all
    )

    κ_val = mp.κ
    ∂Ψ∂Θ = κ_val / 2.0 * (Θ - 1.0 / Θ) - p_field
    ∂²Ψ∂Θ² = κ_val / 2.0 * (1.0 + 1.0 / (Θ^2))

    return ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ²
end
````

## Element assembly

The element residual and tangent are stored in `BlockedArray`s with blocks ``(u, p, \Theta)``.
At each quadrature point the 2D displacement gradient is embedded in a 3D deformation gradient
(plane strain). The three residual equations are

```math
\begin{aligned}
r_u &= \int_{\Omega_0} \nabla\delta\mathbf{u} : \frac{\partial\Psi}{\partial\mathbf{F}}\,\mathrm{d}\Omega
      - \int_{\Gamma_N} \delta\mathbf{u}\cdot \bar{\mathbf{t}}\,\mathrm{d}\Gamma, \\
r_p &= \int_{\Omega_0} \delta p\,(J - \Theta)\,\mathrm{d}\Omega, \\
r_\Theta &= \int_{\Omega_0} \delta\Theta\,\frac{\partial\Psi}{\partial\Theta}\,\mathrm{d}\Omega .
\end{aligned}
```

The ``u``-``p`` coupling block uses the linearization of the Jacobian,
``\delta J = J\,\mathrm{tr}(\mathbf{F}^{-1}\nabla\delta\mathbf{u})``, and the ``p``-``\Theta``
coupling blocks are ``-\int \delta p\,\delta\Theta\,\mathrm{d}\Omega``. The traction
``\bar{\mathbf{t}} = t\,\mathbf{t}_n`` is a dead load scaled by the pseudo-time ``t``.

````julia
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

    # ---- Volume integration ----
    for qp in 1:getnquadpoints(cvu)
        dΩ = getdetJdV(cvu, qp)

        # 2D gradient → 3D (plane strain: F33 = 1)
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

        # Block 1 — u-equation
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

        # Block 2 — p-equation
        for i in 1:np
            Nᵢᵖ = shape_value(cvp, qp, i)
            fe[BlockIndex((2,), (i,))] += Nᵢᵖ * (J - Θ̂) * dΩ

            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((2, 3), (i, j))] -= Nᵢᵖ * NⱼΘ * dΩ
            end
        end

        # Block 3 — Θ-equation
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

    # ---- Dead load traction on Neumann boundary ----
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
````

## Global assembly

Loop over all cells, split the cell's DOF vector into its displacement, pressure and volume parts,
compute the element contributions and assemble them into the global sparse tangent `K` and
residual `f`.

````julia
function assemble_global!(
        K::SparseMatrixCSC, f,
        cvu, cvp, cvΘ, fv, dh, mp, w, ΓN, tn, time
    )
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
````

## Problem definition for FESolvers.jl

FESolvers.jl separates the *solver* (time stepping and Newton iterations) from the *problem*
(assembly, boundary conditions, storage). The user defines a problem type and overloads a few
interface functions for it. Here the problem is split into three parts:

- a post-processing container that stores the converged solution and time of each step,
- a model definition holding the immutable data (DofHandler, constraints, material, traction),
- a buffer holding everything that changes during the solve (FE values, tangent matrix,
  residual, unknowns and the current time).

````julia
mutable struct CookPost
    solutions::Vector{Vector{Float64}}
    times::Vector{Float64}
end
CookPost() = CookPost(Vector{Float64}[], Float64[])

struct CookModel{DH, CH, FS}
    dh::DH
    ch::CH
    material::NeoHookean
    ΓN::FS
    tn::Ferrite.Vec{2, Float64}
end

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
````

The buffer allocates the sparse tangent with the correct sparsity pattern and zero vectors for
residual and unknowns. The volume variable ``\Theta`` is initialized to 1 (undeformed state,
``J = 1``); starting from ``\Theta = 0`` would make ``\ln\Theta`` undefined.

````julia
function build_buffer(model::CookModel)
    cvu, cvp, cvΘ, fv = create_values()
    K = allocate_matrix(model.dh)
    nd = ndofs(model.dh)
    r = zeros(nd)
    u = zeros(nd)

    # Initialize Θ DOFs to 1.0
    Θ_dof_range = dof_range(model.dh, :Θ)
    for cell in CellIterator(model.dh)
        gdofs = celldofs(cell)
        for d in gdofs[Θ_dof_range]
            u[d] = 1.0
        end
    end

    return CookBuffer(cvu, cvp, cvΘ, fv, K, r, u, [0.0])
end

struct CookProblem{PD, PB, PP}
    def::PD
    buf::PB
    post::PP
end

function build_problem(def::CookModel)
    return CookProblem(def, build_buffer(def), CookPost())
end
````

### FESolvers interface functions

The solver accesses the unknowns ``\mathbf{x}``, residual ``\mathbf{r}`` and Jacobian
``\mathbf{K}`` through `getunknowns`, `getresidual` and `getjacobian`.

````julia
FESolvers.getunknowns(p::CookProblem) = p.buf.u
FESolvers.getresidual(p::CookProblem) = p.buf.r
FESolvers.getjacobian(p::CookProblem) = p.buf.K
````

`update_to_next_step!` is called at the start of every time step: it stores the new time,
evaluates the Dirichlet conditions at that time and writes the prescribed values into the
unknowns.

````julia
function FESolvers.update_to_next_step!(p::CookProblem, time)
    p.buf.time .= time
    Ferrite.update!(p.def.ch, time)
    return apply!(p.buf.u, p.def.ch)
end
````

`update_problem!` is called by the Newton solver with the increment ``\Delta\mathbf{u}``
(or `nothing` on the first call of a step). The increment is zeroed at constrained DOFs,
added to the unknowns, and then the tangent and residual are reassembled; `apply_zero!`
imposes homogeneous constraints on the linear system since the prescribed values are
already contained in `u`.

````julia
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
````

Convergence is measured as the norm of the residual restricted to the free DOFs.

````julia
function FESolvers.calculate_convergence_measure(p::CookProblem, args...)
    return norm(FESolvers.getresidual(p)[free_dofs(p.def.ch)])
end
````

`postprocess!` is called once for the initial state and after every converged step; here it
stores a copy of the solution and the current time. `handle_converged!` needs no action.

````julia
function FESolvers.postprocess!(p::CookProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    push!(p.post.times, p.buf.time[1])
    return println("Time step $(length(p.post.times)) completed, t = $(p.buf.time[1])")
end

FESolvers.handle_converged!(::CookProblem) = nothing
````

## Set up and solve

The traction vector ``\mathbf{t}_n = (0, 24)`` N/mm² acts on the right edge. The
`QuasiStaticSolver` combines a `NewtonSolver` (tolerance ``10^{-6}`` on the residual norm, at
most 30 iterations) with a `FixedTimeStepper` taking 10 steps of ``\Delta t = 0.1``, so the
load is ramped from 0 to its full value at ``t = 1``.

````julia
mp = NeoHookean(μ, κ)

dh = create_dofhandler(grid)
ch = create_bc(dh)

ΓN = getfacetset(grid, "traction")
tn = Ferrite.Vec{2}((0.0, traction_value))

def = CookModel(dh, ch, mp, ΓN, tn)
problem = build_problem(def)

solver = QuasiStaticSolver(
    NewtonSolver(; tolerance = 1.0e-6, maxiter = 30),
    FixedTimeStepper(; num_steps = 10, Δt = 0.1, t_start = 0.0)
)

solve_problem!(problem, solver)
````

## Tip displacement at point A

To find the global DOFs of the node at point A, a temporary `ConstraintHandler` is built on that
node set; its `prescribed_dofs` are exactly the two displacement DOFs of the node. The
displacement history at point A is then read from the stored solutions. For the Cook's membrane
benchmark the vertical tip displacement ``u_2`` is the usual quantity of interest.

````julia
dh_post = create_dofhandler(grid)

ch_A = ConstraintHandler(dh_post)
add!(ch_A, Dirichlet(:u, getnodeset(grid, "pointA"), (x, t) -> [0.0, 0.0], [1, 2]))
close!(ch_A)
pointA_dofs = ch_A.prescribed_dofs

numSteps = length(problem.post.times)
u1_A = zeros(numSteps)
u2_A = zeros(numSteps)

for step in 1:numSteps
    u = problem.post.solutions[step]
    u1_A[step] = u[pointA_dofs[1]]
    u2_A[step] = u[pointA_dofs[2]]
end

println("\n=== Tip Displacement at Point A (48, 60) ===")
for step in 1:numSteps
    println("Step $step, t = $(problem.post.times[step]): u₁ = $(u1_A[step]),  u₂ = $(u2_A[step])")
end
println("\nFinal tip vertical displacement u₂ = ", u2_A[end])
````

## Post-processing

The Ferrite grid is converted to Comodo faces and vertices for plotting. `extract_solution`
interpolates the displacement field to the grid nodes for every stored step and returns the
nodal displacement vectors, their magnitudes, and the maximum magnitude per step.

````julia
F, V = FerriteToComodo(grid)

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
numSteps = length(problem.post.times)
numInc = length(UT)          # 11 steps: 0 → 10
scale = 1.0
````

The deformed configurations are obtained by adding the (scaled) nodal displacements to the
undeformed coordinates. The plot limits are taken over all steps so the view stays fixed.

````julia
# Convert V to 2D points
VV = [Point{2, Float64}(e[1], e[2]) for e in V]

# Use all steps (1-based indexing in Julia)
VT = [VV .+ scale .* UT[i] for i in 1:numInc]

# Slider from 0 → numInc-1
incRange = 0:(numInc - 1)

min_p = minp([minp(VT[i]) for i in 1:numInc])
max_p = maxp([maxp(VT[i]) for i in 1:numInc])
````

## Visualization

The deformed mesh is drawn coloured by displacement magnitude. A slider selects the load step
(0 = undeformed) and updates the mesh coordinates, colours and title interactively.

````julia
fig_disp = Figure(size = (800, 800))
stepStart = 1
ax3 = Axis(fig_disp[1, 1], title = "Step: $stepStart")

xlims!(ax3, min_p[1], max_p[1])
ylims!(ax3, min_p[2], max_p[2])

# Initial mesh (step 0)
hp = poly!(
    ax3, GeometryBasics.Mesh(VT[stepStart + 1], F),
    strokewidth = 2,
    color = UT_mag[stepStart + 1],
    transparency = false,
    colormap = Reverse(:Spectral),
    colorrange = (0, maximum(ut_mag_max))
)

Colorbar(fig_disp[1, 2], hp.plots[1], label = "Displacement magnitude [mm]")

hSlider = Slider(fig_disp[2, 1], range = incRange, startvalue = stepStart, linewidth = 30)

on(hSlider.value) do stepIndex
    i = stepIndex + 1  # shift to 1-based array index
    hp[1] = GeometryBasics.Mesh(VT[i], F)
    hp.color = UT_mag[i]
    ax3.title = "Step: $stepIndex"
end

slidercontrol(hSlider, ax3)
display(GLMakie.Screen(), fig_disp)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

