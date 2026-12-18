# Nearly incompressible Mooney–Rivlin cube with a three-field formulation (FESolvers.jl)

This tutorial stretches a ``10 \times 10 \times 10`` cube (``5 \times 5 \times 5`` hexahedra)
uniaxially by prescribing a displacement of 1.0 on its top face. Symmetry conditions on three
orthogonal faces leave it free to contract laterally. The material is a nearly incompressible
Mooney–Rivlin solid (``\nu = 0.49``).

Standard displacement-based trilinear elements lock volumetrically in the near-incompressible
limit. To avoid this, we use the Simo–Taylor–Pister three-field (Hu–Washizu type) formulation
with independent fields for the displacement ``\mathbf{u}`` (continuous trilinear), the pressure
``p`` and the dilatation ``\Theta`` (both constant per element, the so-called Q1/P0/P0 element).
The coupled nonlinear system is solved with
[FESolvers.jl](https://github.com/KnutAM/FESolvers.jl), using adaptive load stepping.

## Packages

`SparseArrays` and `BlockArrays` are needed for the block-structured element matrices.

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
````

Activate the GLMakie backend and close any open windows.

````julia
GLMakie.activate!()
GLMakie.closeall()
````

## Mesh and parameters

`hexbox` creates the hexahedral mesh, which is converted to a Ferrite grid.

````julia
boxDim = [10, 10, 10]
boxEl = [5, 5, 5]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
grid = ComodoToFerrite(E, V)
````

The prescribed top-face displacement and the material constants. The Mooney–Rivlin constants
``c_1, c_2`` give the small-strain shear modulus ``\mu = 2(c_1 + c_2)``. Together with Poisson's
ratio, this gives the bulk modulus

```math
K = \frac{2\mu(1+\nu)}{3(1-2\nu)}
```

For ``\nu = 0.49``, ``K`` is about 50 times larger than ``\mu``.

````julia
max_displacement = 1.0
c1_mod = 10.0
c2_mod = 20.0
ν = 0.49
μ = 2 * (c1_mod + c2_mod)
K_mod = 2 * μ * (1 + ν) / (3 * (1 - 2 * ν))
````

The labelled boundary faces are registered as named facet sets.

````julia
Fb_bottom = Fb[Cb .== 1]
addface!(grid, "bottom", Fb_bottom)

Fb_front = Fb[Cb .== 3]
addface!(grid, "front", Fb_front)

Fb_top = Fb[Cb .== 2]
addface!(grid, "top", Fb_top)

Fb_left = Fb[Cb .== 6]
addface!(grid, "left", Fb_left)
````

## Material type

````julia
struct MooneyRivlin
    c1::Float64
    c2::Float64
    K::Float64
end
````

## Finite element values

The displacement uses trilinear vector Lagrange interpolation. The pressure and dilatation use
piecewise-constant (`DiscontinuousLagrange` of order 0) interpolations: one value per element, with
no inter-element continuity. Here they are kept as global unknowns rather than condensed out.
All three fields share the same
``2 \times 2 \times 2`` Gauss rule.

````julia
function create_values()
    ipu = Lagrange{RefHexahedron, 1}()^3
    ipp = DiscontinuousLagrange{RefHexahedron, 0}()
    ipΘ = DiscontinuousLagrange{RefHexahedron, 0}()
    qr = QuadratureRule{RefHexahedron}(2)
    cvu = CellValues(qr, ipu)
    cvp = CellValues(qr, ipp)
    cvΘ = CellValues(qr, ipΘ)
    return cvu, cvp, cvΘ
end
````

## Degrees of freedom

Three fields are added to the DOF handler: `:u` (3 per node), and `:p` and `:Θ` (one each per
element). Within each cell the DOFs are ordered `u`, `p`, `Θ`, which gives the block structure
used in the assembly.

````julia
function create_dofhandler(grid)
    dh = DofHandler(grid)
    add!(dh, :u, Lagrange{RefHexahedron, 1}()^3)
    add!(dh, :p, DiscontinuousLagrange{RefHexahedron, 0}())
    add!(dh, :Θ, DiscontinuousLagrange{RefHexahedron, 0}())
    close!(dh)
    return dh
end
````

## Boundary conditions

Symmetry conditions: ``u_z = 0`` on the bottom, ``u_y = 0`` on the front and ``u_x = 0`` on the
left face. The top face receives ``u_z = u_{\max}\, t`` with pseudo-time ``t \in [0, 1]``.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [max_displacement * t], [3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end
````

## Three-field energy

The energy density combines an isochoric Mooney–Rivlin part, a volumetric part that depends on
the independent dilatation ``\Theta``, and a Lagrange-multiplier term that enforces
``J = \Theta`` weakly through the pressure ``p``:

```math
W(\mathbf{F}, \Theta, p) = c_1(\bar{I}_1 - 3) + c_2(\bar{I}_2 - 3) + \frac{K}{2}(\ln\Theta)^2 + p\,(J - \Theta)
```

Here ``\tilde{\mathbf{F}} = J^{-1/3}\mathbf{F}`` and ``\tilde{\mathbf{C}} = \tilde{\mathbf{F}}^T\tilde{\mathbf{F}}``
are isochoric, and their invariants are ``\bar{I}_1 = \mathrm{tr}\,\tilde{\mathbf{C}}`` and
``\bar{I}_2 = \tfrac{1}{2}(\bar{I}_1^2 - \mathrm{tr}\,\tilde{\mathbf{C}}^2)``.

````julia
# W = U(Θ) + W̃(C̃) + p(J − Θ)
function Ψ(F_arg, Θ, p_field, mp::MooneyRivlin)
    c1, c2, K = mp.c1, mp.c2, mp.K
    J = det(F_arg)

    # Isochoric deformation gradient
    F̃ = J^(-1 / 3) * F_arg
    C̃ = tdot(F̃)

    # Isochoric invariants
    Ī₁ = tr(C̃)
    Ī₂ = 0.5 * (Ī₁^2 - tr(C̃ ⋅ C̃))

    # Deviatoric
    Ψdev = c1 * (Ī₁ - 3.0) + c2 * (Ī₂ - 3.0)
    # Volumetric: U(Θ) = ½ K (ln Θ)²
    Ψvol = 0.5 * K * (log(Θ))^2
    # Coupling: p(J − Θ)
    Ψcoup = p_field * (J - Θ)

    return Ψdev + Ψvol + Ψcoup
end
````

The first Piola–Kirchhoff stress ``\partial W/\partial\mathbf{F}`` and its tangent
``\partial^2 W/\partial\mathbf{F}^2`` come from automatic differentiation, with ``p`` and ``\Theta``
held fixed. They include the pressure contribution ``pJ\mathbf{F}^{-T}``. The derivatives with
respect to ``\Theta`` are simple enough to write by hand:

```math
\frac{\partial W}{\partial \Theta} = \frac{K\ln\Theta}{\Theta} - p, \qquad
\frac{\partial^2 W}{\partial \Theta^2} = \frac{K(1 - \ln\Theta)}{\Theta^2}
```

````julia
function constitutive_driver(F_arg, Θ, p_field, mp::MooneyRivlin)
    ∂²Ψ∂F², ∂Ψ∂F = Tensors.hessian(
        y -> Ψ(y, Θ, p_field, mp), F_arg, :all
    )

    K = mp.K
    lnΘ = log(Θ)
    ∂Ψ∂Θ = K * lnΘ / Θ - p_field
    ∂²Ψ∂Θ² = K * (1.0 - lnΘ) / (Θ^2)

    return ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ²
end
````

## Element assembly

Taking variations of ``\int_{\Omega_0} W\,\mathrm{d}\Omega`` with respect to the three fields gives
the element residual blocks:

```math
\begin{aligned}
r^u_i &= \int_{\Omega_0} \nabla N_i : \frac{\partial W}{\partial \mathbf{F}}\,\mathrm{d}\Omega, \\
r^p_i &= \int_{\Omega_0} N^p_i\,(J - \Theta)\,\mathrm{d}\Omega, \\
r^\Theta_i &= \int_{\Omega_0} N^\Theta_i\,\frac{\partial W}{\partial \Theta}\,\mathrm{d}\Omega
\end{aligned}
```

Linearising them gives the block tangent

```math
\mathbf{K}_e = \begin{bmatrix}
\mathbf{K}_{uu} & \mathbf{K}_{up} & \mathbf{0} \\
\mathbf{K}_{pu} & \mathbf{0} & \mathbf{K}_{p\Theta} \\
\mathbf{0} & \mathbf{K}_{\Theta p} & \mathbf{K}_{\Theta\Theta}
\end{bmatrix}
```

Here ``\mathbf{K}_{uu}`` uses ``\partial^2 W/\partial\mathbf{F}^2``. ``\mathbf{K}_{up} = \mathbf{K}_{pu}^T``
uses ``\delta J = J\,\mathrm{tr}(\mathbf{F}^{-1}\nabla N_i)``.
``\mathbf{K}_{p\Theta} = \mathbf{K}_{\Theta p}^T = -\int N^p N^\Theta\,\mathrm{d}\Omega``, and
``\mathbf{K}_{\Theta\Theta}`` uses ``\partial^2 W/\partial\Theta^2``.
`BlockIndex` addresses entries of the `BlockedArray` element matrix and vector by
(block, local index).

````julia
function assemble_element!(
        Ke, fe, cell, cvu, cvp, cvΘ,
        mp, ue, pe, Θe
    )
    reinit!(cvu, cell)
    reinit!(cvp, cell)
    reinit!(cvΘ, cell)

    fill!(Ke, 0.0)
    fill!(fe, 0.0)

    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)

    for qp in 1:getnquadpoints(cvu)
        dΩ = getdetJdV(cvu, qp)

        ∇u = function_gradient(cvu, qp, ue)
        F_qp = one(∇u) + ∇u
        p̂ = function_value(cvp, qp, pe)
        Θ̂ = function_value(cvΘ, qp, Θe)

        ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ² =
            constitutive_driver(F_qp, Θ̂, p̂, mp)

        Finv = inv(F_qp)
        J = det(F_qp)

        # Block 1 — u-equation
        for i in 1:nu
            ∇Nᵢ = shape_gradient(cvu, qp, i)
            fe[BlockIndex((1,), (i,))] += (∇Nᵢ ⊡ ∂Ψ∂F) * dΩ

            for j in 1:nu
                ∇Nⱼ = shape_gradient(cvu, qp, j)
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
    return
end
````

## Global assembly

Blocked element arrays with block sizes `[nu, np, nΘ]` are allocated once. For each cell, the
global DOF vector `w` is split into its `u`, `p` and `Θ` parts, following the per-cell DOF
ordering, and the element contributions are assembled into the global sparse matrix and residual.

````julia
function assemble_global!(
        K::SparseMatrixCSC, f,
        cvu, cvp, cvΘ, dh, mp, w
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

        assemble_element!(ke, fe, cell, cvu, cvp, cvΘ, mp, ue, pe, Θe)
        assemble!(assembler, global_dofs, ke, fe)
    end
    return
end
````

## Problem definition for FESolvers

As in the compressible examples, the FESolvers problem is split into a model definition (`def`),
working buffers (`buf`) and post-processing storage (`post`).

Storage for the solution vector and time of every converged step:

````julia
mutable struct SimoTaylorPost
    solutions::Vector{Vector{Float64}}
    times::Vector{Float64}
end
SimoTaylorPost() = SimoTaylorPost(Vector{Float64}[], Float64[])
````

The model definition holds the DOF handler, constraints and material:

````julia
struct SimoTaylorModel{DH, CH, M}
    dh::DH
    ch::CH
    material::M
end

function SimoTaylorModel(mp::MooneyRivlin)
    dh = create_dofhandler(grid)
    ch = create_bc(dh)
    return SimoTaylorModel(dh, ch, mp)
end
````

The buffer holds the cell values, the sparse tangent `K`, the residual `r`, the global unknown
vector `u` (which contains all of ``\mathbf{u}``, ``p`` and ``\Theta``) and the current time.

````julia
struct SimoTaylorBuffer{CVU, CVP, CVΘ, KT, T}
    cvu::CVU
    cvp::CVP
    cvΘ::CVΘ
    K::KT
    r::Vector{T}
    u::Vector{T}
    time::Vector{T}
end
````

All unknowns start at zero except the dilatation. Its DOFs are initialised to ``\Theta = 1``, the
undeformed state, so that ``\ln\Theta`` is defined and the initial state is stress free.

````julia
function build_buffer(model::SimoTaylorModel)
    cvu, cvp, cvΘ = create_values()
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

    return SimoTaylorBuffer(cvu, cvp, cvΘ, K, r, u, [0.0])
end

struct SimoTaylorProblem{PD, PB, PP}
    def::PD
    buf::PB
    post::PP
end

function build_problem(def::SimoTaylorModel)
    return SimoTaylorProblem(def, build_buffer(def), SimoTaylorPost())
end
````

## FESolvers interface

FESolvers sees only the global vectors and the matrix, so the mixed formulation needs no special
treatment. Displacements, pressures and dilatations are all updated together by the Newton
increment. The accessors expose the unknowns, the residual and the Jacobian.

````julia
FESolvers.getunknowns(p::SimoTaylorProblem) = p.buf.u
FESolvers.getresidual(p::SimoTaylorProblem) = p.buf.r
FESolvers.getjacobian(p::SimoTaylorProblem) = p.buf.K
````

At the start of each step the Dirichlet values are evaluated at the new time and imposed on `u`.
With adaptive stepping, this time can be smaller than in the previous call, after a failed step.
FESolvers then resets `u` to the last converged state before retrying with a smaller increment.

````julia
function FESolvers.update_to_next_step!(p::SimoTaylorProblem, time)
    p.buf.time .= time
    Ferrite.update!(p.def.ch, time)
    return apply!(p.buf.u, p.def.ch)
end
````

In each Newton iteration: apply the increment (`nothing` on the first call of a step), reassemble,
and impose homogeneous constraints on the linear system.

````julia
function FESolvers.update_problem!(p::SimoTaylorProblem, Δu, _)
    if !isnothing(Δu)
        apply_zero!(Δu, p.def.ch)
        p.buf.u .+= Δu
    end
    assemble_global!(
        p.buf.K, p.buf.r,
        p.buf.cvu, p.buf.cvp, p.buf.cvΘ,
        p.def.dh, p.def.material, p.buf.u
    )
    return apply_zero!(p.buf.K, p.buf.r, p.def.ch)
end
````

Convergence is measured with the residual norm over all free DOFs (all three fields).

````julia
function FESolvers.calculate_convergence_measure(p::SimoTaylorProblem, args...)
    return norm(FESolvers.getresidual(p)[free_dofs(p.def.ch)])
end
````

Store each converged state, including the initial one, and print a progress message.

````julia
function FESolvers.postprocess!(p::SimoTaylorProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    push!(p.post.times, p.buf.time[1])
    return println("Time step $(length(p.post.times)) completed, t = $(p.buf.time[1])")
end

FESolvers.handle_converged!(::SimoTaylorProblem) = nothing
````

## Building and solving the problem

The solver uses the default Newton settings, with tolerance ``10^{-6}`` and at most 30 iterations.
The `AdaptiveTimeStepper` starts with ``\Delta t = 0.05`` and integrates to ``t = 1``. It adjusts
the step size between ``\Delta t_{\min} = 0.01`` and ``\Delta t_{\max} = 0.2`` based on how the
Newton iterations converge, and cuts the step back when a step fails.

````julia
mp = MooneyRivlin(c1_mod, c2_mod, K_mod)
def = SimoTaylorModel(mp)
problem = build_problem(def)

solver = QuasiStaticSolver(
    NewtonSolver(; tolerance = 1.0e-6, maxiter = 30),
    AdaptiveTimeStepper(
        0.05, 1.0;
        t_start = 0.0,
        Δt_min = 0.01,
        Δt_max = 0.2
    )
)

solve_problem!(problem, solver)
````

## Post-processing

Only the displacement field is visualised. `evaluate_at_grid_nodes` picks the `:u` part out of the
full mixed solution vector and returns nodal displacement vectors.

````julia
function solution(prob, grid)
    disp = prob.post.solutions
    numSteps = length(prob.post.times)
    dh = create_dofhandler(grid)

    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps)
    ut_mag_max = zeros(Float64, numSteps)

    for step in 1:numSteps
        U = disp[step]
        u_nodes = vec(evaluate_at_grid_nodes(dh, U, :u))
        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)
        disp_points = [Point{3, Float64}([ux[j], uy[j], uz[j]]) for j in eachindex(ux)]
        UT[step] = disp_points
        UT_mag[step] = norm.(disp_points)
        ut_mag_max[step] = maximum(UT_mag[step])
    end
    return UT, UT_mag, ut_mag_max
end

UT, UT_mag, ut_mag_max = solution(problem, grid)
numSteps = length(problem.post.times)

numInc = length(UT)
````

Deformed coordinates for every stored step and a common bounding box for fixed axis limits.

````julia
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

## Visualization

The deformed surface is coloured by displacement magnitude. Because the volume is nearly
conserved, the cube visibly contracts laterally as it is stretched. Slider value 0 is the initial
state.

````julia
fig_disp = Figure(size = (1000, 600))
stepStart = 1 # Start at undeformed
ax3 = AxisGeom(fig_disp[1, 1], title = "Step: $stepStart")

xlims!(ax3, min_p[1], max_p[1])
ylims!(ax3, min_p[2], max_p[2])
zlims!(ax3, min_p[3], max_p[3])

hp = meshplot!(
    ax3, Fb, VT[stepStart + 1];
    strokewidth = 2,
    color = UT_mag[stepStart + 1],
    transparency = false,
    colormap = Reverse(:Spectral),
    colorrange = (0, maximum(ut_mag_max))
)

Colorbar(fig_disp[1, 2], hp.plots[1], label = "Displacement magnitude [mm]")

hSlider = Slider(fig_disp[2, 1], range = incRange, startvalue = stepStart, linewidth = 30)

on(hSlider.value) do stepIndex
    i = stepIndex + 1   # shift to 1-based indexing
    hp[1] = GeometryBasics.Mesh(VT[i], Fb)
    hp.color = UT_mag[i]
    ax3.title = "Step: $stepIndex"
end

slidercontrol(hSlider, ax3)
display(GLMakie.Screen(), fig_disp)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

