# Uniaxial displacement of a compressible Neo-Hookean cube (FESolvers.jl)

This tutorial solves a large-deformation, quasi-static problem: a ``5 \times 5 \times 5`` cube,
meshed with ``10 \times 10 \times 10`` trilinear hexahedra, is stretched along ``z`` by prescribing
a displacement of 2.0 on its top face. The material is a compressible Neo-Hookean solid.
Symmetry conditions on three orthogonal faces leave the cube free to contract laterally.

The finite element discretisation (element values, DOFs, constraints, assembly) is built with
Ferrite.jl. The nonlinear solve is handed over to
[FESolvers.jl](https://github.com/KnutAM/FESolvers.jl): we wrap our data in a "problem" type and
implement a small set of interface functions, and FESolvers takes care of time stepping and the
Newton–Raphson iterations. The result is an interactive GLMakie figure in which a slider steps
through the deformed configurations.

## Packages

All dependencies are re-exported by `FerriteHyperelastic`.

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
````

Activate the GLMakie backend and close any windows left over from a previous run.

````julia
GLMakie.activate!()
GLMakie.closeall()
````

## Mesh

`hexbox` (Comodo) returns the hexahedral elements `E`, nodes `V`, all element faces `F`, the
boundary faces `Fb` and a label `Cb` for each boundary face. The mesh is converted to a Ferrite
`Grid`, and the labelled boundary faces are registered as named facet sets: `bottom` (``z = 0``),
`top`, `front` and `left`.

````julia
boxDim = [5, 5, 5]
boxEl = [10, 10, 10]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
grid = ComodoToFerrite(E, V)
addface!(grid, "bottom", Fb[Cb .== 1])
addface!(grid, "front", Fb[Cb .== 3])
addface!(grid, "top", Fb[Cb .== 2])
addface!(grid, "left", Fb[Cb .== 6])
````

## Finite element values

The displacement field is interpolated with vector-valued trilinear Lagrange shape functions.
`CellValues` evaluate shape functions and their gradients at the quadrature points of each cell.
`FacetValues` are created as well but are not needed here, since no surface loads are applied.

````julia
function create_values()
    order = 1
    dim = 3
    ip = Lagrange{RefHexahedron, order}()^dim
    qr = QuadratureRule{RefHexahedron}(2)
    qr_face = FacetQuadratureRule{RefHexahedron}(1)
    cell_values = CellValues(qr, ip)
    facet_values = FacetValues(qr_face, ip)
    return cell_values, facet_values
end
````

## Degrees of freedom

A single vector field `:u` (three displacement components per node) is distributed over the grid.

````julia
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefHexahedron, 1}()^3)
    Ferrite.close!(dh)
    return dh
end
````

## Boundary conditions

Symmetry conditions fix ``u_z = 0`` on the bottom face, ``u_y = 0`` on the front face and
``u_x = 0`` on the left face. The top face receives ``u_z = u_{\max}\, t``, where the pseudo-time
``t`` runs from 0 to 1, so the full stretch is reached at the end of the analysis.

````julia
max_displacement = 2.0  # total prescribed displacement in z

function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1])
    add!(ch, dbc)
    # Scale: t goes 0→1, displacement goes 0→max_displacement
    dbc = Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [max_displacement * t], [3])
    add!(ch, dbc)
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end
````

## Constitutive model

The compressible Neo-Hookean strain energy is written in terms of the right Cauchy–Green tensor
``\mathbf{C} = \mathbf{F}^T\mathbf{F}``, with ``I_1 = \mathrm{tr}\,\mathbf{C}`` and
``J = \sqrt{\det \mathbf{C}}``:

```math
\Psi(\mathbf{C}) = \frac{\mu}{2}(I_1 - 3) - \mu \ln J + \frac{\lambda}{2} (\ln J)^2
```

where ``\mu`` and ``\lambda`` are the Lamé parameters.

````julia
struct NeoHooke
    μ::Float64
    λ::Float64
end

function Ψ(C, mp::NeoHooke)
    μ = mp.μ
    λ = mp.λ
    Ic = tr(C)
    J = sqrt(det(C))
    return μ / 2 * (Ic - 3) - μ * log(J) + λ / 2 * (log(J))^2
end
````

Instead of deriving the stress by hand, automatic differentiation (`Tensors.hessian`) gives the
first and second derivatives of ``\Psi``. From them we obtain the second Piola–Kirchhoff stress and
its tangent:

```math
\mathbf{S} = 2\frac{\partial \Psi}{\partial \mathbf{C}}, \qquad
\frac{\partial \mathbf{S}}{\partial \mathbf{C}} = 2\frac{\partial^2 \Psi}{\partial \mathbf{C}^2}
```

````julia
function constitutive_driver(C, mp::NeoHooke)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end;
````

## Element and global assembly

The weak form of equilibrium in the reference configuration gives, for each test function
``\delta\mathbf{u}_i``, the internal force residual and its consistent tangent:

```math
g_i = \int_{\Omega_0} \nabla\delta\mathbf{u}_i : \mathbf{P}\, \mathrm{d}\Omega, \qquad
K_{ij} = \int_{\Omega_0} \nabla\delta\mathbf{u}_i : \frac{\partial \mathbf{P}}{\partial \mathbf{F}} : \nabla\delta\mathbf{u}_j\, \mathrm{d}\Omega
```

with ``\mathbf{F} = \mathbf{I} + \nabla\mathbf{u}`` and the first Piola–Kirchhoff stress
``\mathbf{P} = \mathbf{F}\cdot\mathbf{S}``. Its derivative is obtained from the chain rule:

```math
\frac{\partial \mathbf{P}}{\partial \mathbf{F}} = \mathbf{I}\,\bar{\otimes}\,\mathbf{S}
+ 2\,\mathbf{F}\cdot\frac{\partial \mathbf{S}}{\partial \mathbf{C}} : (\mathbf{F}^T\,\bar{\otimes}\,\mathbf{I})
```

````julia
function assemble_element!(ke, ge, cell, cv, mp, ue)
    reinit!(cv, cell)
    fill!(ke, 0.0)
    fill!(ge, 0.0)
    ndofs = getnbasefunctions(cv)

    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)
        ∇u = function_gradient(cv, qp, ue)
        F = one(∇u) + ∇u

        C = tdot(F) # F' ⋅ F
        # Compute stress and tangent
        S, ∂S∂C = constitutive_driver(C, mp)
        P = F ⋅ S
        I = one(S)
        ∂P∂F = otimesu(I, S) + 2 * F ⋅ ∂S∂C ⊡ otimesu(F', I)

        # Loop over test functions
        for i in 1:ndofs
            ∇δui = shape_gradient(cv, qp, i)

            ge[i] += (∇δui ⊡ P) * dΩ

            ∇δui∂P∂F = ∇δui ⊡ ∂P∂F
            for j in 1:ndofs
                ∇δuj = shape_gradient(cv, qp, j)

                ke[i, j] += (∇δui∂P∂F ⊡ ∇δuj) * dΩ
            end
        end
    end
    return
end;
````

The global routine loops over all cells, extracts the element displacements from the global
vector `u`, computes the element contributions and scatters them into the sparse tangent `K` and
the residual `g`.

````julia
function assemble_global!(K, g, dh, cv, mp, u)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    ge = zeros(n)

    # start_assemble resets K and g
    assembler = start_assemble(K, g)

    # Loop over all cells in the grid
    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        ue = u[global_dofs] # element dofs
        assemble_element!(ke, ge, cell, cv, mp, ue)
        assemble!(assembler, global_dofs, ke, ge)
    end
    return
end;
````

## Material parameters

Young's modulus ``E = 1`` and Poisson's ratio ``\nu = 0.4`` are converted to the Lamé parameters
``\mu = E / (2(1+\nu))`` and ``\lambda = E\nu / ((1+\nu)(1-2\nu))``.

````julia
E_mod = 1.0
ν = 0.4
μ = E_mod / (2 * (1 + ν))
λ = (E_mod * ν) / ((1 + ν) * (1 - 2ν))
mp = NeoHooke(μ, λ)
````

## Problem definition for FESolvers

FESolvers works on a user-defined problem object. Here it is split into three parts:
- `def` (`NeoHookeModel`): the fixed model definition: DOF handler, constraints and material;
- `buf` (`NeoHookeBuffer`): working data that changes during the solve: element values, the
  tangent `K`, the residual `r`, the unknowns `u` and the current time;
- `post` (`NeoHookePost`): results stored after every converged step.

````julia
mutable struct NeoHookePost
    solutions::Vector{Vector{Float64}}
    times::Vector{Float64}
end
NeoHookePost() = NeoHookePost(Vector{Float64}[], Float64[])

struct NeoHookeProblem{PD, PB, PP}
    def::PD
    buf::PB
    post::PP
end

struct NeoHookeModel{DH, CH, M}
    dh::DH
    ch::CH
    material::M
end

function NeoHookeModel()
    dh = create_dofhandler(grid)
    ch = create_bc(dh)
    return NeoHookeModel(dh, ch, mp)
end

struct NeoHookeBuffer{CV, KT, T}
    cv::CV
    K::KT
    r::Vector{T}
    u::Vector{T}
    time::Vector{T}
end
````

The buffer allocates the sparse matrix pattern and zero vectors. The time is stored in a
one-element vector so it can be modified even though the struct is immutable.

````julia
function build_buffer(model::NeoHookeModel)
    cv, fv = create_values()
    K = allocate_matrix(model.dh)
    r = zeros(ndofs(model.dh))
    u = zeros(ndofs(model.dh))
    return NeoHookeBuffer(cv, K, r, u, [0.0])
end

build_problem(def::NeoHookeModel) = NeoHookeProblem(def, build_buffer(def), NeoHookePost())
````

## FESolvers interface

`QuasiStaticSolver` solves ``\mathbf{r}(\mathbf{u}(t), t) = \mathbf{0}`` step by step. For each
time step it calls `update_to_next_step!`, then runs the nonlinear solver, which repeatedly calls
`update_problem!`, checks `calculate_convergence_measure` against the tolerance and solves
``\mathbf{K}\,\Delta\mathbf{u} = -\mathbf{r}``. After a step converges, it calls `postprocess!` and
`handle_converged!`. `postprocess!` is also called once before the first step, so the initial
state is saved too.

The accessors tell FESolvers where the unknowns, the residual and the Jacobian (tangent) are stored.

````julia
FESolvers.getunknowns(p::NeoHookeProblem) = p.buf.u
FESolvers.getresidual(p::NeoHookeProblem) = p.buf.r
FESolvers.getjacobian(p::NeoHookeProblem) = p.buf.K
````

At the start of a step, the Dirichlet values are evaluated at the new time and written into `u`,
so the top face moves to its new prescribed position.

````julia
function FESolvers.update_to_next_step!(p::NeoHookeProblem, time)
    p.buf.time .= time
    Ferrite.update!(p.def.ch, time)
    return apply!(p.buf.u, p.def.ch)
end
````

`update_problem!` applies the Newton increment `Δu` and reassembles `K` and `r`. `Δu` is `nothing`
on the first call after `update_to_next_step!`. Setting the constrained entries of `Δu` to zero
keeps the prescribed values exact. `apply_zero!` then applies homogeneous constraints to the
linear system. The third argument tells which quantities need updating. It is ignored here, so
both are always reassembled.

````julia
function FESolvers.update_problem!(p::NeoHookeProblem, Δu, _)
    if !isnothing(Δu)
        apply_zero!(Δu, p.def.ch)
        p.buf.u .+= Δu
    end
    assemble_global!(p.buf.K, p.buf.r, p.def.dh, p.buf.cv, p.def.material, p.buf.u)
    return apply_zero!(p.buf.K, p.buf.r, p.def.ch)
end
````

Convergence is measured by the norm of the residual over the free (unconstrained) DOFs.

````julia
FESolvers.calculate_convergence_measure(p::NeoHookeProblem, args...) = norm(FESolvers.getresidual(p)[free_dofs(p.def.ch)])
````

After each converged step, a copy of the displacement vector and the current time are stored.

````julia
function FESolvers.postprocess!(p::NeoHookeProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    push!(p.post.times, p.buf.time[1])
    return println("Step $(length(p.post.times)): t = $(p.buf.time[1]), max|u| = $(maximum(abs, p.buf.u))")
end

FESolvers.handle_converged!(::NeoHookeProblem) = nothing
````

## Building and solving the problem

````julia
def = NeoHookeModel()
problem = build_problem(def)
````

FESolvers provides several solver set-ups. The commented-out alternatives below use a fixed time
step, or an adaptive time stepper (initial ``\Delta t = 0.05``, end time 1.0) that changes the step
size based on how the Newton iterations converge. The comments after them show how to access the
stored results.

````julia
# solver = QuasiStaticSolver(
#     NewtonSolver(; tolerance=1e-6, maxiter=30),
#     FixedTimeStepper(; num_steps=10, Δt= 0.1, t_start=0.0)
# )

# solver = QuasiStaticSolver(
#     NewtonSolver(; tolerance=1e-6, maxiter=30),
#     AdaptiveTimeStepper(0.05, 1.0;
#         t_start=0.0,
#         Δt_min=0.01,
#         Δt_max=0.2
#     )
# )

# Times at each step
# problem.post.times          # [0.05, 0.10, 0.15, ..., 1.0]
# Solution (displacement vector) at each step
# problem.post.solutions      # Vector of vectors
# Solution at step 3
# u_step3 = problem.post.solutions[3]
# Number of steps
# length(problem.post.solutions)
# length(problem.post.times)
````

This example uses a full Newton–Raphson solver: a direct (backslash) linear solver, no line
search, and the tangent reassembled in every iteration. It runs for 10 equal load steps of
``\Delta t = 0.1``. `solve_problem!` then runs the analysis.

````julia
num_steps = 10
Δt = 1 / num_steps
solver = QuasiStaticSolver(
    NewtonSolver(;
        linsolver = BackslashSolver(),
        linesearch = NoLineSearch(),
        maxiter = 30,
        tolerance = 1.0e-9,
        update_jac_first = true,
        update_jac_each = true
    ),
    FixedTimeStepper(; num_steps = num_steps, Δt = Δt, t_start = 0.0)
)
solve_problem!(problem, solver)
````

## Post-processing

For every stored step, the DOF vector is converted to nodal displacement vectors with
`evaluate_at_grid_nodes`. They are returned as `Point`s for plotting, together with their
magnitudes and the largest magnitude in each step.

````julia
function solution(disp, numSteps)
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps)
    ut_mag_max = zeros(Float64, numSteps)

    dh = create_dofhandler(grid)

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

disp = problem.post.solutions
numSteps = length(problem.post.times)

UT, UT_mag, ut_mag_max = solution(disp, numSteps)

numInc = length(UT)
````

The deformed node coordinates for each step are the reference coordinates plus the (optionally
scaled) displacements. The bounding box over all steps keeps the axis limits fixed while
stepping through the results.

````julia
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

## Visualization

The boundary surface is coloured by displacement magnitude. A slider selects the step: slider
value ``k`` shows stored state ``k+1``, and value 0 is the initial, undeformed state.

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

