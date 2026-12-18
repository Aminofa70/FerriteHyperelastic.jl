# Neo-Hookean cube under uniaxial loading with reaction force curves

This example compresses (or stretches) a ``10 \times 10 \times 10`` mm cube of compressible
neo-Hookean material by prescribing a displacement on its top face, and computes the resulting
**reaction force** on that face at every load step.

Symmetry conditions on the bottom, front and left faces make the test a homogeneous uniaxial
loading of one eighth of a larger specimen. The nonlinear equations are solved with Newton's
method using **FESolvers.jl**. After each converged step the internal nodal forces are computed,
and summing their ``z``-components over the top-face nodes gives the total reaction force. The
final figure shows the deformed cube together with force-time and force-displacement curves,
all linked to a step slider.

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

# GLMakie setting
GLMakie.activate!()
GLMakie.closeall()
````

## Mesh and boundary sets

`hexbox` creates a structured hexahedral mesh with about `pointSpacing` mm element size, plus
its labelled boundary faces. The faces with labels 1 (bottom), 2 (top), 3 (front) and 6 (left)
are registered as facet sets on the Ferrite grid. The top-face displacement equals
`strainApplied` times the sample size, negative for compression.

````julia
sampleSize = 10.0
pointSpacing = 2.0
strainApplied = 0.5 # Equivalent linear strain
loadingOption = "compression" # "tension" or "compression"

boxDim = sampleSize .* [1, 1, 1]
boxEl = ceil.(Int64, boxDim ./ pointSpacing)

E, V, F, Fb, Cb = hexbox(boxDim, boxEl)

grid = ComodoToFerrite(E, V)
addface!(grid, "bottom", Fb[Cb .== 1])
addface!(grid, "front", Fb[Cb .== 3])
addface!(grid, "top", Fb[Cb .== 2])
addface!(grid, "left", Fb[Cb .== 6])

if loadingOption == "tension"
    displacement_prescribed = strainApplied * sampleSize
elseif loadingOption == "compression"
    displacement_prescribed = -strainApplied * sampleSize
end
````

## Finite element values

Trilinear vector-valued Lagrange interpolation on hexahedra with a 2×2×2 Gauss rule. The facet
values are created but not used, since the loading is displacement-driven.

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

## Degrees of freedom and boundary conditions

One vector displacement field ``\mathbf{u}`` is defined. The bottom (``u_z = 0``), front
(``u_y = 0``) and left (``u_x = 0``) faces are symmetry planes. The top face is moved by
``u_z = t\,u_{\text{presc}}``, ramping the load over the pseudo-time ``t \in [0, 1]``.

````julia
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefHexahedron, 1}()^3)
    Ferrite.close!(dh)
    return dh
end

function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)

    dbc = Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3])
    add!(ch, dbc)

    dbc = Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2])
    add!(ch, dbc)

    dbc = Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1])
    add!(ch, dbc)

    dbc = Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [displacement_prescribed * t], [3])
    add!(ch, dbc)

    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)

    return ch
end
````

## Material model

A compressible neo-Hookean material with Lamé parameters ``\mu`` and ``\lambda``, written in terms
of the right Cauchy-Green tensor ``\mathbf{C} = \mathbf{F}^T\mathbf{F}``:

```math
\Psi(\mathbf{C}) = \frac{\mu}{2}(I_1 - 3) - \mu\ln J + \frac{\lambda}{2}(\ln J)^2,
\qquad I_1 = \mathrm{tr}\,\mathbf{C},\quad J = \sqrt{\det\mathbf{C}} .
```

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

The second Piola-Kirchhoff stress ``\mathbf{S} = 2\,\partial\Psi/\partial\mathbf{C}`` and the
material tangent ``\partial\mathbf{S}/\partial\mathbf{C} = 2\,\partial^2\Psi/\partial\mathbf{C}^2``
are computed by automatic differentiation.

````julia
function constitutive_driver(C, mp::NeoHooke)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end
````

## Element and global assembly

At each quadrature point, ``\mathbf{F} = \mathbf{I} + \nabla\mathbf{u}`` gives the first
Piola-Kirchhoff stress ``\mathbf{P} = \mathbf{F}\mathbf{S}`` and its derivative
``\partial\mathbf{P}/\partial\mathbf{F}`` (geometric plus material stiffness). The element residual
and tangent are

```math
r_i = \int_{\Omega_0} \nabla\delta\mathbf{u}_i : \mathbf{P}\,\mathrm{d}\Omega, \qquad
K_{ij} = \int_{\Omega_0} \nabla\delta\mathbf{u}_i : \frac{\partial\mathbf{P}}{\partial\mathbf{F}} : \nabla\delta\mathbf{u}_j\,\mathrm{d}\Omega .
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
        C = tdot(F)

        S, ∂S∂C = constitutive_driver(C, mp)

        P = F ⋅ S
        I = one(S)

        ∂P∂F = otimesu(I, S) + 2 * F ⋅ ∂S∂C ⊡ otimesu(F', I)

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
end

function assemble_global!(K, g, dh, cv, mp, u)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    ge = zeros(n)

    assembler = start_assemble(K, g)

    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        ue = u[global_dofs]

        assemble_element!(ke, ge, cell, cv, mp, ue)
        assemble!(assembler, global_dofs, ke, ge)
    end

    return
end
````

## Internal forces and reaction forces

The internal nodal force vector

```math
\mathbf{f}^{\text{int}}_i = \int_{\Omega_0} \nabla N_i : \mathbf{P}\,\mathrm{d}\Omega
```

is assembled without the boundary conditions applied, so at constrained DOFs it equals the
reaction force exerted by the supports. It is the same quantity as the unconstrained residual,
computed separately because the residual stored in the solver buffer has its constrained entries
zeroed.

````julia
function assemble_internal_forces(dh, cv, mp, u)
    f_int = zeros(ndofs(dh))
    n = getnbasefunctions(cv)
    fe = zeros(n)

    for cell in CellIterator(dh)
        reinit!(cv, cell)
        fill!(fe, 0.0)

        ue = u[celldofs(cell)]

        for qp in 1:getnquadpoints(cv)
            dΩ = getdetJdV(cv, qp)

            ∇u = function_gradient(cv, qp, ue)
            F = one(∇u) + ∇u
            C = tdot(F)

            S, _ = constitutive_driver(C, mp)
            P = F ⋅ S

            for i in 1:n
                ∇Ni = shape_gradient(cv, qp, i)
                fe[i] += (∇Ni ⊡ P) * dΩ
            end
        end

        assemble!(f_int, celldofs(cell), fe)
    end

    return f_int
end
````

`get_boundary_nodes` collects the unique node IDs of all facets in a facet set.
`compute_reaction` maps the DOF vector to nodal force vectors (for linear Lagrange elements the
nodal values are the DOF values themselves) and returns the ``x``, ``y`` and ``z`` components at
the requested nodes.

````julia
function get_boundary_nodes(grid, facetset)
    boundary_nodes = Set{Int}()

    for (cell_id, facet_id) in facetset
        cell = getcells(grid)[cell_id]
        facet_node_ids = Ferrite.facets(cell)[facet_id]

        for n in facet_node_ids
            push!(boundary_nodes, n)
        end
    end

    return sort(collect(boundary_nodes))
end

function compute_reaction(dh, f_int, boundary_nodes)
    r_nodes = vec(evaluate_at_grid_nodes(dh, f_int, :u))

    Rx = Float64[]
    Ry = Float64[]
    Rz = Float64[]

    for node in boundary_nodes
        push!(Rx, r_nodes[node][1])
        push!(Ry, r_nodes[node][2])
        push!(Rz, r_nodes[node][3])
    end

    return Rx, Ry, Rz
end
````

## Material parameters

The Lamé parameters follow from Young's modulus and Poisson's ratio:
``\mu = E / (2(1+\nu))`` and ``\lambda = E\nu / ((1+\nu)(1-2\nu))``.

````julia
E_mod = 1.0
ν = 0.4

μ = E_mod / (2 * (1 + ν))
λ = (E_mod * ν) / ((1 + ν) * (1 - 2ν))

mp = NeoHooke(μ, λ)
````

## Problem definition for FESolvers.jl

FESolvers.jl separates the *solver* (time stepping and Newton iterations) from the *problem*.
The problem type `NeoHookeProblem` bundles the model definition `def` (DofHandler,
ConstraintHandler, material), a working buffer `buf` (cell values, tangent `K`, residual `r`,
unknowns `u`, current time) and a post-processing container `post`. Here `post` also stores the
internal force vector of each step for the reaction force evaluation.

````julia
mutable struct NeoHookePost
    solutions::Vector{Vector{Float64}}
    times::Vector{Float64}
    reactions::Vector{Vector{Float64}}
end

NeoHookePost() = NeoHookePost(Vector{Float64}[], Float64[], Vector{Float64}[])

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

function build_buffer(model::NeoHookeModel)
    cv, fv = create_values()

    K = allocate_matrix(model.dh)
    r = zeros(ndofs(model.dh))
    u = zeros(ndofs(model.dh))

    return NeoHookeBuffer(cv, K, r, u, [0.0])
end

build_problem(def::NeoHookeModel) = NeoHookeProblem(def, build_buffer(def), NeoHookePost())
````

### FESolvers interface functions

- `getunknowns`, `getresidual`, `getjacobian` expose ``\mathbf{u}``, ``\mathbf{r}`` and
  ``\mathbf{K}`` to the solver.
- `update_to_next_step!` (start of each time step) evaluates the Dirichlet conditions at the new
  time and writes the prescribed values into ``\mathbf{u}``.
- `update_problem!` (each Newton iteration) adds the increment ``\Delta\mathbf{u}``, zeroed at
  constrained DOFs, to ``\mathbf{u}`` and reassembles ``\mathbf{K}`` and ``\mathbf{r}`` with
  homogeneous constraints. On the first call of a step ``\Delta\mathbf{u}`` is `nothing`.
- `calculate_convergence_measure` is the residual norm over the free DOFs.
- `postprocess!` (initial state and every converged step) stores the solution, the time and the
  internal force vector used for the reaction force.

````julia
FESolvers.getunknowns(p::NeoHookeProblem) = p.buf.u
FESolvers.getresidual(p::NeoHookeProblem) = p.buf.r
FESolvers.getjacobian(p::NeoHookeProblem) = p.buf.K

function FESolvers.update_to_next_step!(p::NeoHookeProblem, time)
    p.buf.time .= time
    Ferrite.update!(p.def.ch, time)
    return apply!(p.buf.u, p.def.ch)
end

function FESolvers.update_problem!(p::NeoHookeProblem, Δu, _)
    if !isnothing(Δu)
        apply_zero!(Δu, p.def.ch)
        p.buf.u .+= Δu
    end

    assemble_global!(p.buf.K, p.buf.r, p.def.dh, p.buf.cv, p.def.material, p.buf.u)

    return apply_zero!(p.buf.K, p.buf.r, p.def.ch)
end

FESolvers.calculate_convergence_measure(p::NeoHookeProblem, args...) =
    norm(FESolvers.getresidual(p)[free_dofs(p.def.ch)])

function FESolvers.postprocess!(p::NeoHookeProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    push!(p.post.times, p.buf.time[1])

    f_int = assemble_internal_forces(p.def.dh, p.buf.cv, p.def.material, p.buf.u)

    return push!(p.post.reactions, copy(f_int))
end

FESolvers.handle_converged!(::NeoHookeProblem) = nothing
````

## Build and solve

The `QuasiStaticSolver` combines a `NewtonSolver` (residual tolerance ``10^{-6}``, at most 30
iterations) with a `FixedTimeStepper` taking 10 steps of ``\Delta t = 0.1``, so the full
displacement is reached at ``t = 1``.

````julia
def = NeoHookeModel()
problem = build_problem(def)

solver = QuasiStaticSolver(
    NewtonSolver(; tolerance = 1.0e-6, maxiter = 30),
    FixedTimeStepper(; num_steps = 10, Δt = 0.1, t_start = 0.0)
)

solve_problem!(problem, solver)
````

## Post-processing: displacements

For each stored step (the initial state plus the 10 load steps) the displacement field is
evaluated at the grid nodes, giving nodal displacement vectors, their magnitudes and the maximum
magnitude per step.

````julia
function solution(dh, disp, numSteps)
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps)
    ut_mag_max = zeros(Float64, numSteps)

    for step in 1:numSteps
        U = disp[step]

        u_nodes = vec(evaluate_at_grid_nodes(dh, U, :u))

        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)

        disp_points = [
            Point{3, Float64}([ux[j], uy[j], uz[j]]) for j in eachindex(ux)]

        UT[step] = disp_points
        UT_mag[step] = norm.(disp_points)
        ut_mag_max[step] = maximum(UT_mag[step])
    end

    return UT, UT_mag, ut_mag_max
end

disp = problem.post.solutions
numSteps = length(problem.post.times)

UT, UT_mag, ut_mag_max = solution(problem.def.dh, disp, numSteps)
````

## Reaction force curve

The total reaction force on the top face at each step is the sum of the ``z``-components of the
internal nodal forces over all top-face nodes:

```math
F_z = \sum_{a \in \Gamma_{\text{top}}} f^{\text{int}}_{a,z} .
```

````julia
top_nodes = get_boundary_nodes(grid, getfacetset(grid, "top"))

Fz_curve = zeros(numSteps)
time_curve = zeros(numSteps)

for i in 1:numSteps
    _, _, Rz = compute_reaction(problem.def.dh, problem.post.reactions[i], top_nodes)

    Fz_curve[i] = sum(Rz)
    time_curve[i] = problem.post.times[i]
end
````

## Visualization

The figure has three panels: the deformed cube coloured by displacement magnitude, the reaction
force versus pseudo-time, and the reaction force versus the maximum nodal displacement. A slider
selects the step (0 = undeformed); it updates the mesh and moves a marker along both curves.

````julia
numInc = length(UT)

scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:numInc]

min_p = minp([minp(Vi) for Vi in VT])
max_p = maxp([maxp(Vi) for Vi in VT])

incRange = 0:(numInc - 1)

fig = Figure(size = (1600, 800))
stepStart = 1

ax1 = AxisGeom(
    fig[1, 1],
    title = "Step: $stepStart",
    limits = (min_p[1], max_p[1], min_p[2], max_p[2], min_p[3], max_p[3])
)

hp1 = meshplot!(
    ax1,
    Fb,
    VT[stepStart + 1];
    strokewidth = 2,
    color = UT_mag[stepStart + 1],
    transparency = false,
    colormap = Reverse(:Spectral),
    colorrange = (0.0, maximum(ut_mag_max))
)

Colorbar(fig[1, 2], hp1.plots[1], label = "Displacement magnitude [mm]")
````

Force versus load-factor curve with a marker for the selected step.

````julia
ax3 = Axis(
    fig[1, 3],
    title = "Step: $stepStart",
    aspect = AxisAspect(1),
    xlabel = "Load factor (fraction of prescribed displacement)",
    ylabel = "Force [N]"
)

lines!(ax3, time_curve, Fz_curve, color = :red, linewidth = 3)

hp3 = scatter!(
    ax3,
    Point{2, Float64}(time_curve[stepStart + 1], Fz_curve[stepStart + 1]),
    markersize = 15,
    color = :red
)
````

Force-displacement curve with a marker for the selected step.

````julia
ax4 = Axis(
    fig[1, 4],
    title = "Step: $stepStart",
    aspect = AxisAspect(1),
    xlabel = "Max displacement [mm]",
    ylabel = "Force [N]"
)

lines!(ax4, ut_mag_max, Fz_curve, color = :blue, linewidth = 3)

hp4 = scatter!(
    ax4,
    Point{2, Float64}(ut_mag_max[stepStart + 1], Fz_curve[stepStart + 1]),
    markersize = 15,
    color = :blue
)
````

The slider callback updates all three panels for the selected step.

````julia
hSlider = Slider(fig[2, :], range = incRange, startvalue = stepStart, linewidth = 30)

on(hSlider.value) do stepIndex
    i = stepIndex + 1

    hp1[1] = GeometryBasics.Mesh(VT[i], Fb)
    hp1.color = UT_mag[i]

    hp3[1] = Point{2, Float64}(time_curve[i], Fz_curve[i])
    hp4[1] = Point{2, Float64}(ut_mag_max[i], Fz_curve[i])

    ax1.title = "Step: $stepIndex"
    ax3.title = "Step: $stepIndex"
    ax4.title = "Step: $stepIndex"
end

slidercontrol(hSlider, ax1)

screen = display(GLMakie.Screen(), fig)
GLMakie.set_title!(screen, "Neo-Hookean - Reaction Force")
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

