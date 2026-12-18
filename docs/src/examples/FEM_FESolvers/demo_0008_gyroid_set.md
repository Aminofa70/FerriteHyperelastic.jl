# Compression of a gyroid lattice: TPMS geometry, tetrahedral meshing and a neo-Hookean solve

This example builds a **gyroid** lattice structure, a triply periodic minimal surface (TPMS)
geometry often used for porous scaffolds and lightweight architected materials, meshes it with
linear tetrahedra, and loads it with a prescribed displacement in ``z``.

The workflow is:

1. generate the gyroid solid with Comodo's `tpms` and remesh its surface with Geogram,
2. create a volumetric tetrahedral mesh with TetGen (`tetgenmesh`),
3. find the top and bottom boundary faces geometrically,
4. solve the compressible neo-Hookean problem with Newton's method using **FESolvers.jl**,
5. visualize the deformed lattice for every load step.

The bottom face is fully clamped and the top face is displaced in ``+z`` by ``0.5`` units,
ramped linearly over 10 steps.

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
using Geogram
# GLMakie setting
GLMakie.activate!()
GLMakie.closeall()
````

## Control parameters

Young's modulus and Poisson's ratio of the base material, and the displacement applied to the
top face at the end of the load ramp.

````julia
E_youngs = 1.0
ν = 0.3

displacement_prescribed = 0.5
````

## Gyroid geometry

The gyroid level-set function is sampled on the interval ``[-0.1\pi, 4.1\pi]`` in each direction,
which covers two periods (``2\pi`` each) with a small margin. `pointSpacing` sets the target
element edge length; the sampling grid is three times finer. `tpms` with `type = :G` returns a
closed (capped) triangulated surface of the region on one side of the gyroid level set. Two
such solids are created, one at level ``-0.75`` on the positive side and one at level ``+0.75``
on the negative side, giving the two intertwined gyroid network phases.

````julia
pointSpacing = 0.5
level = 0.75
s1 = -0.1 * π
s2 = 4.1 * π
ns = spacing2numsteps(s2 - s1, pointSpacing / 3.0; close_loop = false)
x = range(s1, s2, ns)

type = :G
F1, V1 = tpms(type; x = x, level = -level, cap = true, padValue = 1.0e8, side = :positive)
F2, V2 = tpms(type; x = x, level = level, cap = true, padValue = 1.0e8, side = :negative)
````

Both surfaces are remeshed with Geogram (`ggremesh`) to obtain nearly uniform triangles with
the desired point spacing, which gives a better input for volumetric meshing.

````julia
np1 = spacing2numvertices(F1, V1, pointSpacing)
F1, V1 = ggremesh(F1, V1; nb_pts = np1)

np2 = spacing2numvertices(F2, V2, pointSpacing)
F2, V2 = ggremesh(F2, V2; nb_pts = np2)
````

## Tetrahedral meshing

TetGen needs one interior point per region so it can identify the two solids; these are found
with `faceinteriorpoint`. The surfaces are joined into one boundary description with face labels
`Cb`. The maximum tetrahedron volume in each region is the volume of a regular tetrahedron with
edge length `pointSpacing`, ``a^3 / (6\sqrt{2})``. The TetGen switches `paAqYQ` mean: mesh a
piecewise linear complex (`p`), apply region volume constraints (`a`) and attributes (`A`),
improve quality (`q`), keep the boundary surface unchanged (`Y`), and run quietly (`Q`).

````julia
V1_in = faceinteriorpoint(F1, V1, 1)
V2_in = faceinteriorpoint(F2, V2, 1)

Fb, Vb, Cb = joingeom(F1, V1, F2, V2)

V_regions = [V1_in, V2_in]

vol1 = pointSpacing^3 / (6.0 * sqrt(2.0))
region_vol = [vol1, vol1]
stringOpt = "paAqYQ"
E, V, CE, Fb, Cb = tetgenmesh(Fb, Vb; facetmarkerlist = Cb, V_regions = V_regions, region_vol = region_vol, stringOpt)
````

## Ferrite grid and boundary sets

The tetrahedral mesh is converted to a Ferrite grid. The top and bottom boundaries are found
geometrically: a boundary triangle belongs to the top (bottom) set if all its vertices lie within
`pointSpacing/2` of the maximum (minimum) ``z`` coordinate. The collected node indices are then
turned into facet sets with `boundary_facets`.

````julia
grid = ComodoToFerrite(E, V)
indicesTopNodes = Vector{Int}()
indicesBottomNodes = Vector{Int}()
Z = [v[3] for v in V]
zMax = maximum(Z)
zMin = minimum(Z)
search_tol = pointSpacing / 2.0
for f in Fb
    bTop = Z[f] .> (zMax - search_tol)
    bBottom = Z[f] .< (zMin + search_tol)
    if all(bTop)
        append!(indicesTopNodes, f)
    end
    if all(bBottom)
        append!(indicesBottomNodes, f)
    end
end
indicesTopNodes = unique(indicesTopNodes)
indicesBottomNodes = unique(indicesBottomNodes)

addfacetset!(grid, "top", boundary_facets(grid, indicesTopNodes))
addfacetset!(grid, "bottom", boundary_facets(grid, indicesBottomNodes))
````

## Finite element values

Linear vector-valued Lagrange interpolation on tetrahedra with a second-order quadrature rule.
The facet values are created but not used, since the problem has no traction loads.

````julia
function create_values()
    order = 1
    dim = 3
    ip = Lagrange{RefTetrahedron, order}()^dim
    qr = QuadratureRule{RefTetrahedron}(2)
    qr_face = FacetQuadratureRule{RefTetrahedron}(1)
    cell_values = CellValues(qr, ip)
    facet_values = FacetValues(qr_face, ip)
    return cell_values, facet_values
end
````

## Degrees of freedom and boundary conditions

One displacement field ``\mathbf{u}`` is defined. The bottom face is fully clamped, and the top
face is moved in ``z`` by ``u_z = t\,u_{\text{presc}}`` with pseudo-time ``t \in [0, 1]``; its
``x`` and ``y`` displacements are left free.

````julia
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefTetrahedron, 1}()^3)
    Ferrite.close!(dh)
    return dh
end

function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0, 0.0, 0.0], [1, 2, 3])
    add!(ch, dbc)
    # Scale: t goes 0→1, displacement goes 0→max_displacement
    dbc = Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [displacement_prescribed * t], [3])
    add!(ch, dbc)
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end
````

## Material model

A compressible neo-Hookean material in terms of the right Cauchy-Green tensor
``\mathbf{C} = \mathbf{F}^T\mathbf{F}``:

```math
\Psi(\mathbf{C}) = \frac{\mu}{2}(I_1 - 3) - \mu\ln J + \frac{\lambda}{2}(\ln J)^2,
\qquad I_1 = \mathrm{tr}\,\mathbf{C},\quad J = \sqrt{\det\mathbf{C}} .
```

The constitutive driver obtains ``\mathbf{S} = 2\,\partial\Psi/\partial\mathbf{C}`` and
``\partial\mathbf{S}/\partial\mathbf{C} = 2\,\partial^2\Psi/\partial\mathbf{C}^2`` by automatic
differentiation.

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

function constitutive_driver(C, mp::NeoHooke)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end;
````

## Element and global assembly

At each quadrature point the first Piola-Kirchhoff stress ``\mathbf{P} = \mathbf{F}\mathbf{S}``
and its derivative ``\partial\mathbf{P}/\partial\mathbf{F}`` are formed from ``\mathbf{S}`` and
``\partial\mathbf{S}/\partial\mathbf{C}``. The element residual and tangent are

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

Lamé parameters from Young's modulus and Poisson's ratio:
``\mu = E / (2(1+\nu))`` and ``\lambda = E\nu / ((1+\nu)(1-2\nu))``.

````julia
μ = E_youngs / (2 * (1 + ν))
λ = (E_youngs * ν) / ((1 + ν) * (1 - 2ν))
mp = NeoHooke(μ, λ)
````

## Problem definition for FESolvers.jl

FESolvers.jl separates the *solver* (time stepping and Newton iterations) from the *problem*.
The problem type `NeoHookeProblem` bundles the model definition `def` (DofHandler,
ConstraintHandler, material), a working buffer `buf` (cell values, tangent `K`, residual `r`,
unknowns `u`, current time) and a post-processing container `post` with the converged solution
and time of every step.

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
- `postprocess!` (initial state and every converged step) stores the solution and time and prints
  the largest displacement component.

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

FESolvers.calculate_convergence_measure(p::NeoHookeProblem, args...) = norm(FESolvers.getresidual(p)[free_dofs(p.def.ch)])

function FESolvers.postprocess!(p::NeoHookeProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    push!(p.post.times, p.buf.time[1])
    return println("Step $(length(p.post.times)): t = $(p.buf.time[1]), max|u| = $(maximum(abs, p.buf.u))")
end

FESolvers.handle_converged!(::NeoHookeProblem) = nothing
````

## Build and solve

The `QuasiStaticSolver` combines a full Newton method (direct linear solves with `\`, no line
search, tangent updated every iteration, residual tolerance ``10^{-6}``, at most 100 iterations)
with a `FixedTimeStepper` of `num_steps` equal steps from ``t = 0`` to ``t = 1``.

````julia
def = NeoHookeModel()
problem = build_problem(def)

num_steps = 10
Δt = 1 / num_steps

solver = QuasiStaticSolver(
    NewtonSolver(;
        linsolver = BackslashSolver(),
        linesearch = NoLineSearch(),
        maxiter = 100,
        tolerance = 1.0e-6,
        update_jac_first = true,
        update_jac_each = true
    ),
    FixedTimeStepper(; num_steps = num_steps, Δt = Δt, t_start = 0.0)
)

solve_problem!(problem, solver)
````

## Post-processing

For each stored step (initial state plus the load steps) the displacement field is evaluated at
the grid nodes, giving nodal displacement vectors, their magnitudes and the maximum magnitude.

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
````

## Visualization

The deformed configuration of each step is computed by adding the nodal displacements to the
reference coordinates; the axis limits cover all steps. The lattice surface `Fb` is drawn
coloured by displacement magnitude, and a slider selects the load step (0 = undeformed).

````julia
GLMakie.closeall()
numInc = length(UT)   # = numSteps + 1

incRange = 0:(numInc - 1)

# Create displaced mesh per step (use ALL steps)
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:numInc]

min_p = minp([minp(Vi) for Vi in VT])
max_p = maxp([maxp(Vi) for Vi in VT])

fig2 = Figure(size = (1200, 800))

stepStart = 1

ax1 = AxisGeom(
    fig2[1, 1],
    title = "Step: $stepStart",
    limits = (min_p[1], max_p[1], min_p[2], max_p[2], min_p[3], max_p[3])
)

hp1 = meshplot!(
    ax1, Fb, VT[stepStart + 1];   # shift index
    strokewidth = 1,
    color = UT_mag[stepStart + 1],
    transparency = false,
    colormap = Reverse(:Spectral),
    colorrange = (0.0, maximum(ut_mag_max))
)

Colorbar(fig2[1, 2], hp1.plots[1], label = "Displacement magnitude [mm]")

hSlider2 = Slider(
    fig2[2, :],
    range = incRange,
    startvalue = stepStart,
    linewidth = 30
)

on(hSlider2.value) do stepIndex
    i = stepIndex + 1   # 0-based → 1-based

    hp1[1] = GeometryBasics.Mesh(VT[i], Fb)
    hp1.color = UT_mag[i]

    ax1.title = "Step: $stepIndex"
end

screen = display(GLMakie.Screen(), fig2)
GLMakie.set_title!(screen, "FEBio example")
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

