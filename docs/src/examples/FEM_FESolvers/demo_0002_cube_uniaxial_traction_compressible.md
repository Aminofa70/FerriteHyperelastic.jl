# Uniaxial traction on a compressible Neo-Hookean cube (FESolvers.jl)

In this tutorial a ``5 \times 5 \times 5`` cube of trilinear hexahedra (``10 \times 10 \times 10``
elements) is loaded in tension by a surface traction on its top face. The traction points in the
``+z`` direction, and its magnitude ``t = 0.6`` is applied per unit *deformed* area. Because the
top face shrinks as the cube stretches, the resulting reference-configuration load depends on the
deformation, and its linearisation enters the tangent stiffness.

The material is a compressible Neo-Hookean solid. Symmetry conditions on three orthogonal faces
allow free lateral contraction. Ferrite.jl provides the discretisation and assembly. The load is
applied in 10 equal increments, and the nonlinear equations are solved with
[FESolvers.jl](https://github.com/KnutAM/FESolvers.jl).

## Packages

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

Activate the GLMakie backend and close any open windows.

````julia
GLMakie.activate!()
GLMakie.closeall()
````

## Mesh

`hexbox` (Comodo) creates the hexahedral mesh, with nodes `V`, elements `E`, all element faces `F`,
boundary faces `Fb` and boundary labels `Cb`. The labelled faces become named facet sets of the
Ferrite grid: `bottom`, `top`, `front` and `left`.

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

Trilinear vector Lagrange interpolation is used for the displacement. `CellValues` handle the volume
integrals, and `FacetValues` handle the surface integral of the traction on the top face.

````julia
function create_values()
    order = 1
    dim = 3
    ip = Lagrange{RefHexahedron, order}()^dim
    qr = QuadratureRule{RefHexahedron}(3)
    qr_face = FacetQuadratureRule{RefHexahedron}(2)
    cell_values = CellValues(qr, ip)
    facet_values = FacetValues(qr_face, ip)
    return cell_values, facet_values
end
````

## Degrees of freedom and boundary conditions

A single displacement field `:u` is distributed over the grid. The Dirichlet conditions are pure
symmetry conditions: ``u_z = 0`` on the bottom, ``u_y = 0`` on the front and ``u_x = 0`` on the left
face. The loading comes from the traction alone.

````julia
function create_dofhandler(grid)
    dh = DofHandler(grid)
    add!(dh, :u, Lagrange{RefHexahedron, 1}()^3)
    close!(dh)
    return dh
end

function create_bc(dh)
    ch = ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1]))
    close!(ch)
    return ch
end
````

## Constitutive model

Compressible Neo-Hookean strain energy in terms of ``\mathbf{C} = \mathbf{F}^T\mathbf{F}``,
``I_1 = \mathrm{tr}\,\mathbf{C}`` and ``J = \sqrt{\det\mathbf{C}}``:

```math
\Psi(\mathbf{C}) = \frac{\mu}{2}(I_1 - 3) - \mu \ln J + \frac{\lambda}{2} (\ln J)^2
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

Automatic differentiation gives the second Piola–Kirchhoff stress
``\mathbf{S} = 2\,\partial\Psi/\partial\mathbf{C}`` and its tangent
``\partial\mathbf{S}/\partial\mathbf{C} = 2\,\partial^2\Psi/\partial\mathbf{C}^2``.

````julia
function constitutive_driver(C, mp::NeoHooke)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end
````

## Element assembly

The element residual is internal minus external force:

```math
g_i = \int_{\Omega_0} \nabla\delta\mathbf{u}_i : \mathbf{P}\,\mathrm{d}\Omega
    - \int_{\Gamma_{N,0}} \delta\mathbf{u}_i \cdot \mathbf{T}_0\,\mathrm{d}\Gamma
```

The volume part and its tangent (with ``\mathbf{P} = \mathbf{F}\cdot\mathbf{S}``) are the same as
in the displacement-driven example. For the surface part, the prescribed traction
``\mathbf{t} = t_{\text{time}}\,\mathbf{t}_n`` acts on the deformed area ``\mathrm{d}a``. Nanson's
formula gives ``\mathrm{d}a = J\sqrt{\alpha}\,\mathrm{d}A`` with
``\alpha = \mathbf{N}\cdot\mathbf{C}^{-1}\cdot\mathbf{N}``, where ``\mathbf{N}`` is the reference
normal. The equivalent nominal traction is therefore

```math
\mathbf{T}_0 = J\sqrt{\alpha}\;\mathbf{t}
```

Its directional derivative with respect to the displacement uses
``\delta J = J\,\mathbf{F}^{-T}:\delta\mathbf{F}`` and
``\delta\alpha = -\mathbf{m}\cdot\delta\mathbf{C}\cdot\mathbf{m}``, where
``\mathbf{m} = \mathbf{C}^{-1}\mathbf{N}``. The result is subtracted from the stiffness matrix,
because the load depends on the deformation.

````julia
function assemble_element!(ke, ge, cell, cv, fv, mp, ue, ΓN, tn, time)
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

    # Follower traction on Neumann boundary
    tn_current = time * tn
    for facet in 1:nfacets(cell)
        if FacetIndex(cellid(cell), facet) in ΓN
            reinit!(fv, cell, facet)
            for q_point in 1:getnquadpoints(fv)
                ∇u = function_gradient(fv, q_point, ue)
                F = one(∇u) + ∇u
                J = det(F)
                FinvT = inv(F)'
                C = F' ⋅ F
                Cinv = inv(C)
                N₀ = getnormal(fv, q_point)
                # α = N₀ ⋅ C⁻¹ ⋅ N₀
                m = Cinv ⋅ N₀
                α = N₀ ⋅ m
                sqrtα = sqrt(α)
                Φ = J * sqrtα
                T0 = Φ * tn_current
                dΓ0 = getdetJdV(fv, q_point)
                for i in 1:ndofs
                    δui = shape_value(fv, q_point, i)
                    ge[i] -= (δui ⋅ T0) * dΓ0
                    for j in 1:ndofs
                        ∇δuj = shape_gradient(fv, q_point, j)
                        δF = ∇δuj
                        δJ = J * (FinvT ⊡ δF)
                        δC = δF' ⋅ F + F' ⋅ δF
                        δα = -(m ⋅ (δC ⋅ m))
                        δΦ = sqrtα * δJ + (J / (2 * sqrtα)) * δα
                        δT0 = δΦ * tn_current
                        ke[i, j] -= (δui ⋅ δT0) * dΓ0
                    end
                end
            end
        end
    end
    return
end
````

The global assembly loops over all cells and scatters element contributions into `K` and `g`.

````julia
function assemble_global!(K, g, dh, cv, fv, mp, u, ΓN, tn, time)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    ge = zeros(n)
    assembler = start_assemble(K, g)

    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        ue = u[global_dofs]
        assemble_element!(ke, ge, cell, cv, fv, mp, ue, ΓN, tn, time)
        assemble!(assembler, global_dofs, ke, ge)
    end
    return
end
````

## Problem definition for FESolvers

The problem object passed to FESolvers has three parts:
- `def` (`NeoHookeModel`): the fixed definition: DOF handler, constraints, material, the Neumann
  facet set `ΓN` and the reference traction vector `tn`;
- `buf` (`NeoHookeBuffer`): working storage: element and facet values, tangent `K`, residual `r`,
  unknowns `u` and the current time;
- `post` (`NeoHookePost`): the solution vector and time of every converged step.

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

struct NeoHookeModel{FS}
    dh::DofHandler
    ch::ConstraintHandler
    material::NeoHooke
    ΓN::FS
    tn::Ferrite.Vec{3, Float64}
end

struct NeoHookeBuffer{CV, FV, KT, T}
    cv::CV
    fv::FV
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
    return NeoHookeBuffer(cv, fv, K, r, u, [0.0])
end

function build_problem(def::NeoHookeModel)
    return NeoHookeProblem(def, build_buffer(def), NeoHookePost())
end
````

## FESolvers interface

`QuasiStaticSolver` advances the pseudo-time ``t`` and, in every step, finds ``\mathbf{u}`` such
that ``\mathbf{r}(\mathbf{u}, t) = \mathbf{0}``. It calls our functions in a fixed order:
`update_to_next_step!` at the start of a step, then `update_problem!` in every Newton iteration
(followed by `calculate_convergence_measure`), and `postprocess!` / `handle_converged!` once the
step has converged.

The accessors give FESolvers direct access to the unknowns, the residual and the Jacobian.

````julia
FESolvers.getunknowns(p::NeoHookeProblem) = p.buf.u
FESolvers.getresidual(p::NeoHookeProblem) = p.buf.r
FESolvers.getjacobian(p::NeoHookeProblem) = p.buf.K
````

At a new step we store the time, which scales the traction in the assembly, and update the
constraint handler. All prescribed displacements are zero here, so `u` does not have to be
modified.

````julia
function FESolvers.update_to_next_step!(p::NeoHookeProblem, time)
    p.buf.time .= time
    return Ferrite.update!(p.def.ch, time)
end
````

`update_problem!` adds the Newton increment `Δu`, which is `nothing` on the first call of each
step, with its constrained entries zeroed. It then reassembles `K` and `r` at the current state and
applies homogeneous constraints to the linear system. The third argument (an update specification)
is ignored, so both are always reassembled.

````julia
function FESolvers.update_problem!(p::NeoHookeProblem, Δu, _)
    if !isnothing(Δu)
        apply_zero!(Δu, p.def.ch)
        p.buf.u .+= Δu
    end
    assemble_global!(
        p.buf.K, p.buf.r, p.def.dh, p.buf.cv, p.buf.fv,
        p.def.material, p.buf.u, p.def.ΓN, p.def.tn, p.buf.time[1]
    )
    return apply_zero!(p.buf.K, p.buf.r, p.def.ch)
end
````

Convergence is checked with the residual norm over the free DOFs.

````julia
function FESolvers.calculate_convergence_measure(p::NeoHookeProblem, args...)
    return norm(FESolvers.getresidual(p)[free_dofs(p.def.ch)])
end
````

Each converged state is stored, and so is the initial state, because FESolvers also calls
`postprocess!` once before the first step.

````julia
function FESolvers.postprocess!(p::NeoHookeProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    return push!(p.post.times, p.buf.time[1])
end

FESolvers.handle_converged!(::NeoHookeProblem) = nothing
````

## Material parameters

``E = 1`` and ``\nu = 0.3`` are converted to the Lamé parameters ``\mu`` and ``\lambda``.

````julia
Emod = 1.0
ν = 0.3
μ = Emod / (2(1 + ν))
λ = Emod * ν / ((1 + ν) * (1 - 2ν))
material = NeoHooke(μ, λ)
````

## Setup

````julia
dh = create_dofhandler(grid)
ch = create_bc(dh)
````

The traction acts on the top face in the ``+z`` direction with magnitude 0.6, per unit deformed
area. It is scaled by the pseudo-time, so the full value is reached at ``t = 1``.

````julia
ΓN = getfacetset(grid, "top")
traction = 0.6
tn = Ferrite.Vec{3}((0.0, 0.0, traction))
````

## Building and solving the problem

We use a full Newton–Raphson method (backslash linear solver, no line search, tangent updated in
every iteration, tolerance ``10^{-9}``) and 10 fixed load steps of ``\Delta t = 0.1``.

````julia
def = NeoHookeModel(dh, ch, material, ΓN, tn)
problem = build_problem(def)

solver = QuasiStaticSolver(
    NewtonSolver(;
        linsolver = BackslashSolver(), linesearch = NoLineSearch(),
        maxiter = 30, tolerance = 1.0e-9,
        update_jac_first = true, update_jac_each = true
    )
    ,
    FixedTimeStepper(; num_steps = 10, Δt = 0.1, t_start = 0.0)
)

solve_problem!(problem, solver)
````

## Post-processing

The stored DOF vectors are converted to nodal displacement vectors (`Point`s) and their magnitudes.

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

The deformed node coordinates are computed for every step, and the overall bounding box sets
fixed axis limits.

````julia
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

## Visualization

The deformed surface is coloured by displacement magnitude. Drag the slider to step through the
load history. Slider value 0 is the initial state.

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

