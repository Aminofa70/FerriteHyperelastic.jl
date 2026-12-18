# Follower pressure on a compressible Neo-Hookean cube (FESolvers.jl)

A ``5 \times 5 \times 5`` cube meshed with ``5 \times 5 \times 5`` trilinear hexahedra is compressed
by a uniform pressure ``p = 0.5`` on its top face. The pressure is a *follower* load: it always
acts normal to the deformed surface and per unit deformed area. The equivalent
reference-configuration traction therefore depends on the deformation, which gives an extra
(load-stiffness) contribution to the tangent matrix.

The material is a compressible Neo-Hookean solid. Symmetry conditions on three orthogonal faces
let the cube expand laterally. Ferrite.jl handles the discretisation, and
[FESolvers.jl](https://github.com/KnutAM/FESolvers.jl) applies the load in 10 increments and solves
each one with Newton–Raphson iterations.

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

`hexbox` returns elements `E`, nodes `V`, all element faces `F`, boundary faces `Fb` and boundary
labels `Cb`. The labelled boundary faces are added to the Ferrite grid as named facet sets.

````julia
boxDim = [5, 5, 5]
boxEl = [5, 5, 5]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
grid = ComodoToFerrite(E, V)

Fb_bottom = Fb[Cb .== 1]
addface!(grid, "bottom", Fb_bottom)

Fb_front = Fb[Cb .== 3]
addface!(grid, "front", Fb_front)

Fb_top = Fb[Cb .== 2]
addface!(grid, "top", Fb_top)

Fb_left = Fb[Cb .== 6]
addface!(grid, "left", Fb_left)
````

## Finite element values

Trilinear vector Lagrange shape functions. `CellValues` handle the volume integrals and
`FacetValues` the pressure integral on the top face.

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

One displacement field `:u`. Only symmetry conditions are prescribed: ``u_z = 0`` on the bottom,
``u_y = 0`` on the front and ``u_x = 0`` on the left face.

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

Compressible Neo-Hookean strain energy, with ``I_1 = \mathrm{tr}\,\mathbf{C}`` and
``J = \sqrt{\det\mathbf{C}}``:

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

Automatic differentiation gives ``\mathbf{S} = 2\,\partial\Psi/\partial\mathbf{C}`` and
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

The residual is internal force minus external (pressure) force:

```math
g_i = \int_{\Omega_0} \nabla\delta\mathbf{u}_i : \mathbf{P}\,\mathrm{d}\Omega
    - \int_{\Gamma_{N,0}} \delta\mathbf{u}_i \cdot \mathbf{T}_0\,\mathrm{d}\Gamma
```

A pressure acts against the current outward normal: ``\mathbf{t}\,\mathrm{d}a = -p\,\mathbf{n}\,\mathrm{d}a``.
Nanson's formula ``\mathbf{n}\,\mathrm{d}a = J\mathbf{F}^{-T}\mathbf{N}\,\mathrm{d}A`` maps this
to the reference configuration:

```math
\mathbf{T}_0 = J\,\mathbf{F}^{-T}\cdot(-p\,\mathbf{N})
```

Its linearisation, with ``\delta(J\mathbf{F}^{-T}) = J(\mathbf{F}^{-T}:\delta\mathbf{F})\mathbf{F}^{-T} - J\mathbf{F}^{-T}\delta\mathbf{F}^{T}\mathbf{F}^{-T}``,
gives the load-stiffness term, which is subtracted from the element tangent:

```math
\delta\mathbf{T}_0 = J\left[(\mathbf{F}^{-T}:\delta\mathbf{F})\,\mathbf{F}^{-T}
  - \mathbf{F}^{-T}\delta\mathbf{F}^{T}\mathbf{F}^{-T}\right]\cdot(-p\,\mathbf{N})
```

The pressure is scaled by the pseudo-time `time` (0 to 1).

````julia
function assemble_element!(ke, ge, cell, cv, fv, mp, ue, ΓN, pressure, time)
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
    pressure_current = time * pressure
    for facet in 1:nfacets(cell)
        if FacetIndex(cellid(cell), facet) in ΓN
            reinit!(fv, cell, facet)
            for q_point in 1:getnquadpoints(fv)
                ∇u = function_gradient(fv, q_point, ue)
                F = one(∇u) + ∇u
                J = det(F)
                FinvT = inv(F)'
                pressure_val = - pressure_current * getnormal(fv, q_point)
                T0 = J * (FinvT ⋅ pressure_val)
                dΓ0 = getdetJdV(fv, q_point)

                for i in 1:ndofs
                    δui = shape_value(fv, q_point, i)
                    ge[i] -= (δui ⋅ T0) * dΓ0

                    for j in 1:ndofs
                        ∇δuj = shape_gradient(fv, q_point, j)
                        δF = ∇δuj
                        term1 = (FinvT ⊡ δF) * (FinvT ⋅ pressure_val)
                        term2 = FinvT ⋅ (δF' ⋅ (FinvT ⋅ pressure_val))
                        δT0 = J * (term1 - term2)
                        ke[i, j] -= (δui ⋅ δT0) * dΓ0
                    end
                end
            end
        end
    end
    return
end
````

The global assembly loops over the cells and scatters element contributions into `K` and `g`.

````julia
function assemble_global!(K, g, dh, cv, fv, mp, u, ΓN, pressure, time)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    ge = zeros(n)
    assembler = start_assemble(K, g)

    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        ue = u[global_dofs]
        assemble_element!(ke, ge, cell, cv, fv, mp, ue, ΓN, pressure, time)
        assemble!(assembler, global_dofs, ke, ge)
    end
    return
end
````

## Problem definition for FESolvers

The problem object combines:
- `def` (`NeoHookeModel`): DOF handler, constraints, material, loaded facet set `ΓN` and the
  pressure magnitude;
- `buf` (`NeoHookeBuffer`): element/facet values, tangent `K`, residual `r`, unknowns `u` and the
  current time;
- `post` (`NeoHookePost`): stored solutions and times.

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
    pressure::Float64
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

`QuasiStaticSolver` steps through pseudo-time and solves ``\mathbf{r}(\mathbf{u}, t) = \mathbf{0}``
at each step. It calls `update_to_next_step!` at the start of the step and `update_problem!` plus
`calculate_convergence_measure` in each Newton iteration. Once the step converges, it calls
`postprocess!` and `handle_converged!`. The accessors below expose the unknowns, the residual and
the Jacobian.

````julia
FESolvers.getunknowns(p::NeoHookeProblem) = p.buf.u
FESolvers.getresidual(p::NeoHookeProblem) = p.buf.r
FESolvers.getjacobian(p::NeoHookeProblem) = p.buf.K
````

Store the new time (used to scale the pressure) and update the constraints. All prescribed values
are zero.

````julia
function FESolvers.update_to_next_step!(p::NeoHookeProblem, time)
    p.buf.time .= time
    return Ferrite.update!(p.def.ch, time)
end
````

Apply the Newton increment (`Δu === nothing` on the first call of a step), reassemble the tangent
and residual, and impose homogeneous constraints on the linear system. The update specification
(third argument) is ignored, so a full Newton update is always made.

````julia
function FESolvers.update_problem!(p::NeoHookeProblem, Δu, _)
    if !isnothing(Δu)
        apply_zero!(Δu, p.def.ch)
        p.buf.u .+= Δu
    end
    assemble_global!(
        p.buf.K, p.buf.r, p.def.dh, p.buf.cv, p.buf.fv,
        p.def.material, p.buf.u, p.def.ΓN, p.def.pressure, p.buf.time[1]
    )
    return apply_zero!(p.buf.K, p.buf.r, p.def.ch)
end
````

Residual norm over the free DOFs, compared against the Newton tolerance.

````julia
function FESolvers.calculate_convergence_measure(p::NeoHookeProblem, args...)
    return norm(FESolvers.getresidual(p)[free_dofs(p.def.ch)])
end
````

Store the converged displacement and time. FESolvers also calls this once before the first step.

````julia
function FESolvers.postprocess!(p::NeoHookeProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    return push!(p.post.times, p.buf.time[1])
end

FESolvers.handle_converged!(::NeoHookeProblem) = nothing
````

## Material parameters

``E = 1`` and ``\nu = 0.3`` are converted to the Lamé parameters.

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

The follower pressure ``p = 0.5`` acts on the top face and is reached at ``t = 1``.

````julia
ΓN = getfacetset(grid, "top")
pressure = 0.5
````

## Building and solving the problem

Full Newton–Raphson (direct solver, no line search, tangent updated every iteration, tolerance
``10^{-9}``) with 10 fixed load steps.

````julia
def = NeoHookeModel(dh, ch, material, ΓN, pressure)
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

Convert each stored DOF vector to nodal displacement vectors and their magnitudes.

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

Deformed coordinates per step and a common bounding box for fixed axis limits.

````julia
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

## Visualization

The deformed surface is coloured by displacement magnitude, and the slider steps through the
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

