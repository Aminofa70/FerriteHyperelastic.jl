# Fiber-reinforced cube under uniaxial displacement: neo-Hookean matrix with exponential fibers

This example stretches a cube of transversely isotropic hyperelastic material. The material is a
compressible neo-Hookean matrix reinforced by a single family of fibers with an
exponential-power strain energy (the same law as FEBio's `fiber-exp-pow`). The fibers only carry
load in tension.

A ``10 \times 10 \times 10`` mm cube is meshed with linear hexahedra. Symmetry conditions are
applied on three orthogonal faces (bottom, front, left) and a displacement in ``z`` is prescribed
on the top face, giving a nominal strain of 50 % in tension (or compression). The nonlinear
problem is solved with Newton's method using **FESolvers.jl**, and the result is shown as an
interactive animation of the deformed cube coloured by displacement magnitude.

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

`hexbox` from Comodo creates a structured hexahedral mesh of the box together with its boundary
faces `Fb` and their labels `Cb`. The mesh is converted to a Ferrite grid and the labelled
boundary faces are registered as facet sets (label 1 = bottom, 2 = top, 3 = front, 6 = left).
The prescribed top displacement is `strainApplied` times the sample size, with its sign set by
`loadingOption`.

````julia
sampleSize = 10.0
pointSpacing = 2.0
strainApplied = 0.5
loadingOption = "tension"

boxDim = sampleSize .* [1, 1, 1] #Dimensionsions for the box in each direction
boxEl = ceil.(Int64, boxDim ./ pointSpacing) # Number of elements to use in each direction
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

if loadingOption == "tension"
    displacement_prescribed = strainApplied * sampleSize
elseif loadingOption == "compression"
    displacement_prescribed = -strainApplied * sampleSize
end
````

## Finite element values

Trilinear vector-valued Lagrange shape functions on hexahedra with a 2×2×2 Gauss rule. Facet
values are created as well but are not needed here, since there are no traction loads.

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

A single displacement field ``\mathbf{u}`` is defined. The bottom, front and left faces are
symmetry planes (``u_z = 0``, ``u_y = 0`` and ``u_x = 0`` respectively), which removes rigid body
motion while allowing free lateral contraction. The top face is moved in ``z`` by
``u_z = t\,u_{\text{presc}}``, so the load is ramped linearly over the pseudo-time ``t \in [0, 1]``.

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

## Material model: neo-Hookean matrix with exponential fibers

The material stores the Lamé parameters ``\mu, \lambda`` of the matrix, the fiber parameters
``\xi, \alpha, \beta`` and the fiber direction in spherical angles ``\theta, \phi`` (radians).

````julia
struct NeoHookeFiber
    μ::Float64
    λ::Float64
    ξ::Float64
    α::Float64
    β::Float64
    θ::Float64  # in RADIANS
    ϕ::Float64  # in RADIANS
end
````

The matrix is a compressible neo-Hookean material written in terms of the right Cauchy-Green
tensor ``\mathbf{C} = \mathbf{F}^T\mathbf{F}``:

```math
\Psi_m = \frac{\mu}{2}(I_1 - 3) - \mu\ln J + \frac{\lambda}{2}(\ln J)^2,
\qquad I_1 = \mathrm{tr}\,\mathbf{C},\quad J = \sqrt{\det\mathbf{C}} .
```

````julia
function Ψ_matrix(C, mp::NeoHookeFiber)
    μ = mp.μ
    λ = mp.λ
    Ic = tr(C)
    J = sqrt(det(C))
    return μ / 2 * (Ic - 3) - μ * log(J) + λ / 2 * (log(J))^2
end
````

The fiber direction in the reference configuration is
``\mathbf{n}_0 = (\cos\theta\sin\phi,\ \sin\theta\sin\phi,\ \cos\phi)`` and its squared stretch is
``I_n = \mathbf{n}_0\cdot\mathbf{C}\,\mathbf{n}_0``. With ``x = \langle I_n - 1\rangle`` (Macaulay
bracket, so fibers resist only stretching) the fiber energy is

```math
\Psi_f = \frac{\xi}{\alpha\beta}\left(\exp\left[\alpha x^{\beta}\right] - 1\right),
```

which tends to the power law ``\Psi_f = \frac{\xi}{\beta} x^{\beta}`` as ``\alpha \to 0``; that
limit is handled explicitly to avoid division by zero.

````julia
function Ψ_fiber(C, mp::NeoHookeFiber)
    n_r = Ferrite.Vec{3}((cos(mp.θ) * sin(mp.ϕ), sin(mp.θ) * sin(mp.ϕ), cos(mp.ϕ)))
    Iₙ = n_r ⋅ (C ⋅ n_r)
    λ₀ = 1.0
    I₀ = sqrt(λ₀)
    x = max(Iₙ - I₀, 0.0)  # tension only (Heaviside built in)
    if mp.α ≈ 0.0
        # Power law limit: lim α→0 of (ξ/(αβ))(exp(α x^β) - 1) = (ξ/β) x^β
        return (mp.ξ / mp.β) * x^mp.β
    else
        return (mp.ξ / (mp.α * mp.β)) * (exp(mp.α * x^mp.β) - 1.0)
    end
end
````

The total strain energy is the sum ``\Psi = \Psi_m + \Psi_f``.

````julia
function Ψ(C, mp::NeoHookeFiber)
    return Ψ_matrix(C, mp) + Ψ_fiber(C, mp)
end
````

The constitutive driver uses automatic differentiation to obtain the second Piola-Kirchhoff stress
and the material tangent:

```math
\mathbf{S} = 2\frac{\partial\Psi}{\partial\mathbf{C}}, \qquad
\frac{\partial\mathbf{S}}{\partial\mathbf{C}} = 2\frac{\partial^2\Psi}{\partial\mathbf{C}^2} .
```

````julia
function constitutive_driver(C, mp::NeoHookeFiber)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end
````

## Element and global assembly

At each quadrature point the deformation gradient ``\mathbf{F} = \mathbf{I} + \nabla\mathbf{u}``
is formed, and the first Piola-Kirchhoff stress ``\mathbf{P} = \mathbf{F}\mathbf{S}`` and its
derivative ``\partial\mathbf{P}/\partial\mathbf{F}`` (geometric part plus the material part
pushed through ``\mathbf{F}``) are computed. The element residual and tangent are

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
````

The global routine loops over all cells, extracts the element displacements and assembles the
element contributions into the sparse tangent `K` and residual `g`.

````julia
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

## Material parameters

The matrix Lamé parameters are computed from Young's modulus ``E`` and Poisson's ratio ``\nu``:
``\mu = E / (2(1+\nu))`` and ``\lambda = E\nu / ((1+\nu)(1-2\nu))``. The fiber direction lies in
the ``x``-``z`` plane, at ``\phi`` from the ``z`` axis (the loading direction).

````julia
E_mod = 1.0
ν = 0.4
μ = E_mod / (2 * (1 + ν))
λ = (E_mod * ν) / ((1 + ν) * (1 - 2ν))

# Fiber parameters
ξ = 1.0     # fiber stiffness scaling (ξ > 0)
α = 2.0     # exponential coefficient (α ≥ 0; α=0 gives power law)
β = 2.0     # power exponent (β ≥ 2; β > 2 for smooth transition)
θ = deg2rad(0.0)    # FEBio: <theta>0</theta>
ϕ = deg2rad(45.0)   # FEBio: <phi>90</phi>

mp = NeoHookeFiber(μ, λ, ξ, α, β, θ, ϕ)
````

## Problem definition for FESolvers.jl

FESolvers.jl separates the *solver* (time stepping and Newton iterations) from the *problem*
(assembly, boundary conditions, storage). The problem type `NeoHookeProblem` bundles

- `def`: the model definition (DofHandler, ConstraintHandler, material),
- `buf`: the working buffer (cell values, tangent `K`, residual `r`, unknowns `u`, current time),
- `post`: storage for the converged solution and time of every step.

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

- `getunknowns`, `getresidual`, `getjacobian` give the solver access to ``\mathbf{u}``,
  ``\mathbf{r}`` and ``\mathbf{K}``.
- `update_to_next_step!` is called at the start of each time step: it updates the Dirichlet
  values to the new time and writes them into ``\mathbf{u}``.
- `update_problem!` is called by the Newton solver with the increment ``\Delta\mathbf{u}`` (or
  `nothing` on the first call of a step). The increment is zeroed at constrained DOFs, added to
  ``\mathbf{u}``, and ``\mathbf{K}`` and ``\mathbf{r}`` are reassembled with homogeneous constraints.
- `calculate_convergence_measure` returns the residual norm over the free DOFs.
- `postprocess!` is called for the initial state and after each converged step, and stores the
  solution; `handle_converged!` needs no action here.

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
    return println("Time step $(length(p.post.times)) completed, t = $(p.buf.time[1])")
end

FESolvers.handle_converged!(::NeoHookeProblem) = nothing
````

## Build and solve

The `QuasiStaticSolver` combines a full Newton method (direct linear solves with `\`, no line
search, tangent updated at every iteration, residual tolerance ``10^{-9}``, at most 30 iterations)
with a `FixedTimeStepper` that takes 10 steps of ``\Delta t = 0.1`` from ``t = 0`` to ``t = 1``.

````julia
def = NeoHookeModel()
problem = build_problem(def)

solver = QuasiStaticSolver(
    NewtonSolver(;
        linsolver = BackslashSolver(),
        linesearch = NoLineSearch(),
        maxiter = 30,
        tolerance = 1.0e-9,
        update_jac_first = true,
        update_jac_each = true
    ),
    FixedTimeStepper(; num_steps = 10, Δt = 0.1, t_start = 0.0)
)
solve_problem!(problem, solver)
````

## Post-processing

For every stored step the displacement field is evaluated at the grid nodes. The function returns
the nodal displacement vectors, their magnitudes and the maximum magnitude per step.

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

The deformed nodal coordinates are computed for each step, and the axis limits are taken over
all steps so the view stays fixed while scrolling through the load history.

````julia
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

## Visualization

The boundary surface of the deformed cube is drawn coloured by displacement magnitude. The
slider selects the load step (0 = undeformed) and updates the geometry, colours and title.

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

