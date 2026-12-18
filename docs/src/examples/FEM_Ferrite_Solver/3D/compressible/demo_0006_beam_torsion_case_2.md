# Torsion of a neo-Hookean beam about its centroidal axis

This example is a second torsion benchmark, adapted from the
[FElupe](https://felupe.readthedocs.io/en/stable/) documentation. It twists a straight beam with a square
``10 \times 10`` cross-section and length 40 through a full ``360^\circ`` turn. The beam axis is the ``z`` axis,
and the cross-section is centred on it. The material is a compressible neo-Hookean solid, and the beam is
meshed with linear hexahedra. The bottom face is clamped. The top face is rotated rigidly about the ``z`` axis
through prescribed Dirichlet displacements, and its axial displacement is held at zero. The nonlinear problem
is solved incrementally with a hand-written Newton–Raphson loop. The tangent is obtained by automatic
differentiation of the strain-energy density. An interactive slider plot shows the deformed beam coloured by
displacement magnitude.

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
````

Activate the GLMakie backend and close any windows left open from earlier runs.

````julia
GLMakie.activate!()
GLMakie.closeall()
````

## Mesh

A structured hexahedral grid on ``[-5, 5] \times [-5, 5] \times [0, 40]``. With this box the beam axis
coincides with the ``z`` axis, so the rotation below can be written about the origin. Ferrite's
`generate_grid` defines the facet sets `"bottom"` (``z = 0``) and `"top"` (``z = 40``).

````julia
function create_grid(nx, ny, nz)
    left  = Ferrite.Vec(-5.0, -5.0, 0.0)
    right = Ferrite.Vec( 5.0,  5.0, 40.0)

    return generate_grid(Hexahedron, (nx, ny, nz), left, right)
end

Lx, Ly, Lz = 10.0, 10.0, 40.0

nx, ny, nz = 5, 5, 20

grid = create_grid(nx, ny, nz)
````

## Finite element values

The displacement field uses trilinear vector Lagrange interpolation, and volume integrals use a
``2 \times 2 \times 2`` Gauss rule. Facet values are created but are not used, because no tractions are applied.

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

A single three-component displacement field `:u`.

````julia
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefHexahedron, 1}()^3)
    Ferrite.close!(dh)
    return dh
end
````

## Boundary conditions

The top face rotates rigidly about the ``z`` axis by ``\theta = 2\pi t``, where the pseudo-time is
``t \in [0, 1]``. A point ``(x, y, z)`` moves to

```math
x' = x\cos\theta - y\sin\theta, \qquad y' = x\sin\theta + y\cos\theta,
```

so the prescribed displacement is ``\mathbf{u} = (x' - x,\ y' - y,\ 0)``.

````julia
function rotation_top(X, t)
    θ = 2π * t

    x, y, z = X

    x_new = x * cos(θ) - y * sin(θ)
    y_new = x * sin(θ) + y * cos(θ)

    return Ferrite.Vec{3}((x_new - x, y_new - y, 0.0))
end
````

The bottom face is fully clamped and the top face follows `rotation_top`. All three displacement
components are constrained on both faces.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0, 0.0, 0.0], [1, 2, 3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> rotation_top(x, t), [1, 2, 3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end
````

## Material model

Compressible neo-Hookean strain energy in terms of the deformation gradient:

```math
\Psi(\mathbf{F}) = \frac{\mu}{2}(I_1 - 3) - \mu \ln J + \frac{\lambda}{2} (\ln J)^2,
\qquad I_1 = \mathrm{tr}(\mathbf{F}^T\mathbf{F}),\quad J = \det\mathbf{F}.
```

````julia
struct NeoHooke
    μ::Float64
    λ::Float64
end

function Ψ(F, mp::NeoHooke)
    μ = mp.μ
    λ = mp.λ
    Ic = tr(tdot(F))
    J = det(F)
    return μ / 2 * (Ic - 3) - μ * log(J) + λ / 2 * (log(J))^2
end
````

Automatic differentiation (`Tensors.hessian`) gives the first Piola–Kirchhoff stress
``\mathbf{P} = \partial\Psi/\partial\mathbf{F}`` and the tangent ``\partial^2\Psi/\partial\mathbf{F}^2``.

````julia
function constitutive_driver(F, mp::NeoHooke)
    ∂²Ψ∂F², ∂Ψ∂F = Tensors.hessian(y -> Ψ(y, mp), F, :all)
    return ∂Ψ∂F, ∂²Ψ∂F²
end;
````

## Element assembly

At every quadrature point, ``\mathbf{F} = \mathbf{I} + \nabla\mathbf{u}`` is evaluated. The element then
accumulates the internal force vector ``g_i = \int \nabla\delta\mathbf{u}_i : \mathbf{P}\,\mathrm{d}\Omega`` and
the consistent tangent
``K_{ij} = \int \nabla\delta\mathbf{u}_i : \frac{\partial\mathbf{P}}{\partial\mathbf{F}} : \nabla\delta\mathbf{u}_j\,\mathrm{d}\Omega``.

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

        ∂Ψ∂F, ∂²Ψ∂F² = constitutive_driver(F, mp)
        P = ∂Ψ∂F

        # Loop over test functions
        for i in 1:ndofs
            ∇δui = shape_gradient(cv, qp, i)

            ge[i] += (∇δui ⊡ P) * dΩ

            ∇δui∂P∂F = ∇δui ⊡ ∂²Ψ∂F²
            for j in 1:ndofs
                ∇δuj = shape_gradient(cv, qp, j)

                ke[i, j] += (∇δui∂P∂F ⊡ ∇δuj) * dΩ
            end
        end
    end
    return
end;
````

## Global assembly

Loop over all cells and scatter the element stiffness matrices and residuals into the global sparse
matrix `K` and vector `g`.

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

## Incremental Newton–Raphson solver

The Lamé parameters are computed from ``E`` and ``\nu`` as
``\mu = E/(2(1+\nu))`` and ``\lambda = E\nu/((1+\nu)(1-2\nu))``. The pseudo-time is advanced in `numSteps`
equal increments up to `displacement_prescribed`. At each increment, the rotation boundary condition is
updated and Newton iterations are performed: assemble ``\mathbf{K}`` and ``\mathbf{g}``, check the residual
norm on the free degrees of freedom, and solve for the correction ``\Delta\Delta\mathbf{u}`` with
a sparse direct solver (`K \ g`). The converged nodal displacements of every step are returned for visualisation.

````julia
function solve(E, ν, grid, displacement_prescribed, numSteps)

    # Material
    μ = E / (2 * (1 + ν))
    λ = (E * ν) / ((1 + ν) * (1 - 2ν))
    mp = NeoHooke(μ, λ)

    # FEM setup
    dh = create_dofhandler(grid)
    dbcs = create_bc(dh)
    cv, _ = create_values()

    nd = ndofs(dh)

    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)

    # Newton vectors: converged state, current iterate, step increment, and Newton correction
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    K = allocate_matrix(dh)
    g = zeros(nd)

    # Solver parameters
    NEWTON_TOL = 1.0e-8
    NEWTON_MAXITER = 100

    Tf = displacement_prescribed
    Δt = Tf / numSteps

    # Initial condition
    apply!(un, dbcs)
    u .= un

    # Time stepping
    for (step, t) in enumerate(0.0:Δt:Tf)
        println("\n=== Time step $step, t = $t ===")

        Ferrite.update!(dbcs, t)

        fill!(Δu, 0.0)
        newton_itr = 0

        while true
            u .= un .+ Δu
            apply!(u, dbcs)

            assemble_global!(K, g, dh, cv, mp, u)

            normg = norm(g[Ferrite.free_dofs(dbcs)])
            if normg < NEWTON_TOL
                println("  Converged in $newton_itr iterations")
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Newton failed to converge at time t = $t")
            end

            apply_zero!(K, g, dbcs)

            ΔΔu .= K \ g
            apply_zero!(ΔΔu, dbcs)

            Δu .-= ΔΔu
            newton_itr += 1
        end

        un .= u

        # Postprocessing: nodal displacement vectors and their magnitudes
        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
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
````

## Running the simulation

Convert the grid to Comodo format for plotting. This gives the node coordinates `V` and the boundary faces
`Fb`. The variable `E` is then reused for Young's modulus.

````julia
E, V, F, Fb, Cb = FerriteToComodo(grid)
````

Material parameters, followed by the load factor: a final pseudo-time of 1 corresponds to one full turn of
the top face, applied in 50 increments.

````julia
E = 10.0
ν = 0.3

displacement_prescribed = 1.0
numSteps = 50
UT, UT_mag, ut_mag_max = solve(E, ν, grid, displacement_prescribed, numSteps)
numInc = length(UT)
````

## Visualisation

Build the deformed coordinates for every step and fixed axis limits that enclose all of them.

````julia
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps + 1)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

Plot the boundary surface coloured by displacement magnitude, with a slider that steps through the load
increments.

````julia
fig_disp = Figure(size = (1000, 600))
stepStart = 1 # Start at undeformed
ax3 = AxisGeom(fig_disp[1, 1], title = "Step: $stepStart")

xlims!(ax3, min_p[1], max_p[1])
ylims!(ax3, min_p[2], max_p[2])
zlims!(ax3, min_p[3], max_p[3])

hp = meshplot!(
    ax3, Fb, VT[stepStart + 1];
    strokewidth = 0.5,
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
````

To export an animation instead, uncomment the `record` block below.

````julia
# record(fig_disp, "beam_twist.gif", 1:(numSteps+1); framerate=10) do i
#     stepIndex = i - 1
#     set_close_to!(hSlider, stepIndex)
# end
display(GLMakie.Screen(), fig_disp)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

