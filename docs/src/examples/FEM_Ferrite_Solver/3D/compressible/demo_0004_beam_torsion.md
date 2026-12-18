# Large torsion of a compressible neo-Hookean beam

This example twists a rectangular hyperelastic beam through a full ``360^\circ`` turn about its
longitudinal axis. The beam has dimensions ``10 \times 40 \times 10`` along ``x``, ``y`` and ``z`` and is
discretised with linear hexahedral elements. The material is a compressible neo-Hookean solid.
One end face of the beam is fully clamped, while the opposite end face is rotated rigidly about the beam axis
through prescribed Dirichlet displacements. The nonlinear equilibrium problem is solved incrementally with a
hand-written Newton–Raphson loop. The tangent stiffness and the residual are obtained by automatic
differentiation of the strain-energy density. The final figure is an interactive viewer: a slider steps through
the deformed configurations, coloured by displacement magnitude.

## Packages

All dependencies are re-exported by `FerriteHyperelastic`: `Ferrite` for the finite element machinery,
`Comodo`/`ComodoFerrite` for mesh conversion and plotting helpers, and `GLMakie` for visualisation.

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

A structured hexahedral grid spanning the box ``[0, L_x] \times [0, L_y] \times [0, L_z]`` with
``n_x \times n_y \times n_z`` elements. Ferrite's `generate_grid` also creates the boundary facet sets
(`"left"`, `"right"`, `"front"`, `"back"`, `"bottom"`, `"top"`) that are used for the boundary conditions below.

````julia
function create_grid(Lx, Ly, Lz, nx, ny, nz)
    left = Ferrite.Vec(0.0, 0.0, 0.0)
    right = Ferrite.Vec(Lx, Ly, Lz)
    grid = generate_grid(Hexahedron, (nx, ny, nz), left, right)
    return grid
end
````

## Finite element values

The displacement field is interpolated with trilinear (first-order) vector Lagrange shape functions.
Volume integrals use a ``2 \times 2 \times 2`` Gauss rule. Facet values are also created but are not needed
here, because the problem has no traction loads.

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

A single vector-valued field `:u` (the displacement) with three components per node.

````julia
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefHexahedron, 1}()^3)
    Ferrite.close!(dh)
    return dh
end
````

Build the grid: the beam is 40 units long in ``y`` and has a ``10 \times 10`` cross-section,
meshed with ``5 \times 20 \times 5`` elements.

````julia
Lx, Ly, Lz = 10.0, 40.0, 10.0
nx, ny, nz = 5, 20, 5
grid = create_grid(Lx, Ly, Lz, nx, ny, nz)
````

## Boundary conditions

The twist is applied as a rigid rotation of the `"front"` face (``y = 0``) about the line through
the cross-section centre ``(c_x, c_z) = (L_x/2, L_z/2)``, parallel to the ``y`` axis. For a pseudo-time
``t \in [0, 1]`` the rotation angle is ``\theta = 2\pi t``, and a point ``\mathbf{X}`` is mapped to

```math
\begin{aligned}
x' &= c_x + (x - c_x)\cos\theta + (z - c_z)\sin\theta, \\
z' &= c_z - (x - c_x)\sin\theta + (z - c_z)\cos\theta,
\end{aligned}
```

so the prescribed displacement is ``\mathbf{u} = (x' - x,\ 0,\ z' - z)``. The axial displacement of the
face is fixed to zero.

````julia
function rotation_front(X, t; Lx = 10.0, Lz = 10.0)
    θ = 2π * t  # full 360° twist, like the GIBBON demo
    cx, cz = Lx / 2, Lz / 2
    x, y, z = X
    x_new = cx + (x - cx) * cos(θ) + (z - cz) * sin(θ)
    z_new = cz - (x - cx) * sin(θ) + (z - cz) * cos(θ)
    return Ferrite.Vec{3}((x_new - x, 0.0, z_new - z))
end
````

The `"back"` face (``y = L_y``) is fully clamped and the `"front"` face follows `rotation_front`.
The constraint handler is evaluated at ``t = 0``, which is the undeformed state.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "back"), (x, t) -> [0.0, 0.0, 0.0], [1, 2, 3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> rotation_front(x, t), [1, 2, 3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end
````

## Material model

A compressible neo-Hookean material with Lamé parameters ``\mu`` and ``\lambda``. Its strain-energy
density is written in terms of the deformation gradient ``\mathbf{F}``:

```math
\Psi(\mathbf{F}) = \frac{\mu}{2}(I_1 - 3) - \mu \ln J + \frac{\lambda}{2} (\ln J)^2,
```

where ``I_1 = \mathrm{tr}(\mathbf{F}^T\mathbf{F})`` and ``J = \det \mathbf{F}``.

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

The constitutive driver uses automatic differentiation (`Tensors.hessian`) to compute the first
Piola–Kirchhoff stress ``\mathbf{P} = \partial\Psi/\partial\mathbf{F}`` and the fourth-order tangent
``\partial\mathbf{P}/\partial\mathbf{F} = \partial^2\Psi/\partial\mathbf{F}^2`` in a single call.

````julia
function constitutive_driver(F, mp::NeoHooke)
    ∂²Ψ∂F², ∂Ψ∂F = Tensors.hessian(y -> Ψ(y, mp), F, :all)
    return ∂Ψ∂F, ∂²Ψ∂F²
end;
````

## Element assembly

At every quadrature point, the deformation gradient ``\mathbf{F} = \mathbf{I} + \nabla\mathbf{u}`` is
computed from the element displacements. The element then accumulates the internal force vector and the
consistent tangent stiffness:

```math
g_i = \int_{\Omega_e} \nabla\delta\mathbf{u}_i : \mathbf{P}\, \mathrm{d}\Omega, \qquad
K_{ij} = \int_{\Omega_e} \nabla\delta\mathbf{u}_i : \frac{\partial\mathbf{P}}{\partial\mathbf{F}} : \nabla\delta\mathbf{u}_j\, \mathrm{d}\Omega.
```

There are no body forces or tractions, so ``\mathbf{g}`` is the full residual.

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

This function loops over all cells, extracts the element displacements, and scatters the element
contributions into the global sparse stiffness matrix `K` and the residual vector `g`.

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

Young's modulus ``E`` and Poisson's ratio ``\nu`` are converted to Lamé parameters:

```math
\mu = \frac{E}{2(1+\nu)}, \qquad \lambda = \frac{E\nu}{(1+\nu)(1-2\nu)}.
```

The pseudo-time ``t`` runs from 0 to `displacement_prescribed` in `numSteps` equal increments. At each step,
the boundary conditions are updated and Newton iterations are performed on the displacement increment
``\Delta\mathbf{u}``. Each iteration solves ``\mathbf{K}\,\Delta\Delta\mathbf{u} = \mathbf{g}`` with the
sparse direct solver (`K \ g`). The iterations stop when the residual norm on the free degrees of freedom drops
below `NEWTON_TOL`. After convergence, the nodal displacements are stored for post-processing.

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

First, convert the Ferrite grid to Comodo format to obtain the node coordinates `V`, the boundary faces `Fb`
and related data for plotting. Note that `E` is then overwritten with Young's modulus.

````julia
E, V, F, Fb, Cb = FerriteToComodo(grid)
````

Material parameters (Young's modulus ``E`` and Poisson's ratio ``\nu``) and loading: the pseudo-time
runs to 1, which corresponds to one full revolution. It is split into 50 increments.

````julia
E = 10.0
ν = 0.3

displacement_prescribed = 1.0
numSteps = 50
UT, UT_mag, ut_mag_max = solve(E, ν, grid, displacement_prescribed, numSteps)

numInc = length(UT)
````

## Visualisation

For each step, build the deformed node coordinates (with an optional displacement scale factor)
and compute fixed axis limits that enclose all configurations.

````julia
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps + 1)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

The boundary surface is plotted coloured by displacement magnitude. A slider below the axis selects the
load step and updates the mesh geometry and colours in place.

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

