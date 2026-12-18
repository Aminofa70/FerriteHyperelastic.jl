# Uniaxial Plane Stress Under Prescribed Displacement

This tutorial solves a 2D finite-strain problem: a unit square of compressible
neo-Hookean material is clamped on its left edge and pulled to the right by a
prescribed horizontal displacement of its right edge. The analysis assumes
**plane stress**. The out-of-plane stress ``S_{33}`` must vanish, so at every
quadrature point the thickness stretch ``\lambda_3`` is found with a local
Newton iteration before the stresses are evaluated.

The global problem is solved with an incremental Newton–Raphson scheme. The
displacement is applied in equal load steps, and each linearised system is
solved with a sparse direct solver (`K \ g`). The page ends with an interactive
GLMakie figure. A slider moves through the load steps and shows the deformed
mesh coloured by displacement magnitude.

## Packages

`FerriteHyperelastic` re-exports the packages used here. Ferrite provides the
finite element machinery. Comodo and ComodoFerrite convert meshes for
plotting. ForwardDiff and Roots drive the local plane-stress Newton solve.
GLMakie draws the figure.

````julia
using FerriteHyperelastic
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.ForwardDiff
using FerriteHyperelastic.Roots
````

Activate the interactive GLMakie backend and close any open windows.

````julia
GLMakie.activate!()
GLMakie.closeall()
````

## Problem setup

### Mesh and boundary node sets

The domain is an ``L_x \times L_y`` rectangle meshed with
``n_x \times n_y`` bilinear quadrilaterals. Two node sets mark the boundaries.
`"support_1"` is the left edge (``x = 0``), where the body is clamped.
`"load"` is the right edge (``x = L_x``), where the displacement is prescribed.

````julia
function create_grid(Lx, Ly, nx, ny)
    corners = [
        Ferrite.Vec{2}((0.0, 0.0)), Ferrite.Vec{2}((Lx, 0.0)),
        Ferrite.Vec{2}((Lx, Ly)), Ferrite.Vec{2}((0.0, Ly)),
    ]
    grid = Ferrite.generate_grid(Ferrite.Quadrilateral, (nx, ny), corners)
    addnodeset!(grid, "support_1", x -> x[1] ≈ 0.0)
    addnodeset!(grid, "load", x -> x[1] ≈ Lx)
    return grid
end
````

### Interpolation and quadrature

The displacement field uses vector-valued linear Lagrange shape functions on
the reference quadrilateral. Integration uses a 2-point Gauss rule per
direction (``2 \times 2`` points). The function also builds facet values for
boundary integrals. They are not needed here because no traction is applied.

````julia
function create_values()
    dim, order = 2, 1
    ip = Ferrite.Lagrange{Ferrite.RefQuadrilateral, order}()^dim
    qr = Ferrite.QuadratureRule{Ferrite.RefQuadrilateral}(2)
    qr_face = Ferrite.FacetQuadratureRule{Ferrite.RefQuadrilateral}(2)
    return Ferrite.CellValues(qr, ip), Ferrite.FacetValues(qr_face, ip)
end
````

### Degrees of freedom

The `DofHandler` gives each node two displacement unknowns,
``u_x`` and ``u_y``, for the field `:u`.

````julia
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefQuadrilateral, 1}()^2)
    Ferrite.close!(dh)
    return dh
end
````

### Dirichlet boundary conditions

Both displacement components are fixed on the left edge. On the right edge,
only ``u_x`` is prescribed, and it equals the time-like parameter ``t``. The
solver later raises ``t`` step by step to the target displacement. ``u_y`` on
the right edge is left free, so the specimen can contract laterally.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    Ferrite.add!(ch, Ferrite.Dirichlet(:u, Ferrite.getnodeset(dh.grid, "support_1"), (x, t) -> [0.0, 0.0], [1, 2]))
    Ferrite.add!(ch, Ferrite.Dirichlet(:u, Ferrite.getnodeset(dh.grid, "load"), (x, t) -> [t], [1]))
    Ferrite.close!(ch)
    t = 0.0
    Ferrite.update!(ch, t)
    return ch
end
````

## Constitutive model

### Compressible neo-Hookean strain energy

The material is a compressible neo-Hookean solid with Lamé parameters
``\mu`` and ``\lambda``. Its strain energy is written in terms of the right
Cauchy–Green tensor ``\mathbf{C} = \mathbf{F}^T\mathbf{F}``:

```math
\Psi(\mathbf{C}) = \frac{\mu}{2}(I_1 - 3) - \mu \ln J + \frac{\lambda}{2} (\ln J)^2,
\qquad I_1 = \operatorname{tr}\mathbf{C}, \quad J = \sqrt{\det \mathbf{C}}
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

### Stress and material tangent

Automatic differentiation (`Tensors.hessian`) gives the second
Piola–Kirchhoff stress and its derivative with respect to ``\mathbf{C}``:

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

### Plane-stress condition: solving for the thickness stretch

In plane stress, the in-plane deformation gradient ``\mathbf{F}_{2D}`` comes
from the FE displacement field. The thickness stretch ``\lambda_3`` is an
extra unknown, fixed by the condition that the out-of-plane stress vanishes:

```math
\mathbf{F} = \begin{bmatrix} \mathbf{F}_{2D} & \mathbf{0} \\ \mathbf{0}^T & \lambda_3 \end{bmatrix},
\qquad S_{33}\big(\mathbf{C}(\lambda_3)\big) = 0
```

This scalar equation is solved at each quadrature point with Newton's method
(`Roots.Newton`). ForwardDiff provides the derivative
``\mathrm{d}S_{33}/\mathrm{d}\lambda_3``. The initial guess
``\lambda_3 = 1/\det\mathbf{F}_{2D}`` corresponds to an incompressible
response.

````julia
function solve_lambda3(F2d, mp, qp; tol = 1.0e-10, maxit = 25)
    J2D = det(F2d)
    λ3₀ = inv(J2D)

    function residual(λ3::T) where {T <: Real}
        Z = zero(T)

        F = Tensor{2, 3, T}(
            (
                T(F2d[1, 1]), T(F2d[1, 2]), Z,
                T(F2d[2, 1]), T(F2d[2, 2]), Z,
                Z, Z, λ3,
            )
        )
        if det(F) <= 0
            error("Jacobian determinant non-positive at qp = $qp")
        end

        C = tdot(F)
        S, _ = constitutive_driver(C, mp)
        return S[3, 3]
    end

    jacobian(λ3) = ForwardDiff.derivative(residual, λ3)

    return find_zero(
        (residual, jacobian),
        λ3₀,
        Roots.Newton();
        xatol = tol,
        maxiters = maxit
    )
end
````

## Finite element assembly

### Element residual and tangent stiffness

For each quadrature point, the routine does the following:
1. It builds ``\mathbf{F}_{2D} = \mathbf{I} + \nabla\mathbf{u}`` from the
   element displacements.
2. It finds ``\lambda_3`` and assembles the full 3D deformation gradient.
3. It computes the first Piola–Kirchhoff stress
   ``\mathbf{P} = \mathbf{F}\mathbf{S}`` and its tangent
   ``\partial\mathbf{P}/\partial\mathbf{F}``.

The shape-function gradients are embedded in 3D with a zero out-of-plane row
and column. The element internal force vector and stiffness matrix are then

```math
g_i = \int_{\Omega_0} \nabla \delta\mathbf{u}_i : \mathbf{P} \, \mathrm{d}\Omega, \qquad
K_{ij} = \int_{\Omega_0} \nabla \delta\mathbf{u}_i : \frac{\partial \mathbf{P}}{\partial \mathbf{F}} : \nabla \delta\mathbf{u}_j \, \mathrm{d}\Omega
```

The integrals are per unit reference thickness. The tangent treats
``\lambda_3`` as fixed and does not include its dependence on
``\mathbf{F}_{2D}``.

````julia
function assemble_element!(ke, ge, cell, cv, mp, ue)
    reinit!(cv, cell)
    fill!(ke, 0.0)
    fill!(ge, 0.0)
    ndofs = getnbasefunctions(cv)

    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)
        ∇u2d = function_gradient(cv, qp, ue)
        F2d = [
            1.0 + ∇u2d[1, 1] ∇u2d[1, 2];
            ∇u2d[2, 1] 1.0 + ∇u2d[2, 2]
        ]

        λ3 = solve_lambda3(F2d, mp, qp)

        F = Tensor{2, 3, Float64}(
            (
                F2d[1, 1], F2d[1, 2], 0.0,
                F2d[2, 1], F2d[2, 2], 0.0,
                0.0, 0.0, λ3,
            )
        )
        C = tdot(F) ## F' ⋅ F
        # Compute stress and tangent
        S, ∂S∂C = constitutive_driver(C, mp)
        P = F ⋅ S
        I = one(S)
        ∂P∂F = otimesu(I, S) + 2 * F ⋅ ∂S∂C ⊡ otimesu(F', I)

        # Loop over test functions
        for i in 1:ndofs
            ∇δui2d = shape_gradient(cv, qp, i)
            ∇δui = Tensor{2, 3, Float64}(
                (
                    ∇δui2d[1, 1], ∇δui2d[1, 2], 0.0,
                    ∇δui2d[2, 1], ∇δui2d[2, 2], 0.0,
                    0.0, 0.0, 0.0,
                )
            )

            ge[i] += (∇δui ⊡ P) * dΩ

            ∇δui∂P∂F = ∇δui ⊡ ∂P∂F
            for j in 1:ndofs
                ∇δuj2d = shape_gradient(cv, qp, j)
                ∇δuj = Tensor{2, 3, Float64}(
                    (
                        ∇δuj2d[1, 1], ∇δuj2d[1, 2], 0.0,
                        ∇δuj2d[2, 1], ∇δuj2d[2, 2], 0.0,
                        0.0, 0.0, 0.0,
                    )
                )
                ke[i, j] += (∇δui∂P∂F ⊡ ∇δuj) * dΩ
            end
        end
    end
    return
end;
````

### Global assembly

The routine loops over all cells, takes the element displacements from the
global vector, computes the element contributions, and adds them to the
global stiffness matrix `K` and residual vector `g`.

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
        ue = u[global_dofs] ## element dofs
        assemble_element!(ke, ge, cell, cv, mp, ue)
        assemble!(assembler, global_dofs, ke, ge)
    end
    return
end;
````

## Nonlinear solver with load stepping

`solve` first converts Young's modulus ``E`` and Poisson's ratio ``\nu`` into
Lamé parameters:

```math
\mu = \frac{E}{2(1+\nu)}, \qquad \lambda = \frac{E\nu}{(1+\nu)(1-2\nu)}
```

The prescribed displacement is applied in `numSteps` equal increments. At each
step, the Dirichlet values are updated and Newton–Raphson iterations run until
the residual norm on the free DoFs is below `NEWTON_TOL`. Each iteration
solves ``\mathbf{K}\,\Delta\Delta\mathbf{u} = \mathbf{g}`` with a sparse
direct solver (`K \ g`), with homogeneous constraints on the Dirichlet DoFs. After each
converged step, the nodal displacements and their magnitudes are stored for
plotting.

````julia
function solve(E, ν, grid, displacement_prescribed, numSteps)

    # --- Material ---
    μ = E / (2 * (1 + ν))
    λ = (E * ν) / ((1 + ν) * (1 - 2ν))
    mp = NeoHooke(μ, λ)

    # --- FEM setup ---
    dh = create_dofhandler(grid)
    dbcs = create_bc(dh)
    cv, _ = create_values()

    nd = ndofs(dh)

    UT = Vector{Vector{Point{2, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)

    # --- Newton vectors ---
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    K = allocate_matrix(dh)
    g = zeros(nd)

    # --- Parameters ---
    NEWTON_TOL = 1.0e-8
    NEWTON_MAXITER = 100

    Tf = displacement_prescribed
    Δt = Tf / numSteps

    # --- Initial condition ---
    apply!(un, dbcs)
    u .= un

    # --- Time stepping (UNCHANGED) ---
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

        # --- Postprocessing ---
        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)

        disp_points = [Point{2, Float64}((ux[i], uy[i])) for i in eachindex(ux)]

        UT[step] = disp_points
        UT_mag[step] = norm.(disp_points)
        ut_mag_max[step] = maximum(UT_mag[step])
    end

    return UT, UT_mag, ut_mag_max
end
````

## Running the simulation

### Mesh

The specimen is a ``1 \times 1`` square with ``10 \times 10`` elements.
`FerriteToComodo` extracts the faces `F` and vertices `V` of the mesh for
plotting.

````julia
Lx, Ly = 1, 1
nx, ny = 10, 10
grid = create_grid(Lx, Ly, nx, ny)
F, V = FerriteToComodo(grid)
````

### Material parameters

Young's modulus ``E`` and Poisson's ratio ``\nu`` (consistent units).

````julia
E = 10.0
ν = 0.3
````

### Solve

The right edge moves by 1.0 in ``x``, which doubles the specimen length. The
load is applied in 10 steps.

````julia
displacement_prescribed = 1.0
numSteps = 10
UT, UT_mag, ut_mag_max = solve(E, ν, grid, displacement_prescribed, numSteps)
````

## Postprocessing and visualization

### Deformed configurations

Add the stored nodal displacements (optionally scaled by `scale`) to the
reference vertices to get the deformed mesh for every step. The bounding box
over all steps fixes the axis limits.

````julia
numInc = length(UT)          ## 11 steps: 0 → 10
scale = 1.0

# Convert V to 2D points
VV = [Point{2, Float64}(e[1], e[2]) for e in V]

# Use all steps (1-based indexing in Julia)
VT = [VV .+ scale .* UT[i] for i in 1:numInc]

# Slider from 0 → numInc-1
incRange = 0:(numInc - 1)

min_p = minp([minp(VT[i]) for i in 1:numInc])
max_p = maxp([maxp(VT[i]) for i in 1:numInc])
````

### Interactive figure

The deformed mesh is drawn with `poly!` and coloured by nodal displacement
magnitude. A slider selects the load step. Moving it updates the mesh, the
colours, and the axis title.

````julia
fig_disp = Figure(size = (1000, 500))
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
    i = stepIndex + 1  ## shift to 1-based array index
    hp[1] = GeometryBasics.Mesh(VT[i], F)
    hp.color = UT_mag[i]
    ax3.title = "Step: $stepIndex"
end

slidercontrol(hSlider, ax3)
display(GLMakie.Screen(), fig_disp)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

