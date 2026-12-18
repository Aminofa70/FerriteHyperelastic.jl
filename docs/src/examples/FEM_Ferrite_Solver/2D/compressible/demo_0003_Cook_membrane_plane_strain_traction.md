# Cook's Membrane in Plane Strain Under Follower Shear Traction

Cook's membrane is a standard benchmark for finite elements under combined
bending and shear. The tapered panel has corners at ``(0,0)``, ``(48,44)``,
``(48,60)`` and ``(0,44)``. It is clamped along its left edge ``x = 0``, and
a uniform vertical shear traction acts on its right edge ``x = 48``. The
material is a compressible neo-Hookean solid under **plane strain**.

The traction is a *true* traction: it acts per unit **deformed** edge length
in a fixed (vertical) direction, and Nanson's formula maps it to the
reference configuration. This makes the external load deformation-dependent
and adds a load-stiffness term to the Newton tangent. The load is applied
incrementally with Newton–Raphson iterations. The deformed mesh at every load
step is shown in an interactive GLMakie figure with a slider.

## Packages

Ferrite provides the finite element machinery. Comodo and ComodoFerrite
convert meshes for plotting, and GLMakie draws the figure. All of them are
re-exported by `FerriteHyperelastic`.

````julia
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.ForwardDiff
using FerriteHyperelastic.IterativeSolvers
using FerriteHyperelastic.Roots
using FerriteHyperelastic.GLMakie
````

Activate the interactive GLMakie backend and close any open windows.

````julia
GLMakie.activate!()
GLMakie.closeall()
````

## Problem setup

### Cook's membrane mesh and boundary sets

`generate_grid` maps a structured ``n_x \times n_y`` quadrilateral mesh onto
the four corners of the tapered membrane. Two facet sets mark the boundaries.
`"clamped"` is the left edge (``x = 0``) and `"traction"` is the right edge
(``x = 48``).

````julia
function create_cook_grid(nx, ny)
    corners = [
        Ferrite.Vec{2}((0.0, 0.0)),
        Ferrite.Vec{2}((48.0, 44.0)),
        Ferrite.Vec{2}((48.0, 60.0)),
        Ferrite.Vec{2}((0.0, 44.0)),
    ]
    grid = generate_grid(Quadrilateral, (nx, ny), corners)
    # facet sets for boundary conditions
    addfacetset!(grid, "clamped", x -> norm(x[1]) ≈ 0.0)
    addfacetset!(grid, "traction", x -> norm(x[1]) ≈ 48.0)
    return grid
end;
````

### Interpolation and quadrature

The displacement uses vector-valued bilinear Lagrange shape functions.
`CellValues` handles the domain integrals with ``2 \times 2`` Gauss points,
and `FacetValues` handles the traction integrals along element edges.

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

Each node carries the two displacement components of the field `:u`.

````julia
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefQuadrilateral, 1}()^2)
    Ferrite.close!(dh)
    return dh
end
````

### Dirichlet boundary conditions

Both displacement components are fixed on the facets of the left edge. The
rest of the boundary is either traction-free or carries the applied traction.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    Ferrite.add!(ch, Ferrite.Dirichlet(:u, Ferrite.getfacetset(dh.grid, "clamped"), (x, t) -> [0.0, 0.0], [1, 2]))
    Ferrite.close!(ch)
    return ch
end
````

## Constitutive model

### Compressible neo-Hookean strain energy

The strain energy is written in terms of the right Cauchy–Green tensor
``\mathbf{C} = \mathbf{F}^T\mathbf{F}`` and the Lamé parameters ``\mu`` and
``\lambda``:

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

Automatic differentiation of ``\Psi`` gives the second Piola–Kirchhoff stress
``\mathbf{S} = 2\,\partial\Psi/\partial\mathbf{C}`` and the material tangent
``\partial\mathbf{S}/\partial\mathbf{C} = 2\,\partial^2\Psi/\partial\mathbf{C}^2``.

````julia
function constitutive_driver(C, mp::NeoHooke)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end;
````

## Finite element assembly

### Element residual and tangent

**Internal forces.** Under plane strain, the in-plane deformation gradient is
embedded in 3D with ``F_{33} = 1``:

```math
\mathbf{F} = \begin{bmatrix} \mathbf{I} + \nabla\mathbf{u} & \mathbf{0} \\ \mathbf{0}^T & 1 \end{bmatrix}
```

The first Piola–Kirchhoff stress ``\mathbf{P} = \mathbf{F}\mathbf{S}`` and its
tangent ``\partial\mathbf{P}/\partial\mathbf{F}`` give the internal force
``\int_{\Omega_0} \nabla\delta\mathbf{u}_i : \mathbf{P}\,\mathrm{d}\Omega``
and the material plus geometric stiffness
``\int_{\Omega_0} \nabla\delta\mathbf{u}_i : \partial\mathbf{P}/\partial\mathbf{F} : \nabla\delta\mathbf{u}_j\,\mathrm{d}\Omega``.

**Follower traction.** On facets in ``\Gamma_N``, the prescribed traction
``\mathbf{t}`` acts per unit current length. Nanson's formula gives the
reference-length traction

```math
\mathbf{T}_0 = \Phi\,\mathbf{t}, \qquad
\Phi = \frac{\mathrm{d}a}{\mathrm{d}A} = J\sqrt{\alpha}, \qquad
\alpha = \mathbf{N}_0 \cdot \mathbf{C}^{-1}\mathbf{N}_0,
```

where ``\mathbf{N}_0`` is the reference outward normal. The term
``\int_{\Gamma_0} \delta\mathbf{u}_i \cdot \mathbf{T}_0\,\mathrm{d}\Gamma``
is subtracted from the residual. Its linearisation is subtracted from the
stiffness matrix. With ``\mathbf{m} = \mathbf{C}^{-1}\mathbf{N}_0``, the
linearisation uses

```math
\delta J = J\,\mathbf{F}^{-T} : \delta\mathbf{F}, \qquad
\delta\alpha = -\mathbf{m}\cdot\delta\mathbf{C}\,\mathbf{m}, \qquad
\delta\Phi = \sqrt{\alpha}\,\delta J + \frac{J}{2\sqrt{\alpha}}\,\delta\alpha .
```

````julia
function assemble_element!(ke, ge, cell, cv, fv, mp, ue, ΓN, tn)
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

        F = Tensor{2, 3, Float64}(
            (
                F2d[1, 1], F2d[1, 2], 0.0,
                F2d[2, 1], F2d[2, 2], 0.0,
                0.0, 0.0, 1.0,
            )
        )
        C = tdot(F) # F' ⋅ F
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
    # Follower-traction contribution on the Neumann boundary
    for facet in 1:nfacets(cell)
        if (cellid(cell), facet) in ΓN
            reinit!(fv, cell, facet)

            for qp in 1:getnquadpoints(fv)

                ∇uu = function_gradient(fv, qp, ue)
                F = Tensor{2, 3, Float64}(
                    (
                        1.0 + ∇uu[1, 1], ∇uu[1, 2], 0.0,
                        ∇uu[2, 1], 1.0 + ∇uu[2, 2], 0.0,
                        0.0, 0.0, 1.0,
                    )
                )

                J = det(F)
                FinvT = inv(F)'

                C = F' ⋅ F
                Cinv = inv(C)

                N₀_2d = getnormal(fv, qp)
                N₀ = Ferrite.Vec{3}((N₀_2d[1], N₀_2d[2], 0.0))

                # Area ratio da/dA from Nanson's formula
                m = Cinv ⋅ N₀
                α = N₀ ⋅ m
                sqrtα = sqrt(α)
                Φ = J * sqrtα

                tn_vec = Ferrite.Vec{2}((tn[1], tn[2]))
                T0 = Φ * tn_vec

                dΓ0 = getdetJdV(fv, qp)

                for i in 1:ndofs
                    δui = shape_value(fv, qp, i)
                    ge[i] -= (δui ⋅ T0) * dΓ0

                    for j in 1:ndofs
                        ∇δuj2d = shape_gradient(fv, qp, j)
                        δF = Tensor{2, 3, Float64}(
                            (
                                ∇δuj2d[1, 1], ∇δuj2d[1, 2], 0.0,
                                ∇δuj2d[2, 1], ∇δuj2d[2, 2], 0.0,
                                0.0, 0.0, 0.0,
                            )
                        )

                        # Linearisation of the area ratio Φ (load stiffness)
                        δJ = J * (FinvT ⊡ δF)
                        δC = δF' ⋅ F + F' ⋅ δF
                        δα = -(m ⋅ (δC ⋅ m))
                        δΦ = sqrtα * δJ + (J / (2 * sqrtα)) * δα
                        δT0 = δΦ * tn_vec

                        ke[i, j] -= (δui ⋅ δT0) * dΓ0
                    end
                end
            end
        end
    end
    return
end;
````

### Global assembly

The routine loops over all cells, computes the element residual and tangent
(including the traction terms on loaded facets), and adds them to the global
`K` and `g`.

````julia
function assemble_global!(K, g, dh, cv, fv, mp, u, ΓN, tn)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    ge = zeros(n)

    # start_assemble resets K and g
    assembler = start_assemble(K, g)

    # Loop over all cells in the grid
    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        ue = u[global_dofs] # element dofs
        assemble_element!(ke, ge, cell, cv, fv, mp, ue, ΓN, tn)
        assemble!(assembler, global_dofs, ke, ge)
    end
    return
end;
````

## Nonlinear solver with load stepping

The Lamé parameters come from ``E`` and ``\nu`` through
``\mu = E/(2(1+\nu))`` and ``\lambda = E\nu/((1+\nu)(1-2\nu))``. A load
factor ``t`` rises from 0 to 1 in `numSteps` increments, and the applied
traction is ``t`` times `traction_prescribed`. Newton iterations run at each
step until the residual norm on the free DoFs is below `NEWTON_TOL`. Each
linear system is solved with Julia's sparse direct solver (`K \ g`). The
nodal displacements of each converged step are stored for plotting.

````julia
function solve(E, ν, grid, traction_prescribed, numSteps)

    # --- Material ---
    μ = E / (2 * (1 + ν))
    λ = (E * ν) / ((1 + ν) * (1 - 2ν))
    mp = NeoHooke(μ, λ)

    # --- FEM setup ---
    dh = create_dofhandler(grid)
    dbcs = create_bc(dh)
    cv, fv = create_values()

    ΓN = getfacetset(grid, "traction")

    nd = ndofs(dh)

    # --- Storage ---
    UT = Vector{Vector{Point{2, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(numSteps + 1)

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

    Tf = 1.0                    # load factor
    Δt = Tf / numSteps

    # --- Initial condition ---
    apply!(un, dbcs)
    u .= un

    # --- Time stepping ---
    for (step, t) in enumerate(0.0:Δt:Tf)
        println("\n=== Time step $step, load factor = $t ===")

        fill!(Δu, 0.0)
        newton_itr = 0

        # scaled traction vector
        τ = (
            t * traction_prescribed[1],
            t * traction_prescribed[2],
        )

        while true
            u .= un .+ Δu

            assemble_global!(K, g, dh, cv, fv, mp, u, ΓN, τ)

            normg = norm(g[Ferrite.free_dofs(dbcs)])
            if normg < NEWTON_TOL
                println("  Converged in $newton_itr iterations")
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Newton failed at load factor = $t")
            end

            apply_zero!(K, g, dbcs)

            fill!(ΔΔu, 0.0)
            ΔΔu = K \ g
            apply_zero!(ΔΔu, dbcs)

            Δu .-= ΔΔu
            newton_itr += 1
        end

        un .= u

        # --- Postprocessing ---
        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
        disp_points = [Point{2, Float64}((p[1], p[2])) for p in u_nodes]

        UT[step] = disp_points
        UT_mag[step] = norm.(disp_points)
        ut_mag_max[step] = maximum(UT_mag[step])
    end

    return UT, UT_mag, ut_mag_max
end
````

## Running the simulation

### Mesh

The membrane is meshed with ``10 \times 10`` elements. `FerriteToComodo`
returns the faces `F` and vertices `V` used for plotting.

````julia
nx, ny = 10, 10
grid = create_cook_grid(nx, ny)
F, V = FerriteToComodo(grid)
````

### Material parameters

Young's modulus ``E`` and Poisson's ratio ``\nu`` (consistent units).

````julia
E = 10.0
ν = 0.3
````

### Solve

A vertical shear traction ``\mathbf{t} = (0, 0.7)`` (force per unit current
length) acts on the right edge. It is applied in 10 load steps.

````julia
traction_prescribed = (0.0, 0.7)
numSteps = 10
UT, UT_mag, ut_mag_max = solve(E, ν, grid, traction_prescribed, numSteps)
````

## Postprocessing and visualization

### Deformed configurations

Add the stored nodal displacements (scaled by `scale`) to the reference
vertices to build the deformed mesh for every load step. The bounding box over
all steps fixes the axis limits.

````julia
numInc = length(UT)          # 11 steps: 0 → 10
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

The mesh is drawn with `poly!` and coloured by nodal displacement magnitude.
The slider below the axis selects the load step. Moving it updates the
geometry, the colours, and the title.

````julia
fig_disp = Figure(size = (800, 800))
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
    i = stepIndex + 1  # shift to 1-based array index
    hp[1] = GeometryBasics.Mesh(VT[i], F)
    hp.color = UT_mag[i]
    ax3.title = "Step: $stepIndex"
end

slidercontrol(hSlider, ax3)
display(GLMakie.Screen(), fig_disp)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

