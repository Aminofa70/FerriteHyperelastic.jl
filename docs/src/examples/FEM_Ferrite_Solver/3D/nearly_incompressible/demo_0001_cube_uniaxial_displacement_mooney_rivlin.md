# Nearly incompressible Mooney–Rivlin cube under uniaxial displacement (three-field formulation)

This example stretches a ``10 \times 10 \times 10`` cube in the ``z``-direction using a **nearly
incompressible Mooney–Rivlin** material (``\nu = 0.4999``). Low-order displacement elements lock
volumetrically for such materials, so the problem is solved with the **three-field Hu–Washizu
formulation** (Simo–Taylor–Pister) with independent fields

- ``\mathbf{u}``: displacement (trilinear, continuous, Q1),
- ``p``: pressure (constant per element, discontinuous P0),
- ``\Theta``: volume dilatation (constant per element, discontinuous P0),

where the constraint ``J = \Theta`` is enforced weakly by ``p``.

- **Geometry / mesh:** a hexahedral box mesh created with Comodo's `hexbox` and converted to a Ferrite grid.
- **Boundary conditions:** ``u_z = 0`` on the bottom, ``u_y = 0`` on the front and ``u_x = 0`` on the
  left face (symmetry-type supports), and a prescribed displacement ``u_z`` on the top face.
- **Solver:** incremental loading with a full Newton–Raphson scheme. The stress and material tangent
  with respect to ``\mathbf{F}`` are obtained by automatic differentiation, the ``\Theta``-derivatives analytically.

The result is an interactive GLMakie figure of the deformed cube coloured by displacement magnitude,
with a slider to step through the load increments.

## Packages

````julia
using FerriteHyperelastic
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.GLMakie.Colors
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.Statistics
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.SparseArrays
using FerriteHyperelastic.BlockArrays
````

Activate the GLMakie backend and close any windows left over from a previous run.

````julia
GLMakie.activate!()
GLMakie.closeall()
````

## Mesh

`hexbox` creates a box of size `boxDim` with `boxEl` hexahedral elements per direction. It returns the
element connectivity `E`, the nodal coordinates `V`, all faces `F`, the boundary faces `Fb` and a label
`Cb` for each boundary face identifying the side of the box it lies on.

````julia
boxDim = [10, 10, 10]
boxEl = [5, 5, 5]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
````

## Material and loading parameters

The Mooney–Rivlin constants ``c_1`` and ``c_2`` give the small-strain shear modulus
``\mu = 2(c_1 + c_2)``. The bulk modulus follows from linear elasticity with Poisson's ratio ``\nu``:

```math
K = \frac{2\mu(1+\nu)}{3(1-2\nu)} .
```

With ``\nu = 0.4999`` this gives ``K \approx 5000\,\mu``, i.e. a nearly incompressible material.
The top face is displaced by `displacement_prescribed` in `numSteps` equal increments.

````julia
c1_mod = 10.0
c2_mod = 20.0
ν = 0.4999
μ = 2 * (c1_mod + c2_mod)
K_mod = 2 * μ * (1 + ν) / (3 * (1 - 2 * ν))

displacement_prescribed = 1.0
numSteps = 10
````

Convert the Comodo mesh to a Ferrite grid and register the labelled boundary faces as named facet sets,
which are referenced by the Dirichlet boundary conditions.

````julia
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

## Boundary conditions

The bottom, front and left faces are restrained in their normal directions, which prevents rigid-body
motion while allowing free lateral contraction. The top face receives ``u_z = t``, where the
pseudo-time ``t`` equals the current prescribed displacement.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [t], [3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end
````

## Material model

The strain energy is split into an isochoric Mooney–Rivlin part, a volumetric part written in terms of
the independent dilatation ``\Theta``, and a coupling term that enforces ``J = \Theta`` through the
pressure ``p``:

```math
\Psi(\mathbf{F}, \Theta, p) = c_1(\bar{I}_1 - 3) + c_2(\bar{I}_2 - 3)
  + \frac{K}{2}(\ln\Theta)^2 + p\,(J - \Theta),
```

with ``J = \det\mathbf{F}``, the isochoric right Cauchy–Green tensor
``\tilde{\mathbf{C}} = \tilde{\mathbf{F}}^T\tilde{\mathbf{F}}``, ``\tilde{\mathbf{F}} = J^{-1/3}\mathbf{F}``, and its invariants
``\bar{I}_1 = \operatorname{tr}\tilde{\mathbf{C}}`` and
``\bar{I}_2 = \tfrac{1}{2}\left(\bar{I}_1^2 - \operatorname{tr}(\tilde{\mathbf{C}}^2)\right)``.

````julia
struct MooneyRivlin
    c1::Float64
    c2::Float64
    K::Float64      # bulk modulus
end

function Ψ(F_arg, Θ, p_field, mp::MooneyRivlin)
    c1, c2, K = mp.c1, mp.c2, mp.K
    J = det(F_arg)
    F̃ = J^(-1 / 3) * F_arg
    C̃ = tdot(F̃)                   # C̃ = F̃ᵀ F̃

    Ī₁ = tr(C̃)
    Ī₂ = 0.5 * (Ī₁^2 - tr(C̃ ⋅ C̃))

    # Deviatoric part
    Ψdev = c1 * (Ī₁ - 3.0) + c2 * (Ī₂ - 3.0)

    # Volumetric part: U(Θ) = ½ K (ln Θ)²
    Ψvol = 0.5 * K * (log(Θ))^2

    # Three-field coupling: p(J − Θ)
    Ψcoup = p_field * (J - Θ)

    return Ψdev + Ψvol + Ψcoup
end
````

`constitutive_driver` returns the first Piola–Kirchhoff stress ``\mathbf{P} = \partial\Psi/\partial\mathbf{F}`` and
the tangent ``\partial^2\Psi/\partial\mathbf{F}^2`` (both via `Tensors.hessian`; they include the pressure
contribution from the coupling term), together with the analytical derivatives with respect to ``\Theta``:

```math
\frac{\partial\Psi}{\partial\Theta} = \frac{K\ln\Theta}{\Theta} - p, \qquad
\frac{\partial^2\Psi}{\partial\Theta^2} = \frac{K(1 - \ln\Theta)}{\Theta^2} .
```

````julia
function constitutive_driver(F_arg, Θ, p_field, mp::MooneyRivlin)

    # Derivatives w.r.t. F via automatic differentiation
    ∂²Ψ∂F², ∂Ψ∂F = Tensors.hessian(
        y -> Ψ(y, Θ, p_field, mp), F_arg, :all
    )

    # Derivatives w.r.t. Θ — analytical
    # U(Θ)  = ½ K (ln Θ)²
    # U'(Θ) = K ln(Θ) / Θ
    # U''(Θ) = K (1 − ln Θ) / Θ²
    K = mp.K
    lnΘ = log(Θ)
    ∂Ψ∂Θ = K * lnΘ / Θ - p_field
    ∂²Ψ∂Θ² = K * (1.0 - lnΘ) / (Θ^2)

    return ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ²
end
````

## Element assembly

The element residual consists of three blocks, one per field:

```math
R_u = \int_{\Omega_0} \nabla N_i : \mathbf{P}\, \mathrm{d}V, \qquad
R_p = \int_{\Omega_0} N^p_i (J - \Theta)\, \mathrm{d}V, \qquad
R_\Theta = \int_{\Omega_0} N^\Theta_i \left(U'(\Theta) - p\right) \mathrm{d}V,
```

with ``U(\Theta) = \tfrac{K}{2}(\ln\Theta)^2``. The consistent tangent contains ``K_{uu}`` (material and
geometric stiffness), the symmetric coupling ``K_{up} = K_{pu}^T`` built from the variation of the
Jacobian ``\delta J = J\,\mathbf{F}^{-T} : \nabla N_i``, the coupling ``K_{p\Theta} = K_{\Theta p}^T = -\int N^p N^\Theta \mathrm{d}V``
and the volumetric block ``K_{\Theta\Theta}`` from ``U''(\Theta)``. ``K_{pp}`` is zero.

````julia
function assemble_element!(
        Ke, fe, cell, cvu, cvp, cvΘ,
        mp, ue, pe, Θe
    )

    reinit!(cvu, cell)
    reinit!(cvp, cell)
    reinit!(cvΘ, cell)

    fill!(Ke, 0.0)
    fill!(fe, 0.0)

    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)

    for qp in 1:getnquadpoints(cvu)
        dΩ = getdetJdV(cvu, qp)

        # Current state at quadrature point
        ∇u = function_gradient(cvu, qp, ue)
        F_qp = one(∇u) + ∇u
        p̂ = function_value(cvp, qp, pe)
        Θ̂ = function_value(cvΘ, qp, Θe)

        # Constitutive evaluation
        ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ² =
            constitutive_driver(F_qp, Θ̂, p̂, mp)

        Finv = inv(F_qp)
        J = det(F_qp)
        # Block 1 — u-equation (equilibrium)
        # Rᵤ[i] = ∫ ∇Nᵢ : P dV,  P = ∂Ψ/∂F
        for i in 1:nu
            ∇Nᵢ = shape_gradient(cvu, qp, i)

            # Residual
            fe[BlockIndex((1,), (i,))] += (∇Nᵢ ⊡ ∂Ψ∂F) * dΩ

            # Kuu — material + geometric stiffness
            for j in 1:nu
                ∇Nⱼ = shape_gradient(cvu, qp, j)
                Ke[BlockIndex((1, 1), (i, j))] += (∇Nᵢ ⊡ ∂²Ψ∂F² ⊡ ∇Nⱼ) * dΩ
            end

            # δJ_i = J F⁻ᵀ : ∇Nᵢ  (variation of det F)
            δJ_i = J * tr(Finv ⋅ ∇Nᵢ)

            # Kup & Kpu — symmetric coupling
            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)
                Ke[BlockIndex((1, 2), (i, j))] += δJ_i * Nⱼᵖ * dΩ
                Ke[BlockIndex((2, 1), (j, i))] += δJ_i * Nⱼᵖ * dΩ
            end
        end

        # Block 2 — p-equation (constraint J = Θ)
        # Rₚ[i] = ∫ Nᵢᵖ (J − Θ) dV
        for i in 1:np
            Nᵢᵖ = shape_value(cvp, qp, i)

            # Residual
            fe[BlockIndex((2,), (i,))] += Nᵢᵖ * (J - Θ̂) * dΩ

            # KpΘ — off-diagonal coupling
            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((2, 3), (i, j))] -= Nᵢᵖ * NⱼΘ * dΩ
            end
        end

        # Block 3 — Θ-equation (volumetric constitutive)
        # RΘ[i] = ∫ NᵢΘ (U'(Θ) − p) dV
        # KΘΘ uses U''(Θ) = K(1 − ln Θ)/Θ²
        for i in 1:nΘ
            NᵢΘ = shape_value(cvΘ, qp, i)

            # Residual
            fe[BlockIndex((3,), (i,))] += NᵢΘ * ∂Ψ∂Θ * dΩ

            # KΘΘ — volumetric tangent
            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((3, 3), (i, j))] += NᵢΘ * ∂²Ψ∂Θ² * NⱼΘ * dΩ
            end

            # KΘp — (= KpΘᵀ)
            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)
                Ke[BlockIndex((3, 2), (i, j))] -= NᵢΘ * Nⱼᵖ * dΩ
            end
        end
    end
    return
end
````

## Global assembly

For each cell the global DOFs are split into the displacement, pressure and dilatation parts (in that
order), the element contributions are computed and then added to the global sparse matrix and residual.

````julia
function assemble_global!(
        K::SparseMatrixCSC, f,
        cvu, cvp, cvΘ,
        dh, mp, w
    )

    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)
    ntot = nu + np + nΘ

    fe = BlockedArray(zeros(ntot), [nu, np, nΘ])
    ke = BlockedArray(zeros(ntot, ntot), [nu, np, nΘ], [nu, np, nΘ])

    assembler = start_assemble(K, f)

    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)

        global_dofs_u = global_dofs[1:nu]
        global_dofs_p = global_dofs[(nu + 1):(nu + np)]
        global_dofs_Θ = global_dofs[(nu + np + 1):end]

        @assert length(global_dofs) == ntot

        ue = w[global_dofs_u]
        pe = w[global_dofs_p]
        Θe = w[global_dofs_Θ]

        assemble_element!(
            ke, fe, cell, cvu, cvp, cvΘ,
            mp, ue, pe, Θe
        )

        assemble!(assembler, global_dofs, ke, fe)
    end
    return
end
````

## Finite element setup

All three fields are integrated with a ``2 \times 2 \times 2`` Gauss rule on the reference hexahedron.

````julia
function create_values(ipu, ipp, ipΘ)
    qr = QuadratureRule{RefHexahedron}(2)
    cvu = CellValues(qr, ipu)
    cvp = CellValues(qr, ipp)
    cvΘ = CellValues(qr, ipΘ)
    return cvu, cvp, cvΘ
end
````

The DOF handler holds the displacement `:u`, the pressure `:p` and the dilatation `:Θ`.

````julia
function create_dofhandler(grid, ipu, ipp, ipΘ)
    dh = DofHandler(grid)
    add!(dh, :u, ipu)
    add!(dh, :p, ipp)
    add!(dh, :Θ, ipΘ)
    close!(dh)
    return dh
end
````

## Nonlinear solver

`solve` sets up the Q1/P0/P0 discretisation, initialises the dilatation DOFs to ``\Theta = 1``
(undeformed state, ``\det\mathbf{F} = 1``) and applies the top displacement in `numSteps` increments.
Each increment is solved with Newton–Raphson iterations until the residual norm on the free DOFs is below
`NEWTON_TOL`. The nodal displacements of every converged increment, including the initial state, are
stored for visualisation.

````julia
function solve(
        c1, c2, bulk, grid, displacement_prescribed, numSteps;
        NEWTON_TOL = 1.0e-8, NEWTON_MAXITER = 100
    )

    # Material
    mp = MooneyRivlin(c1, c2, bulk)

    # Interpolations: Q1/P0/P0
    ipu = Lagrange{RefHexahedron, 1}()^3
    ipp = DiscontinuousLagrange{RefHexahedron, 0}()
    ipΘ = DiscontinuousLagrange{RefHexahedron, 0}()

    # FE setup
    dh = create_dofhandler(grid, ipu, ipp, ipΘ)
    dbcs = create_bc(dh)
    cvu, cvp, cvΘ = create_values(ipu, ipp, ipΘ)

    nd = ndofs(dh)

    # Storage for visualization
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)

    # Solution vectors
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    Ksys = allocate_matrix(dh)
    g = zeros(nd)

    # Time parameters
    Tf = displacement_prescribed
    Δt = Tf / numSteps

    # Initialize Θ DOFs to 1.0 (reference: det F = 1)
    Θ_dof_range = dof_range(dh, :Θ)
    for cell in CellIterator(dh)
        gdofs = celldofs(cell)
        for d in gdofs[Θ_dof_range]
            un[d] = 1.0
        end
    end

    apply!(un, dbcs)
    u .= un

    # Store initial state
    u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
    ux = getindex.(u_nodes, 1)
    uy = getindex.(u_nodes, 2)
    uz = getindex.(u_nodes, 3)
    disp_pts = [Point{3, Float64}([ux[j], uy[j], uz[j]]) for j in eachindex(ux)]
    UT[1] = disp_pts
    UT_mag[1] = norm.(disp_pts)
    ut_mag_max[1] = maximum(UT_mag[1])

    # Load stepping with Newton–Raphson iterations
    for step in 1:numSteps
        t = step * Δt
        println("\n=== Time step $step / $numSteps,  t = $t ===")

        Ferrite.update!(dbcs, t)

        fill!(Δu, 0.0)
        newton_itr = 0

        while true
            u .= un .+ Δu
            apply!(u, dbcs)

            assemble_global!(Ksys, g, cvu, cvp, cvΘ, dh, mp, u)

            normg = norm(g[Ferrite.free_dofs(dbcs)])

            if normg < NEWTON_TOL
                println("  Converged in $newton_itr iterations  (‖g‖ = $normg)")
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Newton failed to converge at t = $t")
            end

            apply_zero!(Ksys, g, dbcs)
            ΔΔu .= Ksys \ g
            apply_zero!(ΔΔu, dbcs)

            Δu .-= ΔΔu
            newton_itr += 1
        end

        un .= u

        # Post-processing
        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)
        disp_pts = [Point{3, Float64}([ux[j], uy[j], uz[j]]) for j in eachindex(ux)]

        UT[step + 1] = disp_pts
        UT_mag[step + 1] = norm.(disp_pts)
        ut_mag_max[step + 1] = maximum(UT_mag[step + 1])
    end

    return UT, UT_mag, ut_mag_max
end
````

## Run the simulation

````julia
UT, UT_mag, ut_mag_max = solve(c1_mod, c2_mod, K_mod, grid, displacement_prescribed, numSteps)

numInc = length(UT)
````

## Visualisation

Build the deformed node coordinates for every increment (`scale` amplifies the displacements if
desired) and compute axis limits that contain all deformed configurations.

````julia
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps + 1)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

Plot the boundary surface coloured by displacement magnitude. A slider steps through the load
increments and updates the mesh, colours and title.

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

