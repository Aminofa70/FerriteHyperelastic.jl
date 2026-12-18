# Compressible Neo-Hookean cube under uniaxial traction

This example solves a large-deformation uniaxial tension test on a cube made of a
compressible Neo-Hookean material, loaded by a surface traction instead of a prescribed
displacement. A ``10 \times 10 \times 10`` cube, meshed with ``10 \times 10 \times 10``
trilinear hexahedra, is supported on three orthogonal faces (roller conditions), and a
traction ``\mathbf{t} = [0, 0, 3]`` acting in the ``+z`` direction is applied on the top face.

The traction is defined per unit *deformed* area, so its contribution to the residual and
to the tangent stiffness depends on the deformation (via Nanson's formula) and must be
linearised consistently. The nonlinear problem is solved with Ferrite.jl using an
incremental Newton–Raphson scheme, and the result is an interactive plot of the deforming cube.

## Packages

All required packages are re-exported by FerriteHyperelastic: Comodo (meshing), GLMakie
(visualization), GeometryBasics, ComodoFerrite (mesh conversion) and Ferrite (finite elements).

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

Activate the GLMakie backend and close any windows left over from previous runs.

````julia
GLMakie.activate!()
GLMakie.closeall()
````

## Mesh generation

`hexbox` creates a structured hexahedral mesh of a box with dimensions `boxDim` and
`boxEl` elements per direction. It returns the element connectivity `E`, node coordinates
`V`, all faces `F`, the boundary faces `Fb` and their boundary labels `Cb`. The mesh is
converted to a Ferrite `Grid` with `ComodoToFerrite`.

````julia
boxDim = [10, 10, 10]
boxEl = [10, 10, 10]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
grid = ComodoToFerrite(E, V)
````

The boundary labels are used to register named facet sets on the grid. Label 1 is the
bottom face, 2 the top face, 3 the front face and 6 the left face.

````julia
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

The displacement field is interpolated with trilinear vector-valued Lagrange shape functions.
`CellValues` (``2 \times 2 \times 2`` Gauss rule) are used for the volume integrals and
`FacetValues` (one-point facet rule) for the traction integral over the loaded face.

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

A single vector field `:u` (the displacement, three components per node) is added to the
`DofHandler`.

````julia
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefHexahedron, 1}()^3)
    Ferrite.close!(dh)
    return dh
end
````

## Boundary conditions

Only roller supports are prescribed: ``u_z = 0`` on the bottom face, ``u_y = 0`` on the
front face and ``u_x = 0`` on the left face. These remove rigid-body motion while allowing
the cube to contract freely in the lateral directions. The top face is loaded by a
traction (a Neumann condition) handled during assembly.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3]) # bcSupportList_Z
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2]) # bcSupportList_Y
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1]) # bcSupportList_X
    add!(ch, dbc)
    Ferrite.close!(ch)
    return ch
end
````

## Material model: compressible Neo-Hookean

The material is described by the compressible Neo-Hookean strain energy density, written
in terms of the right Cauchy–Green tensor ``\mathbf{C} = \mathbf{F}^T\mathbf{F}``:

```math
\Psi(\mathbf{C}) = \frac{\mu}{2}(I_1 - 3) - \mu \ln J + \frac{\lambda}{2} (\ln J)^2,
```

where ``I_1 = \mathrm{tr}\,\mathbf{C}``, ``J = \sqrt{\det \mathbf{C}} = \det \mathbf{F}``,
and ``\mu``, ``\lambda`` are the Lamé parameters.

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

The second Piola–Kirchhoff stress and its derivative with respect to ``\mathbf{C}`` are
obtained by automatic differentiation of ``\Psi`` (via `Tensors.hessian`):

```math
\mathbf{S} = 2 \frac{\partial \Psi}{\partial \mathbf{C}}, \qquad
\frac{\partial \mathbf{S}}{\partial \mathbf{C}} = 2 \frac{\partial^2 \Psi}{\partial \mathbf{C}^2}.
```

````julia
function constitutive_driver(C, mp::NeoHooke)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end;
````

## Element assembly

The element routine has two parts.

**Volume contribution.** At each quadrature point the deformation gradient
``\mathbf{F} = \mathbf{I} + \nabla \mathbf{u}``, the first Piola–Kirchhoff stress
``\mathbf{P} = \mathbf{F}\mathbf{S}`` and the tangent ``\partial \mathbf{P}/\partial \mathbf{F}``
are evaluated, giving the internal force vector and material stiffness

```math
g_i = \int_{\Omega_0} \nabla \delta \mathbf{u}_i : \mathbf{P} \, \mathrm{d}\Omega, \qquad
K_{ij} = \int_{\Omega_0} \nabla \delta \mathbf{u}_i : \frac{\partial \mathbf{P}}{\partial \mathbf{F}} : \nabla \delta \mathbf{u}_j \, \mathrm{d}\Omega .
```

**Traction contribution.** For facets in the Neumann set ``\Gamma_N`` the prescribed traction
``\mathbf{t}_n`` (force per unit deformed area, fixed direction) is mapped to the reference
configuration using Nanson's formula, ``\mathrm{d}a = J \sqrt{\mathbf{N}_0 \cdot \mathbf{C}^{-1} \mathbf{N}_0}\,\mathrm{d}A``:

```math
\mathbf{T}_0 = \Phi\,\mathbf{t}_n, \qquad \Phi = J \sqrt{\alpha}, \qquad
\alpha = \mathbf{N}_0 \cdot \mathbf{C}^{-1} \mathbf{N}_0 ,
```

where ``\mathbf{N}_0`` is the reference outward normal. The external force
``\int_{\Gamma_0} \delta \mathbf{u}_i \cdot \mathbf{T}_0 \, \mathrm{d}\Gamma`` is subtracted from
the residual. Because ``\Phi`` depends on the displacement, its linearisation

```math
\delta \Phi = \sqrt{\alpha}\,\delta J + \frac{J}{2\sqrt{\alpha}}\,\delta\alpha, \qquad
\delta J = J\,\mathbf{F}^{-T} : \delta\mathbf{F}, \qquad
\delta \alpha = -\mathbf{m} \cdot \delta\mathbf{C}\,\mathbf{m}, \quad \mathbf{m} = \mathbf{C}^{-1}\mathbf{N}_0,
```

with ``\delta\mathbf{C} = \delta\mathbf{F}^T\mathbf{F} + \mathbf{F}^T\delta\mathbf{F}``, adds a
load-stiffness term to the element tangent.

````julia
function assemble_element!(ke, ge, cell, cv, fv, mp, ue, ΓN, tn)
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
    for facet in 1:nfacets(cell)
        if (cellid(cell), facet) in ΓN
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
                T0 = Φ * tn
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
                        δT0 = δΦ * tn
                        ke[i, j] -= (δui ⋅ δT0) * dΓ0
                    end
                end
            end
        end
    end
    return
end;
````

## Global assembly

The element contributions are assembled into the global sparse tangent matrix `K` and the
global residual vector `g` (internal minus external forces).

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

## Incremental Newton–Raphson solver

The `solve` function converts Young's modulus ``E`` and Poisson's ratio ``\nu`` into the
Lamé parameters

```math
\mu = \frac{E}{2(1+\nu)}, \qquad \lambda = \frac{E \nu}{(1+\nu)(1-2\nu)},
```

sets up the FE problem with the top face as the Neumann boundary ``\Gamma_N``, and ramps
the traction linearly with a load factor ``t \in [0, 1]`` in `numSteps` increments
(``\mathbf{t}_n = t\,\mathbf{t}_{\text{prescribed}}``). In each increment Newton iterations
are performed until the residual norm on the free dofs drops below `NEWTON_TOL`, solving
``\mathbf{K}\,\Delta\Delta\mathbf{u} = \mathbf{g}`` with a direct sparse solver. The
converged nodal displacements are stored for post-processing.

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

    ΓN = getfacetset(grid, "top")

    nd = ndofs(dh)

    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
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

    Tf = 1.0                    # load factor
    Δt = Tf / numSteps

    # --- Initial condition ---
    apply!(un, dbcs)
    u .= un

    # --- Load stepping ---
    for (step, t) in enumerate(0.0:Δt:Tf)
        println("\n=== Time step $step, t = $t ===")

        fill!(Δu, 0.0)
        newton_itr = 0

        # scaled traction vector
        tn = t .* traction_prescribed

        while true
            u .= un .+ Δu
            apply!(u, dbcs)

            assemble_global!(K, g, dh, cv, fv, mp, u, ΓN, tn)

            normg = norm(g[Ferrite.free_dofs(dbcs)])
            if normg < NEWTON_TOL
                println("  Converged in $newton_itr iterations")
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Newton failed to converge at time t = $t")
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

The material has Young's modulus ``E = 10`` and Poisson's ratio ``\nu = 0.3``. A traction
of magnitude 3 in the ``+z`` direction is applied on the top face in 10 increments. Units
are consistent (e.g. mm, N, MPa). Note that the name `E` is reused here for Young's modulus;
the element array `E` returned by `hexbox` is no longer needed at this point.

````julia
E = 10.0
ν = 0.3

traction_prescribed = [0.0, 0.0, 3.0]
numSteps = 10
UT, UT_mag, ut_mag_max = solve(E, ν, grid, traction_prescribed, numSteps)
````

## Visualization

The deformed configuration of every increment is obtained by adding the nodal
displacements to the reference coordinates `V`. The axis limits are set from the bounding
box of all deformed states so the view stays fixed while stepping through the increments.

````julia
numInc = length(UT)

scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps + 1)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

An interactive GLMakie figure shows the deformed boundary surface coloured by displacement
magnitude.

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
````

A slider steps through the load increments, updating the mesh coordinates and colours.

````julia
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

