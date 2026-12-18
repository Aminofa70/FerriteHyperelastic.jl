# Compressible Neo-Hookean cube under uniaxial displacement

This example solves a large-deformation uniaxial compression test on a cube made of a
compressible Neo-Hookean material. A ``10 \times 10 \times 10`` cube, meshed with
``5 \times 5 \times 5`` trilinear hexahedra, is supported on three orthogonal faces
(symmetry-type roller conditions) and its top face is pushed down by a prescribed vertical
displacement of ``-5``, i.e. 50 % nominal compression.

The nonlinear equilibrium equations are solved with Ferrite.jl using an incremental
(load-stepping) Newton–Raphson scheme, where each linearised system is solved with a
sparse direct solver (`K \ g`). After every increment the vertical
reaction force on the top face is computed, so the result is an interactive plot of the
deforming cube together with force–time and force–displacement curves.

## Packages

All required packages are re-exported by FerriteHyperelastic: Comodo (meshing), GLMakie
(visualization), GeometryBasics, ComodoFerrite (mesh conversion) and
Ferrite (finite elements).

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
boxEl = [5, 5, 5]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
grid = ComodoToFerrite(E, V)
````

The boundary labels are used to register named facet sets on the grid, which are later
used to apply boundary conditions and to extract reaction forces. Label 1 is the bottom
face, 2 the top face, 3 the front face and 6 the left face.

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

The displacement field is interpolated with trilinear (first-order) vector-valued Lagrange
shape functions on hexahedra. A ``2 \times 2 \times 2`` Gauss rule is used for volume
integrals; facet values are also created but are not needed here since no tractions are applied.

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

The cube is supported with roller conditions: ``u_z = 0`` on the bottom face, ``u_y = 0``
on the front face and ``u_x = 0`` on the left face. This removes rigid-body motion while
allowing free lateral expansion. On the top face ``u_z`` is prescribed; the Dirichlet
function simply returns its "time" argument `t`, so calling `update!(ch, t)` with the
desired displacement value sets the top-face displacement directly.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3]) # bcSupportList_Z
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2]) # bcSupportList_Y
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1]) # bcSupportList_X
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [t], [3]) # bcPrescribeList_Z
    add!(ch, dbc)
    Ferrite.close!(ch)
    t = 0.0
    Ferrite.update!(ch, t)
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

For each quadrature point the deformation gradient ``\mathbf{F} = \mathbf{I} + \nabla \mathbf{u}``
is computed, followed by the first Piola–Kirchhoff stress ``\mathbf{P} = \mathbf{F}\mathbf{S}``
and the consistent tangent ``\partial \mathbf{P} / \partial \mathbf{F}``. The element
residual (internal force vector) and tangent stiffness are

```math
g_i = \int_{\Omega_0} \nabla \delta \mathbf{u}_i : \mathbf{P} \, \mathrm{d}\Omega, \qquad
K_{ij} = \int_{\Omega_0} \nabla \delta \mathbf{u}_i : \frac{\partial \mathbf{P}}{\partial \mathbf{F}} : \nabla \delta \mathbf{u}_j \, \mathrm{d}\Omega .
```

No external loads act on the body: the deformation is driven entirely by the prescribed
displacement, so the residual consists of internal forces only.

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
````

## Global assembly

The element contributions are assembled into the global sparse tangent matrix `K` and the
global residual vector `g`.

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

## Degrees of freedom of the top face

To compute the reaction force we need the global dof numbers of each displacement component
on the top face. A trick is used here: a temporary `ConstraintHandler` with a Dirichlet
condition on the top face for a single component is created, and its list of prescribed
dofs is returned.

````julia
function get_top_dofs(dh, grid)
    function dofs_for_component(comp)
        ch_temp = ConstraintHandler(dh)
        add!(ch_temp, Dirichlet(:u, getfacetset(grid, "top"), (x, t) -> [0.0], [comp]))
        close!(ch_temp)
        return ch_temp.prescribed_dofs
    end

    x_dofs = dofs_for_component(1)
    y_dofs = dofs_for_component(2)
    z_dofs = dofs_for_component(3)

    return x_dofs, y_dofs, z_dofs
end
````

## Incremental Newton–Raphson solver

The `solve` function converts Young's modulus ``E`` and Poisson's ratio ``\nu`` into the
Lamé parameters

```math
\mu = \frac{E}{2(1+\nu)}, \qquad \lambda = \frac{E \nu}{(1+\nu)(1-2\nu)},
```

sets up the FE problem and applies the top displacement in `numSteps` equal increments,
with a pseudo-time (load factor) running from 0 to 1. In every increment:

1. the boundary conditions are updated with the current prescribed displacement,
2. Newton iterations are performed until the norm of the residual on the free dofs drops
   below `NEWTON_TOL`; each linear system ``\mathbf{K}\,\Delta\Delta\mathbf{u} = \mathbf{g}``
   is solved with a sparse direct solver (`K \ g`),
3. the vertical reaction force ``F_z`` is computed as the sum of the internal forces at the
   ``z``-dofs of the top face,
4. nodal displacements are stored for post-processing.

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

    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)

    Fz = zeros(Float64, numSteps + 1)

    # New curves from solver
    time_curve = zeros(Float64, numSteps + 1)
    disp_curve = zeros(Float64, numSteps + 1)

    # --- Newton vectors ---
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    K = allocate_matrix(dh)
    g = zeros(nd)

    NEWTON_TOL = 1.0e-8
    NEWTON_MAXITER = 100

    # --- Initial condition ---
    apply!(un, dbcs)
    u .= un

    x_dofs, y_dofs, z_dofs = get_top_dofs(dh, grid)

    # --- Time stepping ---
    for step in 0:numSteps

        i = step + 1

        # pseudo-time/load factor from 0 to 1
        time = step / numSteps

        # actual prescribed compression displacement
        uz_prescribed = time * displacement_prescribed

        time_curve[i] = time
        disp_curve[i] = uz_prescribed

        println("\n=== Step $step, time = $time, uz = $uz_prescribed ===")

        # Important: update BC with displacement, not physical time
        Ferrite.update!(dbcs, uz_prescribed)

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
                error("Newton failed to converge at step = $step")
            end

            apply_zero!(K, g, dbcs)

            ΔΔu .= K \ g
            apply_zero!(ΔΔu, dbcs)

            Δu .-= ΔΔu
            newton_itr += 1
        end

        un .= u

        # --- Fz reaction force ---
        assemble_global!(K, g, dh, cv, mp, u)
        Fz[i] = sum(g[z_dofs])

        println("  Fz = $(Fz[i])")

        # --- Postprocessing ---
        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))

        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)

        disp_points = [ Point{3, Float64}([ux[j], uy[j], uz[j]])  for j in eachindex(ux)]

        UT[i] = disp_points
        UT_mag[i] = norm.(disp_points)
        ut_mag_max[i] = maximum(UT_mag[i])
    end

    return UT, UT_mag, ut_mag_max, Fz, time_curve, disp_curve
end
````

## Running the simulation

The material has Young's modulus ``E = 1`` and Poisson's ratio ``\nu = 0.4`` (compressible).
The top face is displaced by ``-5`` (half the cube height) in 10 increments. Units are
consistent (e.g. mm, N, MPa). Note that the name `E` is reused here for Young's modulus;
the element array `E` returned by `hexbox` is no longer needed at this point.

````julia
E = 1.0
ν = 0.4

displacement_prescribed = -5.0
numSteps = 10
UT, UT_mag, ut_mag_max, Fz, time_curve, disp_curve = solve(E, ν, grid, displacement_prescribed, numSteps)

Fz_curve = Fz
````

## Visualization

The deformed configurations are obtained by adding the nodal displacements to the
reference coordinates `V`. An interactive GLMakie figure is created showing

- the deformed cube coloured by displacement magnitude,
- the reaction force ``F_z`` versus pseudo-time,
- the reaction force ``F_z`` versus the maximum nodal displacement magnitude.

A slider steps through the load increments and updates all three panels.

````julia
numInc = length(UT)
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:numInc]
min_p = minp([minp(Vi) for Vi in VT])
max_p = maxp([maxp(Vi) for Vi in VT])
incRange = 0:(numInc - 1)
fig = Figure(size = (1600, 800))
stepStart = 1

ax1 = AxisGeom(fig[1, 1], title = "Step: $stepStart", limits = (min_p[1], max_p[1], min_p[2], max_p[2], min_p[3], max_p[3]) )
hp1 = meshplot!(ax1, Fb, VT[stepStart + 1]; strokewidth = 2, color = UT_mag[stepStart + 1], transparency = false, colormap = Reverse(:Spectral), colorrange = (0.0, maximum(ut_mag_max)))
Colorbar(fig[1, 2], hp1.plots[1], label = "Displacement magnitude [mm]")

ax3 = Axis(fig[1, 3], title = "Step: $stepStart", aspect = AxisAspect(1), xlabel = "Load factor (fraction of prescribed displacement)", ylabel = "Force [N]")
lines!(ax3, time_curve, Fz_curve, color = :red, linewidth = 3)

hp3 = scatter!(ax3, Point{2, Float64}(time_curve[stepStart + 1], Fz_curve[stepStart + 1]); markersize = 15, color = :red)
ax4 = Axis(fig[1, 4], title = "Step: $stepStart", aspect = AxisAspect(1), xlabel = "Max displacement [mm]", ylabel = "Force [N]")

lines!(ax4, ut_mag_max, Fz_curve, color = :blue, linewidth = 3)
hp4 = scatter!(ax4, Point{2, Float64}(ut_mag_max[stepStart + 1], Fz_curve[stepStart + 1]); markersize = 15, color = :blue)
````

The slider callback replaces the plotted mesh coordinates and colours, and moves the
markers on both force curves to the selected increment.

````julia
hSlider = Slider(fig[2, :], range = incRange, startvalue = stepStart, linewidth = 30)
on(hSlider.value) do stepIndex
    i = stepIndex + 1
    hp1[1] = GeometryBasics.Mesh(VT[i], Fb)
    hp1.color = UT_mag[i]
    hp3[1] = Point{2, Float64}(time_curve[i], Fz_curve[i])
    hp4[1] = Point{2, Float64}(ut_mag_max[i], Fz_curve[i])
    ax1.title = "Step: $stepIndex"
    ax3.title = "Step: $stepIndex"
    ax4.title = "Step: $stepIndex"
end

slidercontrol(hSlider, ax1)
screen = display(GLMakie.Screen(), fig)
GLMakie.set_title!(screen, "Neo-Hookean - Reaction Force")
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

