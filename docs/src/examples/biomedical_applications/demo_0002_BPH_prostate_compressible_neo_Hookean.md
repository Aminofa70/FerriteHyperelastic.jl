# Prostate growth in benign prostatic hyperplasia with a compressible neo-Hookean model

Benign prostatic hyperplasia (BPH) is a non-cancerous enlargement of the prostate. It
originates mainly in the central gland (CG), the transition zone around the urethra,
while the surrounding peripheral zone (PZ) does not grow. This tutorial models BPH as
volumetric growth of the CG inside a patient-specific prostate geometry.

The workflow is:

1. Load a prostate surface (STL), clean and remesh it with Geogram, and fill it with
   linear tetrahedra using TetGen.
2. Split the boundary into an inner surface (urethra) and an outer surface (exterior).
3. Load a separate CG surface and flag every quadrature point that lies inside it.
4. Solve a finite-strain problem with a compressible neo-Hookean material and a
   multiplicative growth decomposition ``\mathbf{F} = \mathbf{F}_e \mathbf{F}_g``,
   where only the CG grows. The prostate is supported by distributed elastic (Winkler)
   springs on its exterior surface, which represent the surrounding tissue.

Growth is driven by pseudo-time and solved incrementally with Newton-Raphson. The result
is an interactive plot of the displacement magnitude over the growth history.

## Packages

All dependencies are re-exported by FerriteHyperelastic. Figures are made with CairoMakie
using LaTeX-style fonts.

````julia
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.Geogram
using FerriteHyperelastic.Geogram.FileIO
using FerriteHyperelastic.Printf
using FerriteHyperelastic.Statistics
CairoMakie.activate!()
set_theme!(theme_latexfonts())
````

## Prostate geometry and mesh

### Load the prostate surface

The prostate surface is stored as an STL file in the package `assets` folder. Faces and
vertices are extracted in Comodo format. The number of surface vertices and the enclosed
volume (converted from mm³ to cc, i.e. mL) are printed for reference.

````julia
fileName_prostate = joinpath(FerriteHyperelastic_dir(), "assets", "stl", "prostate_0002.stl")
M_pr = load(fileName_prostate)
F_pr = tofaces(faces(M_pr))
V_pr = topoints(coordinates(M_pr))
length(V_pr)

printstyled("\n★★ Orginal Number Of The Prostate Surface Vertices ★★\n"; color=:cyan, bold=true)
printstyled(@sprintf("%.4f", length(V_pr)); color=:yellow, bold=true)
println("----------------------------")

vol_mm³_pr_stl = surfacevolume(F_pr, V_pr)
vol_cc_pr_stl = vol_mm³_pr_stl / 1000
printstyled("\n★★ Orginal Surface Volume Of The Prostate ★★\n"; color=:cyan, bold=true)
printstyled(@sprintf("%.4f cc\n", vol_cc_pr_stl); color=:yellow, bold=true)
print()
println("----------------------------")
````

### Clean and remesh the surface

STL files store each triangle with its own copies of the vertices, so duplicate vertices
are merged first to obtain a connected surface.

````julia
F_pr, V_pr, _, _ = mergevertices(F_pr, V_pr; roundVertices=true)
````

The surface is then remeshed with Geogram into an isotropic triangulation with about
`nb_pts` vertices. This gives well-shaped triangles for volumetric meshing.

````julia
nb_pts = 2550
F_pr, V_pr = ggremesh(F_pr, V_pr;
    nb_pts=nb_pts, remesh_anisotropy=0.0, remesh_gradation=0.0,
    pre_max_hole_area=0, pre_max_hole_edges=0,
    post_max_hole_area=0, quiet=0, suppress=true)
````

### Tetrahedral meshing with TetGen

The interior is meshed with linear tetrahedra using Comodo's TetGen interface. The
maximum element volume is that of a regular tetrahedron whose edge length equals the
median surface edge length, ``h^3/(6\sqrt{2})``. In the TetGen switches, `p` meshes a
piecewise linear complex, `q1.414` sets the radius-edge quality bound, `a` sets the
maximum volume, `Y` keeps the boundary surface unchanged, `O3/7` enables mesh
optimisation, and `Q` runs TetGen quietly. The total tetrahedral volume and the number
of elements are printed as a check against the surface volume.

````julia
D = Comodo.edgelengths(F_pr, V_pr)
h_target = median(D)
tet_vol_regular = h_target^3 / (6.0 * sqrt(2.0))
volume_scale = 1.0
max_tet_vol = volume_scale * tet_vol_regular
q_number = 1.2
stringOpt = "pq1.414a$(max_tet_vol)YO3/7Q"
E_tet, V_tet, CE_tet, Fb_tet, CFb_tet = Comodo.tetgenmesh(F_pr, V_pr; stringOpt=stringOpt)
F_tet = Comodo.element2faces(E_tet)
tet_volumes_mm³ = Comodo.tetvolume(E_tet, V_tet)
tet_volumes_cc = tet_volumes_mm³/1000
printstyled("\n★★ Tet4 Volume Of The Prostate ★★\n"; color=:red, bold=true)
printstyled(@sprintf("%.4f cc\n", sum(tet_volumes_cc)); color=:yellow, bold=true)
print()
println("----------------------------")

printstyled("\n★★ Tet4 Elements ★★\n"; color=:red, bold=true)
printstyled(@sprintf("%.4f", length(E_tet)); color=:yellow, bold=true)
print()
println("----------------------------")
````

### Urethra and exterior boundaries

`FerriteHyperelastic.add_boundary` splits the boundary faces into the urethral lumen and
the outer surface. Faces whose normals point towards the centroid of the prostate are
taken as urethra seeds. The urethra region is then grown across neighbouring faces whose
outward-alignment value (the dot product of the face normal with the direction from the
centroid) stays below `threshold`. All remaining faces form the exterior.

````julia
threshold = 0.7 ## use different values to capture accurately
Fb_urethra, Fb_exterior = FerriteHyperelastic.add_boundary(Fb_tet, V_tet, threshold)
````

### Convert to a Ferrite grid

The Comodo mesh is converted to a Ferrite `Grid` with ComodoFerrite.jl, and both
boundary regions are registered as facet sets.

````julia
grid = ComodoToFerrite( E_tet, V_tet)
addface!(grid, "urethra", Fb_urethra)
addface!(grid, "exterior", Fb_exterior)
````

## Central gland geometry

The CG surface is loaded from a second STL file, its duplicate vertices are merged, and
it is remeshed in the same way. Only this closed surface is needed; it is not meshed
with tetrahedra.

````julia
M_cg = load(joinpath(FerriteHyperelastic_dir(), "assets", "stl", "cg_0002.stl"))
F_cg = tofaces(GeometryBasics.faces(M_cg))
V_cg = topoints(GeometryBasics.coordinates(M_cg))
F_cg, V_cg, _, _ = mergevertices(F_cg, V_cg)

F_cg, V_cg = ggremesh(F_cg, V_cg;
                      nb_pts=2550, remesh_anisotropy=0.0, remesh_gradation=0.0,
                      pre_max_hole_area=0, pre_max_hole_edges=0, post_max_hole_area=0,
                      quiet=1, suppress=true)
````

### Classify quadrature points as CG or PZ

Material properties and growth are assigned per quadrature point, not per element.
`flag_interior_qpoints` computes the physical coordinates of all quadrature points of a
second-order tetrahedral rule (the same rule as in the mechanical analysis) and runs a
point-in-polyhedron test against the CG surface. The result `is_cg[cell][qp]` is `true`
for points inside the CG and `false` for points in the PZ.

````julia
ip_scalar = Lagrange{RefTetrahedron,1}()
qr_scalar = QuadratureRule{RefTetrahedron}(2)
is_cg = flag_interior_qpoints(grid, ip_scalar, qr_scalar, F_cg, V_cg)
````

## Finite element setup

The displacement field is interpolated with linear vector-valued Lagrange functions on
tetrahedra. `CellValues` and `FacetValues` use second-order quadrature for the volume
and surface integrals.

````julia
function fem_params(grid)
    order = 1
    dim = 3
    ip = Lagrange{RefTetrahedron,order}()^dim
    qr = QuadratureRule{RefTetrahedron}(2)
    qr_face = FacetQuadratureRule{RefTetrahedron}(2)
    cell_values = CellValues(qr, ip)
    facet_values = FacetValues(qr_face, ip)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefTetrahedron,1}()^3)
    Ferrite.close!(dh)
    return cell_values, facet_values, dh
end
````

## Neo-Hookean material with growth

Both zones use the compressible neo-Hookean strain-energy function

```math
\Psi(\mathbf{C}) = \frac{\mu}{2}\left(\operatorname{tr}\mathbf{C} - 3\right) - \mu \ln J + \frac{\lambda}{2} (\ln J)^2,
\qquad J = \sqrt{\det \mathbf{C}},
```

with Lamé parameters ``\mu`` and ``\lambda``.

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

Growth uses the multiplicative split ``\mathbf{F} = \mathbf{F}_e \mathbf{F}_g``. Only the
elastic part stores energy, so the energy is evaluated with
``\mathbf{F}_e = \mathbf{F}\,\mathbf{F}_g^{-1}`` and
``\mathbf{C}_e = \mathbf{F}_e^T \mathbf{F}_e``:

```math
\Psi_g(\mathbf{F}; \mathbf{F}_g) = \Psi\!\left(\mathbf{C}_e\right).
```

````julia
function Ψ_grown(F, Fg, mp::NeoHooke)
    Fe = F ⋅ inv(Fg)
    return Ψ(tdot(Fe), mp)
end
````

## Element assembly

The element routine combines three ingredients.

**Isotropic volumetric growth.** At each quadrature point the growth multiplier

```math
\vartheta = \exp(H\, g_\text{bph}\, t), \qquad \mathbf{F}_g = \vartheta^{1/3}\, \mathbf{I},
```

is computed, where ``H = 1`` inside the CG and ``H = 0`` in the PZ, ``g_\text{bph}`` is
the growth rate and ``t`` the current pseudo-time. ``\vartheta = \det\mathbf{F}_g`` is
the volume ratio of the stress-free grown state.

**Hyperelastic response.** The first Piola-Kirchhoff stress
``\mathbf{P} = \partial\Psi_g/\partial\mathbf{F}`` and the tangent
``\partial\mathbf{P}/\partial\mathbf{F}`` are obtained with `Tensors.hessian`
(automatic differentiation). They give the internal residual
``\int_{\Omega_0} \nabla\delta\mathbf{u} : \mathbf{P}\, d\Omega`` and its stiffness.

**Follower Winkler support.** On the exterior facets a spring-like traction resists the
displacement:

```math
\mathbf{t} = k_w\, \Phi\, \mathbf{u}, \qquad
\Phi = J \sqrt{\mathbf{N}_0 \cdot \mathbf{C}^{-1} \mathbf{N}_0},
```

where ``\mathbf{N}_0`` is the reference unit normal. By Nanson's formula ``\Phi`` is
the ratio of deformed to reference surface area, so the spring stiffness acts per unit
deformed area. The traction is linearised consistently, including
``\delta J = J\,\mathbf{F}^{-T} : \delta\mathbf{F}`` and the variation of
``\alpha = \mathbf{N}_0 \cdot \mathbf{C}^{-1}\mathbf{N}_0``.

````julia
function assemble_element!(ke, ge, cell, cv, fv, mp_cg, mp_pz, is_cg_cell, ue, ΓN, kw, g_bph, time)

    reinit!(cv, cell)
    fill!(ke, 0.0)
    fill!(ge, 0.0)

    ndofs_cell = getnbasefunctions(cv)

    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)

        # Material and growth region
        mp = is_cg_cell[qp] ? mp_cg : mp_pz
        H = is_cg_cell[qp] ? 1.0 : 0.0

        # Deformation gradient
        ∇u = function_gradient(cv, qp, ue)
        F_def = one(∇u) + ∇u

        # Isotropic volumetric growth
        ϑ = exp(H * g_bph * time)
        Fg = ϑ^(1.0 / 3.0) * one(F_def)

        # First Piola stress and tangent by automatic differentiation
        ∂P∂F, P = Tensors.hessian(y -> Ψ_grown(y, Fg, mp), F_def, :all)

        # Internal residual and stiffness
        for i in 1:ndofs_cell
            ∇δui = shape_gradient(cv, qp, i)
            ge[i] += (∇δui ⊡ P) * dΩ

            ∇δui∂P∂F = ∇δui ⊡ ∂P∂F

            for j in 1:ndofs_cell
                ∇δuj = shape_gradient(cv, qp, j)
                ke[i, j] += (∇δui∂P∂F ⊡ ∇δuj) * dΩ
            end
        end
    end

    # Follower Winkler boundary contribution on exterior boundary
    for facet in 1:nfacets(cell)
        if (cellid(cell), facet) in ΓN
            reinit!(fv, cell, facet)

            for qp in 1:getnquadpoints(fv)
                dΓ = getdetJdV(fv, qp)
                N₀ = getnormal(fv, qp)

                ∇u = function_gradient(fv, qp, ue)
                F_def = one(∇u) + ∇u
                J = det(F_def)
                FinvT = inv(F_def)'

                u_qp = function_value(fv, qp, ue)

                C = F_def' ⋅ F_def
                Cinv = inv(C)

                m = Cinv ⋅ N₀
                α = N₀ ⋅ m
                sqrtα = sqrt(α)
                Φ = J * sqrtα

                traction = kw * Φ * u_qp

                for i in 1:getnbasefunctions(fv)
                    Nᵢ = shape_value(fv, qp, i)
                    ge[i] += (Nᵢ ⋅ traction) * dΓ

                    for j in 1:getnbasefunctions(fv)
                        Nⱼ = shape_value(fv, qp, j)
                        ∇Nⱼ = shape_gradient(fv, qp, j)

                        δF = ∇Nⱼ
                        δJ = J * (FinvT ⊡ δF)
                        δC = δF' ⋅ F_def + F_def' ⋅ δF
                        δα = -(m ⋅ (δC ⋅ m))
                        δΦ = sqrtα * δJ + (J / (2.0 * sqrtα)) * δα
                        δu = Nⱼ

                        δtraction = kw * (δΦ * u_qp + Φ * δu)
                        ke[i, j] += (Nᵢ ⋅ δtraction) * dΓ
                    end
                end
            end
        end
    end

    return ke, ge
end
````

## Global assembly

The global routine loops over all cells, passes each cell's CG/PZ flags and current
displacements to the element routine, and assembles the element contributions into the
global tangent `K` and residual `r`.

````julia
function assemble_global!(K, r, dh, cv, fv, mp_cg, mp_pz, is_cg, u, ΓN, kw, g_bph, time)

    fill!(K, 0.0)
    fill!(r, 0.0)

    n = getnbasefunctions(cv)
    ke = zeros(n, n)
    ge = zeros(n)

    assembler = start_assemble(K, r)

    for cell in CellIterator(dh)
        cell_id = cellid(cell)
        ue = u[celldofs(cell)]

        assemble_element!(ke, ge, cell, cv, fv, mp_cg, mp_pz, is_cg[cell_id], ue, ΓN, kw, g_bph, time)
        assemble!(assembler, celldofs(cell), ke, ge)
    end

    return K, r
end
````

## Growth solver

`solveGrowthProstateSteps` defines the material and model parameters and runs the
incremental Newton-Raphson analysis:

- The CG is stiffer than the PZ (``E = 6`` and ``3``, both with ``\nu = 0.4``). The
  Lamé parameters follow from
  ``\mu = E/(2(1+\nu))`` and ``\lambda = E\nu/((1+\nu)(1-2\nu))``.
- `kw` is the Winkler spring stiffness on the exterior surface, and `g_bph` the growth
  rate. At the final time ``t`` the CG volume ratio is ``\vartheta = e^{g_\text{bph} t}``.
- No Dirichlet conditions are applied: the springs on the exterior surface support
  the prostate, so the Newton system is solved for all DOFs.

The pseudo-time runs from ``0`` to `time` in `numSteps` increments, so ``t = 0`` (the
undeformed state) is the first entry. At each time Newton iterations are performed
until the residual norm is below `NEWTON_TOL`. The converged nodal displacements and
their magnitudes are stored for visualisation.

````julia
function solveGrowthProstateSteps(grid, time, numSteps)

    Youngs_cg = 6.0
    ν_cg = 0.4
    Youngs_pz = 3.0
    ν_pz = 0.4

    μ_cg = Youngs_cg / (2.0 * (1.0 + ν_cg))
    λ_cg = Youngs_cg * ν_cg / ((1.0 + ν_cg) * (1.0 - 2.0 * ν_cg))
    mp_cg = NeoHooke(μ_cg, λ_cg)

    μ_pz = Youngs_pz / (2.0 * (1.0 + ν_pz))
    λ_pz = Youngs_pz * ν_pz / ((1.0 + ν_pz) * (1.0 - 2.0 * ν_pz))
    mp_pz = NeoHooke(μ_pz, λ_pz)

    kw = 0.23
    g_bph = 0.12

    cv, fv, dh = fem_params(grid)
    ΓN = getfacetset(grid, "exterior")

    nd = ndofs(dh)
    Δt = time / numSteps

    NEWTON_TOL = 1.0e-8
    NEWTON_MAXITER = 100

    # Storage
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)
    # Newton vectors
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    K = allocate_matrix(dh)
    r = zeros(nd)

    for (step, t) in enumerate(0.0:Δt:time)
        println("\n=== Growth time step $step, t = $t ===")
        fill!(Δu, 0.0)
        newton_itr = 0

        while true
            u .= un .+ Δu
            assemble_global!(K, r, dh, cv, fv, mp_cg, mp_pz, is_cg, u, ΓN, kw, g_bph, t)
            normr = norm(r)
            if normr < NEWTON_TOL
                println("  Converged in $newton_itr Newton iterations, residual = $normr")
                break
            elseif newton_itr >= NEWTON_MAXITER
                error("Newton failed to converge at time t = $t, residual = $normr")
            end
            fill!(ΔΔu, 0.0)
            ΔΔu .= K \ r

            Δu .-= ΔΔu
            newton_itr += 1
        end
        un .= u
        # Extract nodal displacement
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

## Run the simulation

Growth is simulated up to ``t = 4`` in 25 increments. This gives 26 stored states,
including the undeformed one, and a final CG volume ratio of
``\vartheta = e^{0.48} \approx 1.62``.

````julia
time = 4.0
numSteps = 25  # step 1 = undeformed, steps 2-11 = t=0.1, 0.2, ..., 1.0
UT, UT_mag, ut_mag_max = solveGrowthProstateSteps(grid, time, numSteps)
````

## Visualization

The deformed node positions ``\mathbf{x} = \mathbf{X} + \mathbf{u}`` are built for every
stored step, and fixed axis limits are chosen to enclose all of them.

````julia
numInc = length(UT)

scale = 1.0
VT = [V_tet .+ scale .* UT[i] for i in 1:(numSteps + 1)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V_tet) for V_tet in VT])
max_p = maxp([maxp(V_tet) for V_tet in VT])
````

The prostate boundary surface is plotted, coloured by displacement magnitude (mm), on a
colour scale fixed to the largest displacement over the whole history. The slider steps
through the growth increments.

````julia
fig = Figure(size = (1000, 600))
stepStart = 1 # Start at undeformed
ax3 = AxisGeom(fig[1, 1], title = "Step: $stepStart")

xlims!(ax3, min_p[1], max_p[1])
ylims!(ax3, min_p[2], max_p[2])
zlims!(ax3, min_p[3], max_p[3])

hp = meshplot!(
    ax3, Fb_tet, VT[stepStart + 1];
    strokewidth = 2,
    color = UT_mag[stepStart + 1],
    transparency = false,
    colormap = Reverse(:Spectral),
    colorrange = (0, maximum(ut_mag_max))
)

Colorbar(fig[1, 2], hp.plots[1], label = "Displacement magnitude [mm]",
labelsize=24, ticklabelsize=20, height=Relative(0.75),
         width=30, ticksize=8, tickwidth=1.5, spinewidth=1.5)
         colgap!(fig.layout, 1, 10)

hSlider = Slider(fig[2, 1], range = incRange, startvalue = stepStart, linewidth = 30)

on(hSlider.value) do stepIndex
    i = stepIndex + 1   # shift to 1-based indexing
    hp[1] = GeometryBasics.Mesh(VT[i], Fb_tet)
    hp.color = UT_mag[i]
    ax3.title = "Step: $stepIndex"
end

slidercontrol(hSlider, ax3)
display(GLMakie.Screen(), fig)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

