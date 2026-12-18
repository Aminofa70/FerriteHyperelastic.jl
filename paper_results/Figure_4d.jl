# Figure 4d: deformed configuration of a fiber-reinforced (HGO) cube in pure shear.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry/mesh: unit cube [0, 1]^3 (mm) meshed with 4 x 4 x 4 linear hexahedra.
# Material: nearly incompressible Holzapfel-Gasser-Ogden model with one fiber family along x:
#   mu = 3 kPa, nu = 0.49, k1 = 2.3632 kPa, k2 = 0.8393, kappa = 0 (units MPa, mm).
# Loading: pure shear. u_x = 0 on the left face, u_y = 0 on the front and back faces, u_z = 0 on
#   the bottom face; the right face is pulled in x up to a stretch lambda = 2.0 in 40 steps.
# Solver: incremental Newton-Raphson with an automatic-differentiation tangent.
# Output: the final deformed mesh coloured by displacement magnitude, with the undeformed mesh edges
#   drawn on top; saved as SVG, PDF and PNG under assets/paper_figures/.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.LinearAlgebra
using FerriteHyperelastic.ForwardDiff
using FerriteHyperelastic.Printf

# Vector-graphics backend and LaTeX fonts for publication figures.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Mesh ---
# Build a box [0, L] x [0, W] x [0, H] of nx x ny x nz hexahedra; returns a Ferrite Grid.
function create_grid(L, W, H, nx, ny, nz)
    grid = generate_grid(Hexahedron, (nx, ny, nz),
        Ferrite.Vec{3}((0.0, 0.0, 0.0)), Ferrite.Vec{3}((L, W, H)))
    return grid
end

# Unit cube with 4 x 4 x 4 elements; FerriteToComodo gives the mesh in Comodo form
# (V = nodes, Fb = boundary faces) for plotting.
L, W, H    = 1.0, 1.0, 1.0
nx, ny, nz = 4, 4, 4
grid = create_grid(L, W, H, nx, ny, nz)
E , V, F, Fb, CFb_type   = FerriteToComodo(grid)

# --- FE setup ---
# Linear vector Lagrange interpolation with a 2 x 2 x 2 Gauss rule; returns cell and facet values
# (the facet values are not used in this script).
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

# DofHandler with a single linear displacement field :u.
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefHexahedron, 1}()^3)
    Ferrite.close!(dh)
    return dh
end

# --- Boundary conditions ---
# Pure shear: pulled in x, no lateral contraction in y (front and back fixed in y), free in z.
# The right face gets u_x = t, where the "time" t passed to update! is the prescribed displacement.
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "left"),   (x, t) -> [0.0], [1]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "front"),  (x, t) -> [0.0], [2]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "right"),  (x, t) -> [t],   [1]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "back"),   (x, t) -> [0.0], [2]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end

# --- Material model ---
# Holzapfel-Gasser-Ogden model with one fiber family a0:
#   Psi = C10 (I1b - 3) + (1/D) ((J^2 - 1)/2 - ln J) + k1/(2 k2) [exp(k2 <Eb>^2) - 1]
#   Eb = kappa (I1b - 3) + (1 - 3 kappa) (I4b - 1),  I4b = a0 . Cb a0,  Cb = J^(-2/3) C
# <Eb> = max(Eb, 0): fibers carry load only in tension.
struct HGO
    C10::Float64
    D::Float64
    k1::Float64
    k2::Float64
    κ::Float64
    a0::Ferrite.Vec{3, Float64}
end

# Strain energy density Psi(F): isochoric matrix + volumetric + fiber parts.
function Ψ(F, mp::HGO)
    J = det(F)
    C̄ = J^(-2 / 3) * tdot(F)
    Ī₁ = tr(C̄)
    Ī₄ = mp.a0 ⋅ (C̄ ⋅ mp.a0)
    Ē = mp.κ * (Ī₁ - 3) + (1 - 3 * mp.κ) * (Ī₄ - 1)
    Ē₊ = max(Ē, zero(Ē))
    Ψiso = mp.C10 * (Ī₁ - 3)
    Ψvol = (1 / mp.D) * ((J^2 - 1) / 2 - log(J))
    Ψfib = mp.k1 / (2 * mp.k2) * (exp(mp.k2 * Ē₊^2) - 1)
    return Ψiso + Ψvol + Ψfib
end

# First Piola-Kirchhoff stress P = dPsi/dF and tangent d2Psi/dF2 by automatic differentiation.
function constitutive_driver(F, mp::HGO)
    ∂²Ψ∂F², ∂Ψ∂F = Tensors.hessian(y -> Ψ(y, mp), F, :all)
    return ∂Ψ∂F, ∂²Ψ∂F²
end

# --- Assembly ---
# Element residual ge = int P : grad(du) dV and tangent ke = int grad(du) : A : grad(du) dV.
function assemble_element!(ke, ge, cell, cv, mp, ue)
    reinit!(cv, cell)
    fill!(ke, 0.0)
    fill!(ge, 0.0)
    ndofs = getnbasefunctions(cv)
    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)
        ∇u = function_gradient(cv, qp, ue)
        F = one(∇u) + ∇u
        P, A = constitutive_driver(F, mp)
        for i in 1:ndofs
            ∇δui = shape_gradient(cv, qp, i)
            ge[i] += (∇δui ⊡ P) * dΩ
            ∇δuiA = ∇δui ⊡ A
            for j in 1:ndofs
                ∇δuj = shape_gradient(cv, qp, j)
                ke[i, j] += (∇δuiA ⊡ ∇δuj) * dΩ
            end
        end
    end
    return
end

# Assemble the global tangent K and residual g (in place) for the current displacement u.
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

# Global indices of the u_x dofs on the right face; their residual entries summed give the reaction force.
function right_x_dofs(dh)
    ch_temp = ConstraintHandler(dh)
    add!(ch_temp, Dirichlet(:u, getfacetset(dh.grid, "right"), (x, t) -> [0.0], [1]))
    close!(ch_temp)
    return ch_temp.prescribed_dofs
end

# --- Parameters ---
# Units: MPa and mm. Fibers along x.
μ  = 3.0e-3
ν  = 0.49
k1 = 2.3632e-3
k2 = 0.8393
κ  = 0.0
a0 = Ferrite.Vec{3}((1.0, 0.0, 0.0))

# C10 = mu/2; bulk modulus K = 2 mu (1 + nu) / (3 (1 - 2 nu)); D = 2/K.
C10   = μ / 2
Kbulk = 2μ * (1 + ν) / (3 * (1 - 2ν))
Dpar  = 2 / Kbulk

mp = HGO(C10, Dpar, k1, k2, κ, a0)

λ_max = 2.0
numSteps = 40
A0 = W * H

# --- Solver ---
# Incremental Newton-Raphson from λ = 1 to λ_max in numSteps steps (uses the globals L and A0).
# The convergence test is relative: |g_free| < tol * max(1, max |g|), where max |g| includes reactions.
# Returns the stretch history, the nominal stress P11 = reaction / A0, and per-step nodal
# displacements (points, magnitudes and max magnitude); index 1 is the undeformed state.
function solve_fe(grid, mp, λ_max, numSteps; NEWTON_TOL = 1.0e-9, NEWTON_MAXITER = 50)
    dh = create_dofhandler(grid)
    ch = create_bc(dh)
    cv, _ = create_values()
    rx = right_x_dofs(dh)

    nd = ndofs(dh)
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    K = allocate_matrix(dh)
    g = zeros(nd)

    λ_curve = ones(numSteps + 1)
    P_curve = zeros(numSteps + 1)

    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)
    UT[1] = [Point{3, Float64}(0.0, 0.0, 0.0) for _ in 1:getnnodes(grid)]
    UT_mag[1] = zeros(getnnodes(grid))

    apply!(un, ch)
    for step in 1:numSteps
        # Right-face displacement u_x = (λ - 1) L for this step.
        λ = 1.0 + (λ_max - 1.0) * step / numSteps
        Ferrite.update!(ch, (λ - 1.0) * L)
        println("\n=== Step $step / $numSteps, λ = $λ ===")

        fill!(Δu, 0.0)
        newton_itr = 0
        while true
            u .= un .+ Δu
            apply!(u, ch)
            assemble_global!(K, g, dh, cv, mp, u)
            normg = norm(g[Ferrite.free_dofs(ch)])
            println("  Newton iteration $newton_itr: residual = $normg")
            if normg < NEWTON_TOL * max(1.0, maximum(abs, g))
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Newton failed to converge at λ = $λ")
            end
            apply_zero!(K, g, ch)
            ΔΔu = K \ g
            apply_zero!(ΔΔu, ch)
            Δu .-= ΔΔu
            newton_itr += 1
        end
        un .= u

        λ_curve[step + 1] = λ
        P_curve[step + 1] = sum(g[rx]) / A0

        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
        disp_pts = [Point{3, Float64}(v[1], v[2], v[3]) for v in u_nodes]
        UT[step + 1] = disp_pts
        UT_mag[step + 1] = norm.(disp_pts)
        ut_mag_max[step + 1] = maximum(UT_mag[step + 1])
    end
    return λ_curve, P_curve, UT, UT_mag, ut_mag_max
end

λ_fe, P_fe, UT, UT_mag, ut_mag_max = solve_fe(grid, mp, λ_max, numSteps)

# --- Post-processing ---
# Deformed nodes at the last step (scale = 1 gives the true deformation), plus axis limits
# that contain both the undeformed and the deformed shape.
numInc = length(UT)
scale = 1.0

V0 = [Point{3, Float64}(v[1], v[2], v[3]) for v in V]
V_def = V0 .+ scale .* UT[end]
u_mag = UT_mag[end]

allp = vcat(V0, V_def)
min_p = minp(allp)
max_p = maxp(allp)

# --- Plotting ---
# Deformed boundary surface coloured by displacement magnitude, viewed from a rotated camera
# (azimuth 1.1 pi, elevation pi/8).
fig = Figure(size=(1000, 1000), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=450, height=700,
              viewmode=:fitzoom, protrusions=(70, 30, 25, 0),
              azimuth=1.1π, elevation=π/8,
              xlabel=L"x\ [\mathrm{mm}]", ylabel=L"y\ [\mathrm{mm}]", zlabel=L"z\ [\mathrm{mm}]",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)
hp = meshplot!(ax, Fb, V_def;
               color = u_mag, colormap = :jet1,
               colorrange = (0, maximum(ut_mag_max)),
               strokecolor = :black, strokewidth = 0.0,
               transparency = false, rasterize = 4)

# Edges of the undeformed boundary quads (V0), drawn as line segments over the surface.
edge_pts = Point3f[]
for f in Fb
    for i in 1:4
        push!(edge_pts, Point3f(V0[f[i]]), Point3f(V0[f[mod1(i + 1, 4)]]))
    end
end
linesegments!(ax, edge_pts, color=:black, linewidth=0.8)

limits!(ax, min_p[1], max_p[1], min_p[2], max_p[2], min_p[3], max_p[3])

Colorbar(fig[1, 2], hp.plots[1], label=L"\Vert \mathbf{u} \Vert\ [\mathrm{mm}]",
         labelsize=24, ticklabelsize=20, height=Relative(0.75),
         width=30, ticksize=8, tickwidth=1.5, spinewidth=1.5)
colgap!(fig.layout, 1, 10)

# --- Save ---
# Write the figure as SVG, PDF and PNG (4x resolution) under assets/paper_figures/.
Fig_case = "Figure_4d"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

fig
