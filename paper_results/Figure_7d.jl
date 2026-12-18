# Figure 7d: Tip displacement of the breast under gravity, FerriteHyperelastic versus Abaqus.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry/mesh: idealised breast (hemisphere of radius r = 40 mm with areola and nipple) from
#   Mammo.breast_surface, meshed with linear tetrahedra by TetGen.
# Material: compressible Yeoh model (Abaqus form), C10 = 3.28599e-4, C20 = 7.28110e-4,
#   C30 = 1.14879e-3 MPa, D1 = 650, D2 = D3 = 0.
# Loading: gravity in -z (density 1e-9 tonne/mm^3, g = 9.81e3 mm/s^2) ramped over 25 load steps;
#   chest-wall nodes fully fixed.
# Solver: displacement-based Newton-Raphson.
# Plot: vertical displacement u3 of the tip (node with the largest downward displacement) versus
#   load factor, compared with Abaqus data; the RMSE is shown in the legend. Saved as Figure_7d
#   (SVG, PDF, PNG).

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Mammo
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
using FerriteHyperelastic.BlockArrays
using FerriteHyperelastic.LinearAlgebra

# Vector-graphics backend and LaTeX fonts for publication figures.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Geometry parameters (lengths in mm) ---
# n: refinement level of the geodesic sphere; r: breast radius; r1, r2: areola and nipple radii;
# w: areola height; h: nipple height; sy: squeeze factor in y;
# gravityShiftPercentage: shift of the shape due to gravity.
n = 3
r = 40.0
r1 = r / 2.5
r2 = r / 7.0
w = (r1 - r2) / 20.0
h = r2 / 1.5
sy = 1.0
gravityShiftPercentage = 0.5

# --- Load parameters ---
# Units are mm, tonne, s, so stresses are in MPa: density 1e-9 tonne/mm^3 (1000 kg/m^3) and
# gravity 9.81e3 mm/s^2. Gravity is ramped linearly over time_steps load steps.
time_steps = 25
step_size = 1.0 / time_steps
numSteps = time_steps
load_time = 1.0
tissueDensity = 1.0e-9
gravityConstant = 9.81 * 1e3
gravityVector = Tensors.Vec{3, Float64}((0.0, 0.0, gravityConstant))

# --- Yeoh material parameters (MPa), matching the Abaqus reference model ---
C10 = 3.28599e-4
C20 = 7.28110e-4
C30 = 1.14879e-3
D1 = 650.0
D2  = 0.0
D3  = 0.0

# Body force per unit reference volume for a given load factor: b = -load_factor rho A.
# With A = +g e3, gravity acts in the -z direction.
function static_moving_frame_gravity_body_force(ρ, A, load_factor)
    return -load_factor * ρ * A
end

# --- Geometry and mesh ---
# Breast surface (Mammo), then linear tetrahedra by TetGen with a region seed at the centroid and
# target element volume = 20 x the regular-tetrahedron volume of the mean surface edge length.
# TetGen switches: p = surface, a = volume constraint, A = region attributes, q = quality, Y = keep surface.
F1, V1, C1, C_skin = breast_surface( n, r, r1, r2, w, h,sy,gravityShiftPercentage)
pointSpacing = mean(edgelengths(F1, V1))
v_region = mean(V1)
vol1 = 20.0 * pointSpacing^3 / (6.0 * sqrt(2.0))
stringOpt = "paAqY"
E, V, CE, Fb, Cb = tetgenmesh(F1,V1;facetmarkerlist = C1, V_regions = [v_region], region_vol = vol1, stringOpt = stringOpt)

# Ferrite grid; the chest wall (boundary faces with marker 2) becomes the facet set "chest".
grid = ComodoToFerrite(E, V)
indices_chest_nodes = unique(reduce(vcat, Fb[Cb .== 2]))
addfacetset!(grid, "chest", boundary_facets(grid, indices_chest_nodes))
F = element2faces(E)
println("Number of elements = ", length(E))

# --- Boundary conditions ---
# Fix all displacement components on the chest wall: u1 = u2 = u3 = 0.
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(   ch,  Dirichlet(     :u,   getfacetset(dh.grid, "chest"),  (x, t) -> Tensors.Vec{3, Float64}((0.0, 0.0, 0.0)), [1, 2, 3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end

# --- FE setup ---
# Linear tetrahedra with a vector displacement field :u. Returns the cell values, facet values
# and the DofHandler.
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

# --- Material model ---
# Compressible Yeoh model in the Abaqus form:
# Psi = sum_i Ci0 (I1bar - 3)^i + sum_i (1/Di) (J - 1)^(2i),  i = 1..3,  I1bar = J^(-2/3) tr C
struct Yeoh
    C10::Float64
    C20::Float64
    C30::Float64
    D1::Float64
    D2::Float64
    D3::Float64
end

# 1/D, with D = 0 meaning that the volumetric term is switched off
invD(D) = D > 0.0 ? 1.0 / D : 0.0

function Ψ(C, mp::Yeoh)
    J = sqrt(det(C))
    Ī₁ = J^(-2 / 3) * tr(C)
    iso = mp.C10 * (Ī₁ - 3) + mp.C20 * (Ī₁ - 3)^2 + mp.C30 * (Ī₁ - 3)^3
    vol = invD(mp.D1) * (J - 1)^2 + invD(mp.D2) * (J - 1)^4 + invD(mp.D3) * (J - 1)^6
    return iso + vol
end

# Second Piola-Kirchhoff stress S = 2 dPsi/dC and tangent dS/dC = 4 d2Psi/dC2,
# obtained by automatic differentiation of Psi.
function constitutive_driver(C, mp::Yeoh)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end

# --- Assembly ---
# Element stiffness ke and residual ge for one cell with body force b (displacement formulation).
# Residual: int grad(du) : P dV - int du . b dV; P = F S is the first Piola-Kirchhoff stress.
function assemble_element!(ke, ge, cell, cv, mp, ue, b)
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
        ∂P∂F = otimesu(I, S) + 2 * otimesu(F, I) ⊡ ∂S∂C ⊡ otimesu(F', I)
        for i in 1:ndofs
            ∇δui = shape_gradient(cv, qp, i)
            δui = shape_value(cv, qp, i)
            ge[i] += (∇δui ⊡ P) * dΩ
            ge[i] -= (δui ⋅ b) * dΩ
            ∇δui∂P∂F = ∇δui ⊡ ∂P∂F
            for j in 1:ndofs
                ∇δuj = shape_gradient(cv, qp, j)
                ke[i, j] += (∇δui∂P∂F ⊡ ∇δuj) * dΩ
            end
        end
    end
    return
end

# Assemble the global tangent K and residual g over all cells for displacement u.
function assemble_global!(K, g, dh, cv, mp, u, b)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    ge = zeros(n)
    assembler = start_assemble(K, g)
    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        ue = u[global_dofs]
        assemble_element!(ke, ge, cell, cv, mp, ue, b)
        assemble!(assembler, global_dofs, ke, ge)
    end
    return
end

# --- Solver ---
# Incremental Newton-Raphson: gravity is ramped linearly over numSteps load steps.
# Returns the load factor of each step and the nodal displacements UT (UT[1] = undeformed).
function solve(mp, grid, numSteps, tissueDensity, gravityVector; NEWTON_TOL = 1.0e-8, NEWTON_MAXITER = 100)
    cv, _, dh = fem_params(grid)
    dbcs = create_bc(dh)

    nd = ndofs(dh)
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    K = allocate_matrix(dh)
    g = zeros(nd)

    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT[1] = [Point{3, Float64}(0.0, 0.0, 0.0) for _ in 1:getnnodes(grid)]
    load_curve = zeros(numSteps + 1)

    apply!(un, dbcs)
    for step in 1:numSteps
        load_factor = step / numSteps
        b = static_moving_frame_gravity_body_force(tissueDensity, gravityVector, load_factor)
        println("\n=== Load step $step / $numSteps, load factor = $load_factor ===")

        Δu .= 0.0
        newton_itr = 0
        while true
            u .= un .+ Δu
            apply!(u, dbcs)
            assemble_global!(K, g, dh, cv, mp, u, b)
            # Convergence is checked on the residual of the free (unconstrained) dofs only.
            normg = norm(g[Ferrite.free_dofs(dbcs)])
            println("  Newton iteration $newton_itr: residual = $normg")
            if normg < NEWTON_TOL
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Newton failed to converge at load factor = $load_factor")
            end
            apply_zero!(K, g, dbcs)
            ΔΔu = K \ g
            apply_zero!(ΔΔu, dbcs)
            Δu .-= ΔΔu
            newton_itr += 1
        end
        un .= u

        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
        UT[step + 1] = [Point{3, Float64}(v[1], v[2], v[3]) for v in u_nodes]
        load_curve[step + 1] = load_factor
    end
    return load_curve, UT
end

# --- Run ---
mp = Yeoh(C10, C20, C30, D1, D2, D3)
load_fer, UT = solve(mp, grid, numSteps, tissueDensity, gravityVector)

# --- Post-processing ---
# Tip = node with the largest downward displacement (most negative u3) at the final step;
# u_tip is its u3 history over all load steps.
i_tip = argmin([u[3] for u in UT[end]])
u_tip = [UT[k][i_tip][3] for k in eachindex(UT)]
println("Tip node = ", i_tip, ", final displacement = ", u_tip[end], " mm")

# Abaqus reference: load factor (step time) and tip displacement u3 in mm
abq_time = [0.0, 0.001, 0.002, 0.0035, 0.00575, 0.009125, 0.0141875, 0.0217813,
            0.0331719, 0.0502578, 0.0758867, 0.11433, 0.171995, 0.258493,
            0.358493, 0.458493, 0.558493, 0.658493, 0.758493, 0.858493,
            0.958493, 1.0]
abq_u = [0.0, -0.0113565, -0.0227134, -0.0397498, -0.0653062, -0.103645,
         -0.161159, -0.247438, -0.376857, -0.570917, -0.861623, -1.29608,
         -1.94181, -2.89016, -3.94609, -4.95114, -5.90243, -6.80055,
         -7.64798, -8.44811, -9.20462, -9.50669]

# Linear interpolation of y(x) at the points xq (x sorted; extrapolates linearly beyond the ends).
function interp_linear(xq, x, y)
    return [begin
        k = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
        y[k] + (y[k+1] - y[k]) * (xi - x[k]) / (x[k+1] - x[k])
    end for xi in xq]
end

# Root-mean-square error between two vectors of equal length
rmse(a, b) = sqrt(sum(abs2, a .- b) / length(a))

# RMSE between the Ferrite curve interpolated at the Abaqus load factors and the Abaqus values
err = rmse(interp_linear(abq_time, load_fer, u_tip), abq_u)
@printf("RMSE (Ferrite vs Abaqus) = %.4e mm\n", err)

# --- Plot ---
# Ferrite result as a black line, Abaqus data as red markers with a small white highlight.
c_fer = colorant"black"
c_abq = RGB(0.85, 0.15, 0.15)
c_abq_edge = colorant"darkred"
rm = @sprintf("%.2e", err)

fig = Figure(size=(900, 750), fontsize=22, backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=650, height=480,
          xlabel=L"\mathrm{Load\ factor}", ylabel=L"u_3\ [\mathrm{mm}]",
          xlabelsize=24, ylabelsize=24, xticklabelsize=20, yticklabelsize=20)

lines!(ax, load_fer, u_tip, color=c_fer, linewidth=3)
scatter!(ax, abq_time, abq_u, color=c_abq, strokecolor=c_abq_edge, strokewidth=0.8, markersize=13)
scatter!(ax, abq_time, abq_u, color=(:white, 0.8), strokewidth=0, markersize=4,
         marker_offset=Vec2f(-2.5, 2.5))

# Leave an empty band above u3 = 0 so the top-left legend does not cover the curves,
# which start at 0 in the top-left corner and go down. headroom is a fraction of |u_min|.
u_min = min(minimum(u_tip), minimum(abq_u))
headroom = 0.45
ylims!(ax, 1.05 * u_min, -headroom * u_min)

# One framed legend in the top left: the RMSE as title, then the two solutions.
axislegend(ax,
    [LineElement(color=c_fer, linewidth=3),
     [MarkerElement(marker=:circle, color=c_abq, strokecolor=c_abq_edge, strokewidth=0.8, markersize=13,
                    points=Point2f[(0.5, 0.5)]),
      MarkerElement(marker=:circle, color=(:white, 0.8), strokewidth=0, markersize=4,
                    points=Point2f[(0.42, 0.62)])]],
    [L"\mathrm{FerriteHyperelastic}", L"\mathrm{Abaqus}"],
    L"\mathrm{RMSE} = %$(rm)",
    titlefont=:regular, titlesize=18, titlehalign=:left,
    position=:lt, labelsize=18, rowgap=2,
    framevisible=true, framecolor=:black, framewidth=1.0,
    backgroundcolor=:white,
    padding=(8, 8, 6, 6),
    margin=(8, 8, 8, 8))

resize_to_layout!(fig)

# --- Save ---
# Write the figure as SVG, PDF and PNG into assets/paper_figures/<format>/.
Fig_case = "Figure_7d"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
