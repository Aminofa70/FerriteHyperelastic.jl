# Figure 6d: Deformed prostate after growth of the central gland (benign prostatic hyperplasia).
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry/mesh: prostate surface from assets/stl/prostate_0002.stl (mm), remeshed with Geogram and
#   meshed with linear tetrahedra by TetGen. The boundary is split into urethra and exterior face sets.
#   The central gland (CG) surface cg_0002.stl marks which integration points belong to the CG;
#   the rest is peripheral zone (PZ).
# Material: compressible Neo-Hookean, E = 6.0 (CG) and 3.0 (PZ), nu = 0.4 for both.
# Growth: isotropic volumetric growth in the CG only, theta = exp(g_bph t), g_bph = 0.12,
#   multiplicative split F = Fe Fg with Fg = theta^(1/3) I.
# Boundary conditions: no Dirichlet conditions; deformation-dependent Winkler springs (kw = 0.23)
#   on the exterior surface hold the body; the urethra is traction-free.
# Solver: Newton-Raphson, time 0 to 4 in 25 increments.
# Plot: deformed boundary coloured by displacement magnitude with the undeformed edges overlaid,
#   saved as Figure_6d (SVG, PDF, PNG).

# --- Packages ---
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

# Vector-graphics backend and LaTeX fonts for publication figures.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Prostate surface ---
# Load the prostate surface (STL, units mm) and convert it to Comodo faces/points.
fileName_prostate = joinpath(FerriteHyperelastic_dir(), "assets", "stl", "prostate_0002.stl")
M_pr = load(fileName_prostate)
F_pr = tofaces(faces(M_pr))
V_pr = topoints(coordinates(M_pr))
length(V_pr)

# Report the vertex count and the enclosed volume of the original surface (1 cc = 1000 mm^3).
printstyled("\n★★ Orginal Number Of The Prostate Surface Vertices ★★\n"; color=:cyan, bold=true)
printstyled(@sprintf("%.4f", length(V_pr)); color=:yellow, bold=true)
println("----------------------------")

vol_mm³_pr_stl = surfacevolume(F_pr, V_pr)
vol_cc_pr_stl = vol_mm³_pr_stl / 1000
printstyled("\n★★ Orginal Surface Volume Of The Prostate ★★\n"; color=:cyan, bold=true)
printstyled(@sprintf("%.4f cc\n", vol_cc_pr_stl); color=:yellow, bold=true)
print()
println("----------------------------")

# --- Surface clean-up and remeshing ---
# Merge duplicate vertices, then remesh the surface with Geogram to about nb_pts uniform points.
F_pr, V_pr, _, _ = mergevertices(F_pr, V_pr; roundVertices=true)

nb_pts = 2550
F_pr, V_pr = ggremesh(F_pr, V_pr;
    nb_pts=nb_pts, remesh_anisotropy=0.0, remesh_gradation=0.0,
    pre_max_hole_area=0, pre_max_hole_edges=0,
    post_max_hole_area=0, quiet=0, suppress=true)

# --- Tetrahedral mesh ---
# Target element volume = volume of a regular tetrahedron with edge length equal to the
# median surface edge length: h^3 / (6 sqrt(2)).
D = Comodo.edgelengths(F_pr, V_pr)
h_target = median(D)
tet_vol_regular = h_target^3 / (6.0 * sqrt(2.0))
volume_scale = 1.0
max_tet_vol = volume_scale * tet_vol_regular
q_number = 1.2

# TetGen switches: p = mesh the closed surface, q1.414 = radius-edge quality bound,
# a = maximum element volume, Y = keep boundary faces unsplit, O3/7 = mesh optimisation, Q = quiet.
stringOpt = "pq1.414a$(max_tet_vol)YO3/7Q"
E_tet, V_tet, CE_tet, Fb_tet, CFb_tet = Comodo.tetgenmesh(F_pr, V_pr; stringOpt=stringOpt)

# Faces of all elements and the total meshed volume (compare with the STL volume above).
F_tet = Comodo.element2faces(E_tet)
tet_volumes_mm³ = Comodo.tetvolume(E_tet, V_tet)
tet_volumes_cc = tet_volumes_mm³/1000
printstyled("\n★★ Tet4 Volume Of The Prostate ★★\n"; color=:red, bold=true)
printstyled(@sprintf("%.4f cc\n", sum(tet_volumes_cc)); color=:yellow, bold=true)
print()
println("----------------------------")

# Report the number of linear tetrahedral (Tet4) elements.
printstyled("\n★★ Tet4 Elements ★★\n"; color=:red, bold=true)
printstyled(@sprintf("%.4f", length(E_tet)); color=:yellow, bold=true)
print()
println("----------------------------")

# --- Boundary surfaces ---
# Split the boundary faces into the inner urethra channel and the outer surface. Faces whose
# normal points towards the centroid seed the urethra; neighbours with normal·(outward direction)
# < threshold are added to it. Tune threshold to capture the urethra accurately.
threshold = 0.7
Fb_urethra, Fb_exterior = FerriteHyperelastic.add_boundary(Fb_tet, V_tet, threshold)

# Convert the Comodo mesh to a Ferrite grid and register both surfaces as face sets.
grid = ComodoToFerrite( E_tet, V_tet)
addface!(grid, "urethra", Fb_urethra)
addface!(grid, "exterior", Fb_exterior)

# --- Central gland (CG) surface ---
# Load and remesh the CG surface. It is used only to decide which integration points lie in the
# CG (the growing region); the rest of the prostate is treated as peripheral zone (PZ).
M_cg = load(joinpath(FerriteHyperelastic_dir(), "assets", "stl", "cg_0002.stl"))
F_cg = tofaces(GeometryBasics.faces(M_cg))
V_cg = topoints(GeometryBasics.coordinates(M_cg))
F_cg, V_cg, _, _ = mergevertices(F_cg, V_cg)

F_cg, V_cg = ggremesh(F_cg, V_cg;
                      nb_pts=2550, remesh_anisotropy=0.0, remesh_gradation=0.0,
                      pre_max_hole_area=0, pre_max_hole_edges=0, post_max_hole_area=0,
                      quiet=1, suppress=true)

# --- Region flags ---
# For every cell and quadrature point, flag whether the point lies inside the CG surface.
# Same quadrature rule (order 2) as used in the FE assembly, so the flags line up per point.
ip_scalar = Lagrange{RefTetrahedron,1}()
qr_scalar = QuadratureRule{RefTetrahedron}(2)
is_cg = flag_interior_qpoints(grid, ip_scalar, qr_scalar, F_cg, V_cg)

# --- FE setup ---
# Linear tetrahedra with a vector displacement field :u. Returns the cell values, facet values
# (for the boundary springs) and the DofHandler.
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
# Compressible Neo-Hookean material with Lame parameters mu and lambda.
struct NeoHooke
    μ::Float64
    λ::Float64
end

# Strain energy as a function of the right Cauchy-Green tensor C:
# Psi = mu/2 (I1 - 3) - mu ln J + lambda/2 (ln J)^2,  I1 = tr C,  J = sqrt(det C)
function Ψ(C, mp::NeoHooke)
    μ = mp.μ
    λ = mp.λ
    Ic = tr(C)
    J = sqrt(det(C))
    return μ / 2 * (Ic - 3) - μ * log(J) + λ / 2 * (log(J))^2
end

# Second Piola-Kirchhoff stress S = 2 dPsi/dC and tangent dS/dC = 4 d2Psi/dC2,
# obtained by automatic differentiation of Psi.
function constitutive_driver(C, mp::NeoHooke)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end

# --- Element assembly ---
# Element stiffness ke and residual ge for one cell: Neo-Hookean bulk with isotropic volumetric
# growth in the CG, plus deformation-dependent (follower) Winkler springs on the exterior surface.
# is_cg_cell holds the CG flag of each quadrature point of this cell; time is the growth time.
function assemble_element!(ke, ge, cell, cv, fv, mp_cg, mp_pz, is_cg_cell, ue, ΓN, kw, g_bph, time)

    reinit!(cv, cell)
    fill!(ke, 0.0)
    fill!(ge, 0.0)

    ndofs_cell = getnbasefunctions(cv)

    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)

        # CG points get the CG material and grow (H = 1); PZ points do not grow (H = 0).
        mp = is_cg_cell[qp] ? mp_cg : mp_pz
        H = is_cg_cell[qp] ? 1.0 : 0.0

        # Total deformation gradient F = I + grad u
        ∇u = function_gradient(cv, qp, ue)
        F_def = one(∇u) + ∇u

        # Volumetric growth ratio theta = exp(H g_bph t); growth tensor Fg = theta^(1/3) I
        ϑ = exp(H * g_bph * time)

        # Elastic part Fe = F Fg^-1 and Ce = Fe' Fe
        Fe = ϑ^(-1.0 / 3.0) * F_def
        Ce = tdot(Fe)

        Se, ∂Se∂Ce = constitutive_driver(Ce, mp)

        # Pull back to the reference configuration: S = Fg^-1 Se Fg^-T = theta^(-2/3) Se,
        # and since Ce = theta^(-2/3) C, dS/dC = theta^(-4/3) dSe/dCe.
        S = ϑ^(-2.0 / 3.0) * Se
        ∂S∂C = ϑ^(-4.0 / 3.0) * ∂Se∂Ce

        # First Piola-Kirchhoff stress P = F S and tangent dP/dF
        P = F_def ⋅ S
        I_tensor = one(S)
        ∂P∂F = otimesu(I_tensor, S) + 2.0 * F_def ⋅ ∂S∂C ⊡ otimesu(F_def', I_tensor)

        # Residual: int grad(du) : P dV; stiffness: int grad(du) : dP/dF : grad(du_j) dV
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

    # Winkler springs on the exterior surface: traction t = kw Phi u acting against the
    # displacement, with Phi = J sqrt(N . C^-1 . N) = da/dA (Nanson), so the spring force scales
    # with the current surface area.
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

                # Linearisation: dPhi = sqrt(alpha) dJ + J/(2 sqrt(alpha)) dalpha, with
                # dJ = J F^-T : dF and dalpha = -m . dC . m, m = C^-1 N.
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

# --- Global assembly ---
# Assemble the global tangent K and residual r over all cells for displacement u at time `time`.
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

# --- Solver ---
# Quasi-static growth simulation from t = 0 to `time` in numSteps increments, solved with
# Newton-Raphson at each step. Returns per-step nodal displacement vectors (UT), their
# magnitudes (UT_mag) and the maximum magnitude per step (ut_mag_max).
function solveGrowthProstateSteps(grid, time, numSteps)

    # Material parameters: the CG is stiffer than the PZ. Lame parameters from E and nu.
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

    # Winkler spring stiffness on the exterior surface and the CG growth rate (BPH growth)
    kw = 0.23
    g_bph = 0.12

    cv, fv, dh = fem_params(grid)
    ΓN = getfacetset(grid, "exterior")

    nd = ndofs(dh)
    Δt = time / numSteps

    NEWTON_TOL = 1.0e-8
    NEWTON_MAXITER = 100

    # Storage for the results at each time step
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)
    # un: converged solution of the previous step; Δu: increment in the current step;
    # ΔΔu: Newton correction
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    K = allocate_matrix(dh)
    r = zeros(nd)

    # Time loop; t = 0 is included as the first step, so numSteps + 1 steps in total.
    for (step, t) in enumerate(0.0:Δt:time)
        println("\n=== Growth time step $step, t = $t ===")
        fill!(Δu, 0.0)
        newton_itr = 0

        # Newton-Raphson iterations. There are no Dirichlet conditions: the body is held only by
        # the Winkler springs on the exterior surface.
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
        # Nodal displacements for post-processing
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

# --- Run ---
# Growth time and number of time increments
time = 4.0
numSteps = 25
UT, UT_mag, ut_mag_max = solveGrowthProstateSteps(grid, time, numSteps)

# --- Post-processing ---
# Deformed configuration at the final step (scale = displacement magnification) and plot limits
# that contain both undeformed and deformed shapes.
numInc = length(UT)
scale = 1.0

V0 = [Point{3, Float64}(v[1], v[2], v[3]) for v in V_tet]
V_def = V0 .+ scale .* UT[end]
u_mag = UT_mag[end]

allp = vcat(V0, V_def)
min_p = minp(allp)
max_p = maxp(allp)

# --- Plot ---
# Deformed boundary coloured by displacement magnitude, with the undeformed boundary edges drawn
# as thin lines for reference.
fig = Figure(size=(1000, 1000), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=450, height=700,
              viewmode=:fitzoom, protrusions=(70, 30, 25, 0),
              xlabel=L"x\ [\mathrm{mm}]", ylabel=L"y\ [\mathrm{mm}]", zlabel=L"z\ [\mathrm{mm}]",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

hp = meshplot!(ax, Fb_tet, V_def;
               color = u_mag, colormap = Reverse(:Spectral),
               colorrange = (0, maximum(ut_mag_max)),
               strokecolor = :black, strokewidth = 0.0,
               transparency = false, rasterize = 4)

# Collect each undeformed boundary edge once (sorted node pair) and draw it as a line segment.
edge_set = Set{Tuple{Int,Int}}()
for f in Fb_tet
    for i in 1:3
        push!(edge_set, minmax(Int(f[i]), Int(f[mod1(i + 1, 3)])))
    end
end
edge_pts = Point3f[]
for (a, b) in edge_set
    push!(edge_pts, Point3f(V0[a]), Point3f(V0[b]))
end
linesegments!(ax, edge_pts, color=(:black, 0.4), linewidth=0.5)
limits!(ax, min_p[1], max_p[1], min_p[2], max_p[2], min_p[3], max_p[3])

Colorbar(fig[1, 2], hp.plots[1], label=L"\Vert \mathbf{u} \Vert\ [\mathrm{mm}]",
         labelsize=24, ticklabelsize=20, height=Relative(0.75),
         width=30, ticksize=8, tickwidth=1.5, spinewidth=1.5)
colgap!(fig.layout, 1, 10)

# --- Save ---
# Write the figure as SVG, PDF and PNG into assets/paper_figures/<format>/.
Fig_case = "Figure_6d"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

fig
