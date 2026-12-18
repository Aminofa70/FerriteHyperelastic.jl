# Figure 2b: deformed state of a cube under uniaxial tension (Ferrite solver).
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# - Geometry: 10 x 10 x 10 mm cube, 5 x 5 x 5 hex8 elements (Comodo hexbox, converted to a Ferrite grid).
# - Material: compressible neo-Hookean, E = 1.0, ν = 0.40,
#   Psi = mu/2 (I1 - 3) - mu ln J + lambda/2 (ln J)^2.
# - Boundary conditions: u3 = 0 on the bottom face, u2 = 0 on the front face, u1 = 0 on the left face,
#   prescribed u3 on the top face, increased linearly to 6 mm (tension) in 10 steps.
# - Solver: full Newton-Raphson with trilinear (Lagrange order 1) elements and a sparse direct
#   linear solve; the top-face reaction force Fz is also computed.
# - Output: final deformed mesh coloured by displacement magnitude, with the undeformed mesh edges,
#   saved as SVG, PDF and PNG in assets/paper_figures/.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics

CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Control parameters ---
# load_value is the magnitude of the top-face displacement [mm]; loadingOption sets its sign.
load_value = 6
loadingOption = "tension"
numSteps = 10
E_youngs = 1.0
ν = 0.40

# --- Geometry and mesh ---
# hexbox face labels: 1 = bottom, 2 = top, 3 = front, 6 = left.
boxDim = [10, 10, 10]
boxEl  = [5, 5, 5]
E,V,F,Fb,CFb_type = hexbox(boxDim,boxEl)
Fb_bottom = Fb[CFb_type.==1]
Fb_top = Fb[CFb_type.==2]
Fb_s1 = Fb[CFb_type.==6]
Fb_s2 = Fb[CFb_type.==3]

# Final top-face displacement in z: positive for tension, negative for compression.
if loadingOption=="tension"
    displacement_prescribed = load_value
elseif loadingOption=="compression"
    displacement_prescribed = -load_value
end

# --- Ferrite grid ---
# Convert the Comodo mesh to a Ferrite grid and name the boundary faces.
grid = ComodoToFerrite(E, V)
addface!(grid, "bottom", Fb[CFb_type .== 1])
addface!(grid, "front", Fb[CFb_type .== 3])
addface!(grid, "top", Fb[CFb_type .== 2])
addface!(grid, "left", Fb[CFb_type .== 6])

# --- Material model ---
# Neo-Hookean material parameters: shear modulus μ and Lamé constant λ.
struct NeoHooke
    μ::Float64
    λ::Float64
end

# Strain energy density as a function of the right Cauchy-Green tensor C:
# Psi = mu/2 (I1 - 3) - mu ln J + lambda/2 (ln J)^2, with I1 = tr(C) and J = sqrt(det(C)).
function Ψ(C, mp::NeoHooke)
    μ = mp.μ
    λ = mp.λ
    Ic = tr(C)
    J = sqrt(det(C))
    return μ / 2 * (Ic - 3) - μ * log(J) + λ / 2 * (log(J))^2
end

# Second Piola-Kirchhoff stress S = 2 dPsi/dC and tangent dS/dC = 2 d2Psi/dC2,
# both obtained by automatic differentiation of Ψ.
function constitutive_driver(C, mp::NeoHooke)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end;

# --- FE setup ---
# Cell and facet values for trilinear vector-valued hexahedra with 2 x 2 x 2 Gauss quadrature.
function create_values()
    ip = Lagrange{RefHexahedron,1}()^3
    qr = QuadratureRule{RefHexahedron}(2)
    qr_face = FacetQuadratureRule{RefHexahedron}(2)
    return CellValues(qr, ip), FacetValues(qr_face, ip)
end

# DofHandler with a single 3-component displacement field :u.
function create_dofhandler(grid)
    dh = DofHandler(grid)
    add!(dh, :u, Lagrange{RefHexahedron,1}()^3)
    close!(dh)
    return dh
end

# --- Boundary conditions ---
# Symmetry supports on the bottom (u3), front (u2) and left (u1) faces, and a prescribed u3 on the
# top face. The top value is the time argument t, so update!(ch, u) sets the displacement directly.
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [t], [3])
    add!(ch, dbc)
    Ferrite.close!(ch)
    t = 0.0
    Ferrite.update!(ch, t)
    return ch
end

# --- Assembly ---
# Element residual ge and tangent ke for element displacements ue.
# F = I + grad u, C = F^T F, P = F S, and dP/dF = (I ⊗ S) + 2 (F ⊗ I) : dS/dC : (F^T ⊗ I)
# (⊗ is the upper open product otimesu).
function assemble_element!(ke, ge, cell, cv, mp, ue)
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

# Assemble the global tangent K and internal force vector g for the current displacement u.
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
end;

# Global dof indices of the x, y and z displacement components on the top face.
# A temporary ConstraintHandler on each component is used only to collect the dofs.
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

# --- Solver ---
# Incremental Newton-Raphson solve of the quasi-static problem.
# Inputs: Young's modulus E, Poisson's ratio ν, the grid, the final top displacement and the step count.
# Returns per-step nodal displacements UT, their magnitudes, the maximum magnitude, the reaction Fz,
# the load factor and the applied displacement.
function solve(E, ν, grid, displacement_prescribed, numSteps)

    # Lamé parameters from E and ν.
    μ = E / (2 * (1 + ν))
    λ = (E * ν) / ((1 + ν) * (1 - 2ν))
    mp = NeoHooke(μ, λ)

    dh = create_dofhandler(grid)
    dbcs = create_bc(dh)
    cv, _ = create_values()

    nd = ndofs(dh)

    # Storage for results at steps 0..numSteps.
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)

    Fz = zeros(Float64, numSteps + 1)

    time_curve = zeros(Float64, numSteps + 1)
    disp_curve = zeros(Float64, numSteps + 1)

    # Newton vectors: un converged solution, Δu increment within the step, ΔΔu Newton correction.
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    K = allocate_matrix(dh)
    g = zeros(nd)

    NEWTON_TOL = 1.0e-8
    NEWTON_MAXITER = 100

    apply!(un, dbcs)
    u .= un

    x_dofs, y_dofs, z_dofs = get_top_dofs(dh, grid)

    # Load stepping: the load factor goes from 0 to 1 in numSteps increments.
    for step in 0:numSteps

        i = step + 1

        time = step / numSteps

        uz_prescribed = time * displacement_prescribed

        time_curve[i] = time
        disp_curve[i] = uz_prescribed

        println("\n=== Step $step, time = $time, uz = $uz_prescribed ===")

        # The BC "time" argument is the prescribed displacement, not the load factor.
        Ferrite.update!(dbcs, uz_prescribed)

        fill!(Δu, 0.0)
        newton_itr = 0

        # Newton iterations: stop when the residual norm on the free dofs is below NEWTON_TOL.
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

            # Solve K ΔΔu = g with a sparse direct solver and update Δu.
            ΔΔu .= K \ g
            apply_zero!(ΔΔu, dbcs)

            Δu .-= ΔΔu
            newton_itr += 1
        end

        un .= u

        # Reaction force in z: sum of the internal forces on the top-face z dofs.
        assemble_global!(K, g, dh, cv, mp, u)
        Fz[i] = sum(g[z_dofs])

        println("  Fz = $(Fz[i])")

        # Nodal displacement vectors and their magnitudes for plotting.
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

UT, UT_mag, ut_mag_max, _, _, _ = solve(E_youngs, ν, grid, displacement_prescribed, numSteps)

# --- Post-processing ---
# Deformed coordinates at the last step (scale = 1, true scale) and axis limits that
# contain both the undeformed and deformed shapes.
numInc = length(UT)
scale = 1.0

V0 = [Point{3, Float64}(v[1], v[2], v[3]) for v in V]
V_def = V0 .+ scale .* UT[end]
u_mag = UT_mag[end]

allp = vcat(V0, V_def)
min_p = minp(allp)
max_p = maxp(allp)

# --- Figure ---
fig = Figure(size=(1000, 1000), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=450, height=700,
               viewmode=:fitzoom, protrusions=(70, 30, 25, 0),
              xlabel=L"x\ [\mathrm{mm}]", ylabel=L"y\ [\mathrm{mm}]", zlabel=L"z\ [\mathrm{mm}]",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

# Deformed boundary surface coloured by displacement magnitude (rasterised).
hp = meshplot!(ax, Fb, V_def;
               color = u_mag, colormap = :balance,
               colorrange = (0, maximum(ut_mag_max)),
               strokecolor = :black, strokewidth = 0.0,
               transparency = false, rasterize = 4)

# Undeformed mesh edges: one line segment per edge of each quad face (mod1 closes the loop).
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

# A caption label "(b) Deformed state" below the plot can be added here if needed.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as SVG, PDF and high-resolution PNG, creating the folders if needed.
Fig_case = "Figure_2b"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

fig
