# Figure 4b: deformed configuration of an incompressible Neo-Hookean cube in uniaxial tension.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry/mesh: unit cube [0, 1]^3 meshed with 4 x 4 x 4 hexahedra.
# Material: fully incompressible Neo-Hookean, mu = 1.0, mixed u-p (Taylor-Hood: quadratic u, linear p).
# Loading: symmetry conditions on the left (u_x = 0), front (u_y = 0) and bottom (u_z = 0) faces;
#   the right face is pulled in x up to a stretch lambda = 2.0 in 30 steps.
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

# --- FE setup ---
# Taylor-Hood pair: quadratic vector interpolation for u, linear scalar interpolation for p.
function create_interpolations()
    interpolation_u = Lagrange{RefHexahedron, 2}()^3
    interpolation_p = Lagrange{RefHexahedron, 1}()
    return interpolation_u, interpolation_p
end

# Cell values for both fields on a 3 x 3 x 3 Gauss rule (27 points per element).
function create_values()
    interpolation_u, interpolation_p = create_interpolations()
    qr = QuadratureRule{RefHexahedron}(3)
    cellvalues = MultiFieldCellValues(qr, (u = interpolation_u, p = interpolation_p))
    return cellvalues
end

# DofHandler with a displacement field :u and a pressure field :p.
function create_dofhandler(grid)
    interpolation_u, interpolation_p = create_interpolations()
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, interpolation_u)
    Ferrite.add!(dh, :p, interpolation_p)
    Ferrite.close!(dh)
    return dh
end

# --- Boundary conditions ---
# Symmetry on the left/front/bottom faces; the right face gets u_x = t, where the "time" t
# passed to update! is the prescribed displacement.
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "left"),   (x, t) -> [0.0], [1]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "front"),  (x, t) -> [0.0], [2]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "right"),  (x, t) -> [t],   [1]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end

# --- Material model ---
# Incompressible Neo-Hookean energy with a Lagrange-multiplier pressure:
#   Psi(F, p) = mu/2 (I1 - 3) + p (J - 1),  I1 = tr(C), C = F^T F, J = det F.
# With this form the stress-free reference state has p = -mu.
struct NeoHooke
    μ::Float64
end

# Strain energy density Psi(F, p) for the parameters in mp.
function Ψ(F, p, mp::NeoHooke)
    μ  = mp.μ
    I1 = tr(tdot(F))
    J  = det(F)
    return μ / 2 * (I1 - 3) + p * (J - 1)
end

# Derivatives of Psi by automatic differentiation (Tensors.jl). Returns
#   dPsi/dF = P (first Piola-Kirchhoff stress), d2Psi/dF2 (tangent), dPsi/dp = J - 1,
#   d2Psi/dp2 (= 0 here) and d2Psi/dFdp = J F^-T (u-p coupling).
function constitutive_driver(F, p, mp::NeoHooke)
    ∂²Ψ∂F², ∂Ψ∂F = Tensors.hessian(y -> Ψ(y, p, mp), F, :all)
    ∂²Ψ∂p², ∂Ψ∂p = Tensors.hessian(y -> Ψ(F, y, mp), p, :all)
    ∂²Ψ∂F∂p      = Tensors.gradient(q -> Tensors.gradient(y -> Ψ(y, q, mp), F), p)
    return ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂p, ∂²Ψ∂p², ∂²Ψ∂F∂p
end

# --- Assembly ---
# Element residual fe = [f_u; f_p] and tangent ke = [K_uu K_up; K_pu K_pp] for one cell.
# we holds the element unknowns (u and p); dofrange_u/dofrange_p select each field within it.
function assemble_element!(ke, fe, cell, cellvalues::MultiFieldCellValues, mp, we, dofrange_u, dofrange_p)
    reinit!(cellvalues, cell)
    fill!(ke, 0.0)
    fill!(fe, 0.0)

    cv_u = cellvalues.u
    cv_p = cellvalues.p
    ue = we[dofrange_u]
    pe = we[dofrange_p]

    for qp in 1:getnquadpoints(cellvalues)
        dΩ = getdetJdV(cellvalues, qp)
        ∇u = function_gradient(cv_u, qp, ue)
        p  = function_value(cv_p, qp, pe)
        F  = one(∇u) + ∇u

        ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂p, ∂²Ψ∂p², ∂²Ψ∂F∂p = constitutive_driver(F, p, mp)

        # Displacement rows: f_u = P : grad(du), then K_uu and K_up.
        for (iᵤ, Iᵤ) in pairs(dofrange_u)
            ∇δui = shape_gradient(cv_u, qp, iᵤ)
            fe[Iᵤ] += (∇δui ⊡ ∂Ψ∂F) * dΩ
            for (jᵤ, Jᵤ) in pairs(dofrange_u)
                ∇δuj = shape_gradient(cv_u, qp, jᵤ)
                ke[Iᵤ, Jᵤ] += ((∇δui ⊡ ∂²Ψ∂F²) ⊡ ∇δuj) * dΩ
            end
            for (jₚ, Jₚ) in pairs(dofrange_p)
                δpj = shape_value(cv_p, qp, jₚ)
                ke[Iᵤ, Jₚ] += (∂²Ψ∂F∂p ⊡ ∇δui) * δpj * dΩ
            end
        end

        # Pressure rows: f_p = dp (J - 1), then K_pu and K_pp (K_pp is zero for this model).
        for (iₚ, Iₚ) in pairs(dofrange_p)
            δpi = shape_value(cv_p, qp, iₚ)
            fe[Iₚ] += δpi * ∂Ψ∂p * dΩ
            for (jᵤ, Jᵤ) in pairs(dofrange_u)
                ∇δuj = shape_gradient(cv_u, qp, jᵤ)
                ke[Iₚ, Jᵤ] += (∂²Ψ∂F∂p ⊡ ∇δuj) * δpi * dΩ
            end
            for (jₚ, Jₚ) in pairs(dofrange_p)
                δpj = shape_value(cv_p, qp, jₚ)
                ke[Iₚ, Jₚ] += δpi * ∂²Ψ∂p² * δpj * dΩ
            end
        end
    end
    return
end

# Assemble the global tangent K and residual f for the current solution w; returns (K, f).
function assemble_global!(K, f, cellvalues::MultiFieldCellValues, dh, mp, w)
    n  = ndofs_per_cell(dh)
    ke = zeros(n, n)
    fe = zeros(n)

    dofrange_u = dof_range(dh, :u)
    dofrange_p = dof_range(dh, :p)

    assembler = start_assemble(K, f)
    for cell in CellIterator(dh)
        dofs = celldofs(cell)
        assemble_element!(ke, fe, cell, cellvalues, mp, w[dofs], dofrange_u, dofrange_p)
        assemble!(assembler, dofs, ke, fe)
    end
    return K, f
end

# --- Solver ---
# Incremental Newton-Raphson: stretch the cube from 1 to λ_max in numSteps steps.
# Returns per-step nodal displacements (points and magnitudes), the max magnitude per step,
# the full solution vectors, the DofHandler, the stretch history and the nominal stress P11.
function solve(μ, grid, λ_max, numSteps, L, A0)

    mp   = NeoHooke(μ)
    dh   = create_dofhandler(grid)
    dbcs = create_bc(dh)
    cv   = create_values()

    nd = ndofs(dh)

    UT         = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag     = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)
    U_steps    = Vector{Vector{Float64}}(undef, numSteps + 1)
    stretch    = zeros(Float64, numSteps + 1)
    P11        = zeros(Float64, numSteps + 1)

    # Find the u_x dofs on the right face: a throwaway constraint writes 1.0 into them,
    # and their residual entries summed give the reaction force.
    ch_right = Ferrite.ConstraintHandler(dh)
    add!(ch_right, Dirichlet(:u, getfacetset(dh.grid, "right"), (x, t) -> [1.0], [1]))
    Ferrite.close!(ch_right)
    marker = zeros(nd)
    apply!(marker, ch_right)
    right_dofs = findall(!iszero, marker)

    un  = zeros(nd)
    u   = zeros(nd)
    Δu  = zeros(nd)
    ΔΔu = zeros(nd)

    K = allocate_matrix(dh)
    g = zeros(nd)

    NEWTON_TOL     = 1.0e-8
    NEWTON_MAXITER = 100

    apply!(un, dbcs)
    u .= un

    # Load stepping; step 0 is the undeformed state.
    for step in 0:numSteps

        i = step + 1

        time = step / numSteps

        # Stretch of this step, converted to the right-face displacement u_x = (λ - 1) L.
        λ = 1.0 + time * (λ_max - 1.0)
        ux_prescribed = (λ - 1.0) * L

        println("\n=== Step $step, stretch λ = $λ, ux = $ux_prescribed ===")

        Ferrite.update!(dbcs, ux_prescribed)

        fill!(Δu, 0.0)
        newton_itr = 0

        # Newton iterations; convergence is checked on the free-dof residual only.
        while true
            u .= un .+ Δu
            apply!(u, dbcs)

            assemble_global!(K, g, cv, dh, mp, u)

            normg = norm(g[Ferrite.free_dofs(dbcs)])
            println("  iteration $newton_itr   |g| = $normg")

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

        # Post-processing of the converged step.
        U_steps[i] = copy(u)

        # Nominal stress P11 = reaction force on the right face / reference area A0.
        stretch[i] = λ
        P11[i]     = sum(g[right_dofs]) / A0

        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))

        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)

        disp_points = [Point{3, Float64}([ux[j], uy[j], uz[j]]) for j in eachindex(ux)]

        UT[i]         = disp_points
        UT_mag[i]     = norm.(disp_points)
        ut_mag_max[i] = maximum(UT_mag[i])
    end

    return UT, UT_mag, ut_mag_max, U_steps, dh, stretch, P11
end

# --- Parameters and run ---
# Unit cube, 4 x 4 x 4 elements, mu = 1.0, stretched to λ = 2 in 30 steps.
# FerriteToComodo gives the mesh in Comodo form (V = nodes, Fb = boundary faces) for plotting.
L, W, H = 1.0, 1.0, 1.0
A0 = W * H
nx, ny, nz = 4, 4, 4
grid = create_grid(L, W, H, nx, ny, nz)
E, V, F, Fb, CFb_type = FerriteToComodo(grid)
λ_max = 2.0
μ = 1.0
numSteps = 30
UT, UT_mag, ut_mag_max, U_steps, dh, stretch, P11 = solve(μ, grid, λ_max, numSteps, L, A0)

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
# Deformed boundary surface coloured by displacement magnitude.
fig = Figure(size=(1000, 1000), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=450, height=700,
               viewmode=:fitzoom, protrusions=(70, 30, 25, 0),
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
Fig_case = "Figure_4b"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

fig
