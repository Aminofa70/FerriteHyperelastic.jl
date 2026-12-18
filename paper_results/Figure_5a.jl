# Figure 5a: nominal stress versus stretch for an incompressible Neo-Hookean cube in uniaxial tension,
# compared with Abaqus.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry/mesh: unit cube [0, 1]^3 (mm) meshed with 4 x 4 x 4 hexahedra.
# Material: fully incompressible Neo-Hookean, mixed u-p (Taylor-Hood: quadratic u, linear p),
#   run for two shear moduli, mu = 1 MPa and mu = 3 MPa.
# Loading: symmetry conditions on the left (u_x = 0), front (u_y = 0) and bottom (u_z = 0) faces;
#   the right face is pulled in x up to a stretch lambda = 2.0 in 20 steps.
# Solver: incremental Newton-Raphson with an automatic-differentiation tangent.
# Output: P11 versus lambda for both moduli (lines) against Abaqus reference values (diamonds),
#   with the RMSE of each case in the legend; saved as SVG, PDF and PNG under assets/paper_figures/.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.LinearAlgebra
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

# --- Reference data ---
# Abaqus results: nominal stress normalized by the shear modulus, P/mu, at stretches 1.0:0.05:2.0.
λ_abq = collect(1.0:0.05:2.0)
P_over_μ_abq = [0.0, 0.142970522, 0.273553701, 0.39385632, 0.505555547,
                0.609999994, 0.708284019, 0.801303152, 0.889795916, 0.974375741,
                1.055555554, 1.133766908, 1.209374999, 1.282690541, 1.353979238,
                1.423469387, 1.491358024, 1.557815924, 1.62299169, 1.687015121,
                1.75]

# --- Parameters ---
# Unit cube, 4 x 4 x 4 elements, stretched to λ = 2 in 20 steps, for two shear moduli (MPa).
L, W, H = 1.0, 1.0, 1.0
A0 = W * H
nx, ny, nz = 4, 4, 4
grid = create_grid(L, W, H, nx, ny, nz)
λ_max = 2.0
numSteps = 20
μ_cases = [1.0, 3.0]

# Piecewise-linear interpolation of (x, y) at the query points xq (x sorted ascending);
# queries outside [x[1], x[end]] are extrapolated from the end segments.
function interp_linear(xq, x, y)
    return [begin
        k = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
        y[k] + (y[k+1] - y[k]) * (xi - x[k]) / (x[k+1] - x[k])
    end for xi in xq]
end
# Root-mean-square error between two equal-length vectors.
rmse(a, b) = sqrt(sum(abs2, a .- b) / length(a))

# --- Run and compare ---
# Solve for each mu, scale the Abaqus data by mu, and compute the RMSE of the FE curve
# interpolated at the Abaqus stretches.
results = []
for μ in μ_cases
    _, _, _, _, _, stretch, P11 = solve(μ, grid, λ_max, numSteps, L, A0)
    P_abq = μ .* P_over_μ_abq
    err = rmse(interp_linear(λ_abq, stretch, P11), P_abq)
    @printf("μ = %g : RMSE = %.4e\n", μ, err)
    push!(results, (μ = μ, stretch = stretch, P11 = P11, P_abq = P_abq, rmse = err))
end

# --- Plotting ---
# P11 versus stretch: FE results as lines, Abaqus values as diamonds, one colour per mu.
colors      = [RGB(0.0, 0.55, 0.45), RGB(0.95, 0.55, 0.1)]
edge_colors = [colorant"darkslategray", colorant"darkorange3"]
fmt(x) = @sprintf("%g", x)

# Diamond markers for the Abaqus data, and the matching legend entry.
function abq_markers!(ax, x, y, col, edge)
    scatter!(ax, x, y, marker=:diamond, color=col, strokecolor=edge, strokewidth=1.0, markersize=15)
end
abq_element(col, edge) =
    MarkerElement(marker=:diamond, color=col, strokecolor=edge, strokewidth=1.0, markersize=15)

fig = Figure(size=(900, 750), fontsize=22, backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=650, height=480,
          xlabel=L"\lambda", ylabel=L"P_{11}\ [\mathrm{MPa}]",
          xlabelsize=24, ylabelsize=24, xticklabelsize=20, yticklabelsize=20)

for (r, col, edge) in zip(results, colors, edge_colors)
    lines!(ax, r.stretch, r.P11, color=col, linewidth=3)
    abq_markers!(ax, λ_abq, r.P_abq, col, edge)
end

# Legend labels: shear modulus and RMSE of each case.
rmse_str = [@sprintf("%.2e", r.rmse) for r in results]
case_labels = [L"\mu = %$(fmt(r.μ))\ \mathrm{MPa},\ \mathrm{RMSE} = %$(rm)"
               for (r, rm) in zip(results, rmse_str)]

# One framed legend at the top left: colour patches for the cases, then grey/black entries
# for the data sources (Abaqus markers, FerriteHyperelastic lines).
axislegend(ax,
    [[PolyElement(color=col) for col in colors[1:length(results)]]...,
     abq_element(:gray60, :black),
     LineElement(color=:black, linewidth=3)],
    [case_labels..., L"\mathrm{Abaqus}", L"\mathrm{FerriteHyperelastic}"],
    position=:lt, labelsize=18, rowgap=2,
    framevisible=true, framecolor=:black, framewidth=1.0,
    backgroundcolor=:white,
    padding=(8, 8, 6, 6),
    margin=(8, 8, 8, 8))

# --- Save ---
# Write the figure as SVG, PDF and PNG (4x resolution) under assets/paper_figures/.
Fig_case = "Figure_5a"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

fig
