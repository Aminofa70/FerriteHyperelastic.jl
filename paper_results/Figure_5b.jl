# Figure 5b: nominal stress versus stretch for a fiber-reinforced (HGO) cube in pure shear,
# with the fibers along x or along y, compared with Abaqus and with an analytical solution.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry/mesh: unit cube [0, 1]^3 (mm) meshed with 4 x 4 x 4 linear hexahedra.
# Material: nearly incompressible Holzapfel-Gasser-Ogden model with one fiber family:
#   mu = 3 kPa, nu = 0.49, k1 = 2.3632 kPa, k2 = 0.8393, kappa = 0 (units MPa, mm).
# Loading: pure shear. u_x = 0 on the left face, u_y = 0 on the front and back faces, u_z = 0 on
#   the bottom face; the right face is pulled in x up to a stretch lambda = 2.0 in 40 steps.
# Solver: incremental Newton-Raphson with an automatic-differentiation tangent.
# Output: P11 versus lambda for both fiber directions (lines) against Abaqus values (diamonds),
#   with the RMSE against Abaqus in the legend; the RMSE against the homogeneous analytical solution
#   is printed. Saved as SVG, PDF and PNG under assets/paper_figures/.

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

# --- Reference data ---
# Abaqus results: right-face displacement [mm] and reaction force [N] for each fiber direction.
abq_disp = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]

abq_force_x = [0.0, 0.00211274, 0.00459012, 0.00818747, 0.0143489, 0.0254856,
               0.0442039, 0.0716912, 0.10774, 0.151983, 0.204447]

abq_force_y = [0.0, 0.00102711, 0.00183156, 0.00249116, 0.00305313, 0.00354724,
               0.00399286, 0.00440299, 0.00478652, 0.00514972, 0.00549705]

# Convert to stretch λ = 1 + u / L and nominal stress P11 = force / A0.
A0 = W * H
abq_λ   = 1.0 .+ abq_disp ./ L
abq_P_x = abq_force_x ./ A0
abq_P_y = abq_force_y ./ A0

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
# Units: MPa and mm. The fiber direction a0 is set per case below.
μ  = 3.0e-3
ν  = 0.49
k1 = 2.3632e-3
k2 = 0.8393
κ  = 0.0

# C10 = mu/2; bulk modulus K = 2 mu (1 + nu) / (3 (1 - 2 nu)); D = 2/K.
C10   = μ / 2
Kbulk = 2μ * (1 + ν) / (3 * (1 - 2ν))
Dpar  = 2 / Kbulk

λ_max = 2.0
numSteps = 40

# --- Solver ---
# Incremental Newton-Raphson from λ = 1 to λ_max in numSteps steps (uses the globals L and A0).
# The convergence test is relative: |g_free| < tol * max(1, max |g|), where max |g| includes reactions.
# Returns the stretch history and the nominal stress P11 = reaction / A0 (index 1 is λ = 1, P11 = 0).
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
    end
    return λ_curve, P_curve
end

# --- Analytical solution ---
# Homogeneous pure shear of the same model: F = diag(λ, 1, λ3), where λ3 is chosen so that
# P33 = 0 (traction-free top face).
F_pure_shear(λ, λ₃) = Tensor{2, 3}((i, j) -> i == j ? (i == 1 ? one(λ₃) * λ : i == 2 ? one(λ₃) : λ₃) : zero(λ₃))

# First Piola-Kirchhoff stress P = dPsi/dF of the pure-shear deformation gradient.
P_tensor(λ, λ₃, mp) = Tensors.gradient(y -> Ψ(y, mp), F_pure_shear(λ, λ₃))

# For each λ, solve P33(λ, λ3) = 0 for λ3 by Newton's method (ForwardDiff derivative, warm-started
# from the previous λ) and return P11 at the solution.
function analytical_pure_shear(λ_values, mp; tol = 1.0e-13, maxit = 50)
    P11 = zeros(length(λ_values))
    λ₃ = 1.0
    for (k, λ) in enumerate(λ_values)
        r(x) = P_tensor(λ, x, mp)[3, 3]
        for _ in 1:maxit
            res = r(λ₃)
            abs(res) < tol && break
            λ₃ -= res / ForwardDiff.derivative(r, λ₃)
        end
        P11[k] = P_tensor(λ, λ₃, mp)[1, 1]
    end
    return P11
end

# --- Run and compare ---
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

# Two cases: fibers along x (aligned with the load) and along y (the constrained direction).
cases = [
    (label = L"\mathrm{Fiber\ along\ }x", a0 = Ferrite.Vec{3}((1.0, 0.0, 0.0)), abq_P = abq_P_x),
    (label = L"\mathrm{Fiber\ along\ }y", a0 = Ferrite.Vec{3}((0.0, 1.0, 0.0)), abq_P = abq_P_y),
]

λ_an = collect(range(1.0, λ_max, length = 200))

# For each case: FE solve, analytical curve, RMSE against Abaqus (FE interpolated at the Abaqus
# stretches) and RMSE against the analytical solution at the FE stretches. Only the Abaqus RMSE
# is stored for the legend.
results = []
for c in cases
    mp = HGO(C10, Dpar, k1, k2, κ, c.a0)
    λ_fe, P_fe = solve_fe(grid, mp, λ_max, numSteps)
    P_an = analytical_pure_shear(λ_an, mp)
    err_abq = rmse(interp_linear(abq_λ, λ_fe, P_fe), c.abq_P)
    err_an  = rmse(P_fe, analytical_pure_shear(λ_fe, mp))
    @printf("%s : RMSE (Ferrite vs Abaqus) = %.4e MPa, RMSE (Ferrite vs analytical) = %.4e MPa\n",
            c.a0 == Ferrite.Vec{3}((1.0, 0.0, 0.0)) ? "fiber x" : "fiber y", err_abq, err_an)
    push!(results, (case = c, λ_fe = λ_fe, P_fe = P_fe, P_an = P_an, rmse = err_abq))
end

# --- Plotting ---
# P11 versus stretch: FE results as lines, Abaqus values as diamonds, one colour per fiber direction.
# The analytical curve P_an is computed above but not plotted.
colors      = [RGB(0.0, 0.55, 0.45), RGB(0.95, 0.55, 0.1)]
edge_colors = [colorant"darkslategray", colorant"darkorange3"]

fig = Figure(size=(900, 750), fontsize=22, backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=650, height=480,
          xlabel=L"\lambda", ylabel=L"P_{11}\ [\mathrm{MPa}]",
          xlabelsize=24, ylabelsize=24, xticklabelsize=20, yticklabelsize=20)

for (r, col, edge) in zip(results, colors, edge_colors)
    lines!(ax, r.λ_fe, r.P_fe, color=col, linewidth=3)
    scatter!(ax, abq_λ, r.case.abq_P, marker=:diamond, color=col, strokecolor=edge,
             strokewidth=1.0, markersize=15)
end

# Legend labels: fiber direction and RMSE against Abaqus. The '$' delimiters are stripped from
# the LaTeX case label so it can be extended with the RMSE text.
case_labels = [begin
        lab = strip(String(r.case.label), '$')
        rm = @sprintf("%.2e", r.rmse)
        L"%$(lab),\ \mathrm{RMSE} = %$(rm)"
    end for r in results]

# One framed legend at the top left: colour patches for the cases, then grey/black entries
# for the data sources (Abaqus markers, FerriteHyperelastic lines).
axislegend(ax,
    [[PolyElement(color=col) for col in colors[1:length(results)]]...,
     MarkerElement(marker=:diamond, color=:gray60, strokecolor=:black, strokewidth=1.0, markersize=15),
     LineElement(color=:black, linewidth=3)],
    [case_labels..., L"\mathrm{Abaqus}", L"\mathrm{FerriteHyperelastic}"],
    position=:lt, labelsize=18, rowgap=2,
    framevisible=true, framecolor=:black, framewidth=1.0,
    backgroundcolor=:white,
    padding=(8, 8, 6, 6),
    margin=(8, 8, 8, 8))

# --- Save ---
# Write the figure as SVG, PDF and PNG (4x resolution) under assets/paper_figures/.
Fig_case = "Figure_5b"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
