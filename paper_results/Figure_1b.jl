# Figure 1b: curve fitting of hyperelastic models to Treloar's (1944) equibiaxial tension data.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# - Data: Treloar (1944) equibiaxial test, stretch λ and nominal (first Piola-Kirchhoff) stress P.
# - Models: neo-Hookean, Mooney-Rivlin, Yeoh and three-term Ogden, all incompressible.
#   Constants are fitted with solver_constants_hyper.
# - Output: fitted P-ε curves against the experimental points, saved as SVG, PDF and PNG
#   in assets/paper_figures/.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.HyperData
CairoMakie.activate!()

# --- Experimental data ---
# Read the equibiaxial data and convert stretch to engineering strain, ε = λ - 1.
λ_exp, P_exp = read_data!(Treloar_1944, equibiaxial)
inputDataType = "lambda"
data_type = "biaxial"
Sexp = P_exp
strainExp = λ_exp .- 1

# --- Models and evaluation points ---
# Models to fit, and 100 strain points over the data range for smooth fitted curves.
modelType = ["neo-hookean", "mooney-rivlin", "yeoh", "ogden"]
ϵ = collect(LinRange(strainExp[1], strainExp[end], 100))
λ = @. ϵ + 1

# --- Fit each model and evaluate its nominal stress ---
# Incompressible equibiaxial tension: λ1 = λ2 = λ, λ3 = λ^-2.
# solver_constants_hyper names this load case "biaxial".
P_models = Vector{Vector{Float64}}(undef, length(modelType))
params = Vector{Any}(undef, length(modelType))

for i in eachindex(modelType)
    modelType_case = modelType[i]
    mat_cons_solver = solver_constants_hyper(data_type, modelType_case, strainExp, Sexp)
    params[i] = mat_cons_solver

    if modelType_case == "neo-hookean"
        C1 = mat_cons_solver[1]
        # P = 2 C1 (λ - λ^-5)
        P_model = @. 2 * C1 * (λ - λ^-5)
    elseif modelType_case == "mooney-rivlin"
        C1, C2 = mat_cons_solver[1], mat_cons_solver[2]
        # P = 2 (C1 (λ - λ^-5) + C2 (λ^3 - λ^-3))
        P_model = @. 2 * (C1 * (λ - 1 / λ^5) + C2 * (λ^3 - 1 / λ^3))
    elseif modelType_case == "yeoh"
        C1, C2, C3 = mat_cons_solver[1], mat_cons_solver[2], mat_cons_solver[3]
        # I1 = 2 λ^2 + λ^-4
        I1 = @. 2 * λ^2 + λ^-4
        # P = 2 (λ - λ^-5) (C1 + 2 C2 (I1 - 3) + 3 C3 (I1 - 3)^2)
        P_model = @. 2 * (λ - λ^-5) * (C1 + 2 * C2 * (I1 - 3) + 3 * C3 * (I1 - 3)^2)
    elseif modelType_case == "ogden"
        μ1, α1, μ2, α2, μ3, α3 = mat_cons_solver
        # P = sum_k (2 μk / αk) (λ^(αk - 1) - λ^(-2 αk - 1)), k = 1..3
        P_model = @. (2 * μ1 / α1) * (λ^(α1 - 1) - λ^(-2 * α1 - 1)) +
            (2 * μ2 / α2) * (λ^(α2 - 1) - λ^(-2 * α2 - 1)) +
            (2 * μ3 / α3) * (λ^(α3 - 1) - λ^(-2 * α3 - 1))
    else
        error("the model type $modelType_case is incorrect")
    end

    P_models[i] = P_model
end

# --- Plot style ---
set_theme!(theme_latexfonts())

model_labels = ["neo-Hookean", "Mooney–Rivlin", "Yeoh", "Ogden"]
model_colors = [:darkorange, :royalblue, :cyan, :black]
model_styles = [:dot, :dashdot, :solid, :dash]
model_widths = [4.0, 4.0, 2.5, 4.0]

c_exp = :red
c_exp_edge = :darkred

# --- Figure ---
fig = Figure(size=(900, 750), fontsize=22, backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=650, height=520,
          xlabel=L"\varepsilon", ylabel=L"P\ [\mathrm{MPa}]",
          xlabelsize=26, ylabelsize=26, xticklabelsize=20, yticklabelsize=20)

# Fitted model curves.
for i in eachindex(modelType)
    lines!(ax, ϵ, P_models[i], color=model_colors[i], linestyle=model_styles[i],
        linewidth=model_widths[i], label=model_labels[i])
end

# Experimental points: red markers, plus a small offset white dot as a highlight for a shaded look.
scatter!(ax, strainExp, Sexp, color=c_exp, strokecolor=c_exp_edge, strokewidth=0.8,
    markersize=13, label="Experiment")
scatter!(ax, strainExp, Sexp, color=(:white, 0.8), strokewidth=0, markersize=4,
    marker_offset=Vec2f(-2.5, 2.5))

# Legend in the top-left corner, with longer line samples and a black frame on white.
axislegend(ax, position=:lt, labelsize=18, rowgap=2,
           patchsize=(55, 20),
           patchlabelgap=8,
           framevisible=true, framecolor=:black, framewidth=1.0,
           backgroundcolor=:white,
           padding=(8, 8, 6, 6),
           margin=(8, 8, 8, 8))

# A caption label "(b) Equibiaxial test" below the axis can be added here if needed.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as SVG, PDF and high-resolution PNG, creating the folders if needed.
Fig_case = "Figure_1b"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
