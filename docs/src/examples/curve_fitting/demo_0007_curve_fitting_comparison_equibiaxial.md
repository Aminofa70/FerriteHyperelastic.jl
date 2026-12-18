# Comparison of Hyperelastic Fits: Equibiaxial Tension

This example fits four incompressible hyperelastic models (neo-Hookean, Mooney-Rivlin,
Yeoh and three-term Ogden) to Treloar's (1944) equibiaxial tension data for natural
rubber and overlays all fitted curves on one plot. In equibiaxial tension the principal
stretches are ``\lambda_1 = \lambda_2 = \lambda`` and, by incompressibility,
``\lambda_3 = \lambda^{-2}``. The nominal stress in each loaded direction is

```math
P = 2\left(\lambda - \lambda^{-5}\right)
    \left(\frac{\partial W}{\partial I_1} + \lambda^2 \frac{\partial W}{\partial I_2}\right)
```

for invariant-based models. In the fitting routine this loading mode is selected with
`data_type = "biaxial"`.

Each block below repeats the same workflow: read the data, convert stretch to
engineering strain ``\varepsilon = \lambda - 1``, fit the constants with
`solver_constants_hyper`, evaluate the model on a fine strain grid, and add the curve to
the common axis. (The variables `λ2` and `λ3` computed in the invariant-based blocks use
the uniaxial relation ``\lambda^{-1/2}`` but are not used in the stress formulas.)

## Neo-Hookean model

```math
W = C_1 (I_1 - 3), \qquad P = 2 C_1 \left(\lambda - \lambda^{-5}\right)
```

````julia
using FerriteHyperelastic
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.HyperData

GLMakie.activate!()
λ_exp, P_exp = read_data!(Treloar_1944, equibiaxial)
inputDataType = "lambda"
data_type = "biaxial"
modelType = "neo-hookean"
Sexp = P_exp
strainExp = λ_exp .- 1
mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
C1 = mat_cons_solver[1]
ϵ = collect(LinRange(strainExp[1], strainExp[end], 100))
λ1 = @. ϵ + 1
λ = λ1
λ2 = @. 1 / sqrt(λ)
λ3 = λ2
P_model = @. 2 * C1 * (λ - λ^-5)
````

The figure is created here; the experimental points and the neo-Hookean curve are drawn
first, and the following sections add their curves to the same axis `ax`.

````julia
GLMakie.closeall()
fig = Figure(size = (800, 600), fontsize = 26)
ax = Axis(fig[1, 1], xlabel = L"\mathscr{ε}", ylabel = L"P", xgridvisible = false, ygridvisible = false)
scatter!(ax, strainExp, P_exp, marker = :diamond, color = :red, label = "Equibiaxial experiment", markersize = 16)
lines!(ax, ϵ, P_model, color = :black, label = "Fit, neo-Hookean", linewidth = 3)
````

## Mooney-Rivlin model

```math
W = C_1 (I_1 - 3) + C_2 (I_2 - 3), \qquad
P = 2\left[C_1\left(\lambda - \lambda^{-5}\right) + C_2\left(\lambda^3 - \lambda^{-3}\right)\right]
```

````julia
λ_exp, P_exp = read_data!(Treloar_1944, equibiaxial)

inputDataType = "lambda"
data_type = "biaxial"
modelType = "mooney-rivlin"    # Changed to mooney-rivlin

Sexp = P_exp
strainExp = λ_exp .- 1

mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
C1, C2 = mat_cons_solver[1], mat_cons_solver[2]

ϵ = collect(LinRange(strainExp[1], strainExp[end], 100))

λ1 = @. ϵ + 1
λ = λ1
λ2 = @. 1 / sqrt(λ)
λ3 = λ2
P_model = @. 2 * (C1 * (λ - 1 / λ^5) + C2 * (λ^3 - 1 / λ^3))
lines!(ax, ϵ, P_model, color = :blue, label = "Fit, Mooney-Rivlin", linestyle = :dashdotdot, linewidth = 3)
````

## Yeoh model

With ``I_1 = 2\lambda^2 + \lambda^{-4}`` in equibiaxial tension:

```math
W = \sum_{i=1}^{3} C_i (I_1 - 3)^i, \qquad
P = 2\left(\lambda - \lambda^{-5}\right)\left[C_1 + 2C_2(I_1 - 3) + 3C_3(I_1 - 3)^2\right]
```

````julia
λ_exp, P_exp = read_data!(Treloar_1944, equibiaxial)

inputDataType = "lambda"
data_type = "biaxial"
modelType = "yeoh"    # Changed to yeoh

Sexp = P_exp
strainExp = λ_exp .- 1

mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
C1, C2, C3 = mat_cons_solver[1], mat_cons_solver[2], mat_cons_solver[3]

ϵ = collect(LinRange(strainExp[1], strainExp[end], 100))

λ1 = @. ϵ + 1
λ = λ1
λ2 = @. 1 / sqrt(λ)
λ3 = λ2

I1 = @. 2 * λ^2 + λ^-4          # First invariant
P_model = @. 2 * (λ - λ^-5) * (C1 + 2 * C2 * (I1 - 3) + 3 * C3 * (I1 - 3)^2)

lines!(ax, ϵ, P_model, color = :green, label = "Fit, Yeoh", linestyle = :dot, linewidth = 3)
````

## Three-term Ogden model

The fitted parameters are returned as ``[\mu_1, \alpha_1, \mu_2, \alpha_2, \mu_3, \alpha_3]``.
With ``\lambda_3 = \lambda^{-2}`` the equibiaxial nominal stress is

```math
P = \sum_{p=1}^{3} \frac{2\mu_p}{\alpha_p}\left(\lambda^{\alpha_p - 1} - \lambda^{-2\alpha_p - 1}\right)
```

````julia
λ_exp, P_exp = read_data!(Treloar_1944, equibiaxial)

inputDataType = "lambda"
data_type = "biaxial"
modelType = "ogden"   # <-- switched to Ogden

Sexp = P_exp
strainExp = λ_exp .- 1

mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
μ1, α1, μ2, α2, μ3, α3 = mat_cons_solver

ϵ = collect(LinRange(strainExp[1], strainExp[end], 200))

λ = @. ϵ + 1

P_model = @. (2 * μ1 / α1) * (λ^(α1 - 1) - λ^(-2 * α1 - 1)) +
    (2 * μ2 / α2) * (λ^(α2 - 1) - λ^(-2 * α2 - 1)) +
    (2 * μ3 / α3) * (λ^(α3 - 1) - λ^(-2 * α3 - 1))
````

## Finalize the comparison plot

The Ogden curve and the legend are added and the figure is displayed. Uncomment the
last line to save the plot as a PNG file.

````julia
lines!(ax, ϵ, P_model, color = :purple, label = "Fit, Ogden (3-term)")
axislegend(ax, position = :lt, backgroundcolor = (:white, 0.7), framecolor = :gray, linewidth = 3)

display(fig)
#save("equibiaxial.png", fig) ## for save the plot
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

