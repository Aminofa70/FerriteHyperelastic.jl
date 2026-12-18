# Comparison of Hyperelastic Fits: Pure Shear

This example fits incompressible hyperelastic models to Treloar's (1944) pure shear
(planar tension) data for natural rubber and overlays the fitted curves. In pure shear
the specimen is stretched in one direction while the width is held fixed, so
``\lambda_1 = \lambda``, ``\lambda_2 = 1`` and ``\lambda_3 = \lambda^{-1}``. For
invariant-based models ``I_1 = I_2 = \lambda^2 + 1 + \lambda^{-2}`` and the nominal stress is

```math
P = 2\left(\lambda - \lambda^{-3}\right)
    \left(\frac{\partial W}{\partial I_1} + \frac{\partial W}{\partial I_2}\right).
```

Because ``\partial W/\partial I_1`` and ``\partial W/\partial I_2`` enter with the same
factor, ``C_1`` and ``C_2`` of the Mooney-Rivlin model cannot be identified separately
from pure shear data alone, and `solver_constants_hyper` raises an error for the
Mooney-Rivlin and Ogden models in this loading mode (`data_type = "shear"`). Those blocks
are therefore kept below as commented-out code, and only the neo-Hookean and Yeoh fits
are plotted. (The variables `λ2` and `λ3` computed below use the uniaxial relation
``\lambda^{-1/2}`` but are not used in the stress formulas.)

## Neo-Hookean model

```math
W = C_1 (I_1 - 3), \qquad P = 2 C_1 \left(\lambda - \lambda^{-3}\right)
```

````julia
using FerriteHyperelastic
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.HyperData

GLMakie.activate!()
λ_exp, P_exp = read_data!(Treloar_1944, pure_shear)
inputDataType = "lambda"
data_type = "shear"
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
P_model = @. 2 * C1 * (λ - λ^-3)
````

The figure is created here with the neo-Hookean curve and the experimental points; the
Yeoh curve is added to the same axis `ax` later.

````julia
GLMakie.closeall()
fig = Figure(size = (800, 600), fontsize = 26)
ax = Axis(fig[1, 1], xlabel = L"\mathscr{ε}", ylabel = L"P", xgridvisible = false, ygridvisible = false)
lines!(ax, ϵ, P_model, color = :black, label = "Fit, neo-Hookean", linewidth = 3)
scatter!(ax, strainExp, P_exp, marker = :diamond, color = :red, label = "Pure shear experiment", markersize = 16)
````

## Mooney-Rivlin model (disabled)

The data are read and prepared, but the fit itself is commented out because
`solver_constants_hyper` does not support Mooney-Rivlin in pure shear.

````julia
λ_exp, P_exp = read_data!(Treloar_1944, pure_shear)

inputDataType = "lambda"
data_type = "shear"
modelType = "mooney-rivlin"    # Changed to mooney-rivlin

Sexp = P_exp
strainExp = λ_exp .- 1

# mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
# C1, C2 = mat_cons_solver[1], mat_cons_solver[2]

# ϵ = collect(LinRange(strainExp[1], strainExp[end], 100))

# λ1 = @. ϵ + 1
# λ = λ1
# λ2 = @. 1 / sqrt(λ)
# λ3 = λ2
# P_model = @. 2 * (C1*λ + C2/λ)
# lines!(ax, ϵ, P_model, color = :blue, label="Fit, Mooney-Rivlin", linestyle = :dashdotdot, linewidth = 3)
````

## Yeoh model

```math
W = \sum_{i=1}^{3} C_i (I_1 - 3)^i, \qquad
P = 2\left(\lambda - \lambda^{-3}\right)\left[C_1 + 2C_2(I_1 - 3) + 3C_3(I_1 - 3)^2\right]
```

````julia
λ_exp, P_exp = read_data!(Treloar_1944, pure_shear)

inputDataType = "lambda"
data_type = "shear"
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
````

First invariant in pure shear, ``I_1 = \lambda^2 + 1 + \lambda^{-2}``, and the Yeoh
nominal stress.

````julia
I1 = @. λ^2 + 1 + λ^(-2)          # First invariant for Pure Shear
P_model = @. 2 * (λ - λ^(-3)) * (C1 + 2 * C2 * (I1 - 3) + 3 * C3 * (I1 - 3)^2)

lines!(ax, ϵ, P_model, color = :green, label = "Fit, Yeoh", linestyle = :dot, linewidth = 3)
````

## Ogden model (disabled)

As for Mooney-Rivlin, the Ogden fit is not available for pure shear in
`solver_constants_hyper`, so this block is commented out.

````julia
λ_exp, P_exp = read_data!(Treloar_1944, pure_shear)

inputDataType = "lambda"
data_type = "shear"
modelType = "ogden"   # <-- switched to Ogden

Sexp = P_exp
strainExp = λ_exp .- 1

# mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
# μ1, α1, μ2, α2, μ3, α3 = mat_cons_solver

# ϵ = collect(LinRange(strainExp[1], strainExp[end], 200))

# λ = @. ϵ + 1

# P_model = @. (2*μ1/α1)*(λ^α1 - 1)/λ +
#             (2*μ2/α2)*(λ^α2 - 1)/λ +
#             (2*μ3/α3)*(λ^α3 - 1)/λ

# lines!(ax, ϵ, P_model, color=:purple, label="Fit, Ogden (3-term)")
````

## Finalize the comparison plot

````julia
axislegend(ax, position = :lt, backgroundcolor = (:white, 0.7), framecolor = :gray, linewidth = 3)

display(fig)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

