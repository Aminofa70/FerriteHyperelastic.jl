# Yeoh Fit to Treloar's Uniaxial Data

This example fits the three-parameter Yeoh model to Treloar's (1944) uniaxial tension
data for natural rubber. The Yeoh model depends only on the first invariant,

```math
W = C_1 (I_1 - 3) + C_2 (I_1 - 3)^2 + C_3 (I_1 - 3)^3,
```

and the higher-order terms let it capture the stiffening of rubber at large stretches.
For incompressible uniaxial tension (``\lambda_1 = \lambda``,
``\lambda_2 = \lambda_3 = \lambda^{-1/2}``) one has ``I_1 = \lambda^2 + 2/\lambda`` and the
nominal stress

```math
P = 2\left(\lambda - \frac{1}{\lambda^2}\right)
    \left[C_1 + 2 C_2 (I_1 - 3) + 3 C_3 (I_1 - 3)^2\right].
```

``P`` is linear in ``C_1, C_2, C_3``, so they are found by weighted linear least squares
(weights ``1/P_\text{exp}``).

## Packages and experimental data

````julia
using FerriteHyperelastic
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.HyperData

GLMakie.activate!()
λ_exp, P_exp = read_data!(Treloar_1944, uniaxial)
````

## Fitting options

Uniaxial loading mode and Yeoh model; stretches are converted to engineering strain
``\varepsilon = \lambda - 1``.

````julia
inputDataType = "lambda"
data_type = "uniaxial"
modelType = "yeoh"    # Changed to yeoh

Sexp = P_exp
strainExp = λ_exp .- 1
````

## Fit the material constants

The returned vector holds ``[C_1, C_2, C_3]``.

````julia
mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
C1, C2, C3 = mat_cons_solver[1], mat_cons_solver[2], mat_cons_solver[3]
````

## Evaluate the fitted model

The model is evaluated on 100 strains spanning the data range; the lateral stretches
from incompressibility are computed for completeness.

````julia
ϵ = collect(LinRange(strainExp[1], strainExp[end], 100))

λ1 = @. ϵ + 1
λ = λ1
λ2 = @. 1 / sqrt(λ)
λ3 = λ2
````

First invariant in uniaxial tension, ``I_1 = \lambda^2 + 2/\lambda``.

````julia
I1 = @. λ^2 + 2 / λ
````

Uniaxial Yeoh nominal stress.

````julia
P_model = @. 2 * (λ - 1 / λ^2) * (C1 + 2 * C2 * (I1 - 3) + 3 * C3 * (I1 - 3)^2)
````

## Plot fit versus experiment

````julia
GLMakie.closeall()

fig = Figure(size = (800, 600), fontsize = 26)
ax = Axis(fig[1, 1], xlabel = L"\mathscr{ε}", ylabel = L"P", xgridvisible = false, ygridvisible = false)

lines!(ax, ϵ, P_model, color = :black, label = "Fit, Yeoh")
scatter!(ax, strainExp, P_exp, marker = :circle, color = :red, label = "Uniaxial experiment")

axislegend(ax, position = :lt, backgroundcolor = (:white, 0.7), framecolor = :gray)
display(fig)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

