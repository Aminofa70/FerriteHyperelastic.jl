# Neo-Hookean Fit to Treloar's Uniaxial Data

This example fits the incompressible neo-Hookean model, the simplest hyperelastic model
with a single constant, to Treloar's (1944) uniaxial tension data for natural rubber,
and plots the fitted curve against the measurements. The strain-energy density is

```math
W = C_1 (I_1 - 3),
```

so that the initial shear modulus is ``\mu = 2 C_1``. For incompressible uniaxial tension
(``\lambda_1 = \lambda``, ``\lambda_2 = \lambda_3 = \lambda^{-1/2}``) the nominal stress is

```math
P = 2 C_1 \left(\lambda - \frac{1}{\lambda^2}\right).
```

``C_1`` is obtained by weighted linear least squares (weights ``1/P_\text{exp}``). The
neo-Hookean model cannot reproduce the upturn of the rubber curve at large stretches,
which the plot makes visible.

## Packages and experimental data

`read_data!` from `HyperData` returns the measured stretches and nominal stresses.

````julia
using FerriteHyperelastic
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.HyperData

GLMakie.activate!()

λ_exp, P_exp = read_data!(Treloar_1944, uniaxial)
````

## Fitting options

Uniaxial loading mode and neo-Hookean model; stretches are converted to engineering
strain ``\varepsilon = \lambda - 1`` as required by the fitting routine.

````julia
inputDataType = "lambda"
data_type = "uniaxial"
modelType = "neo-hookean"

Sexp = P_exp
strainExp = λ_exp .- 1
````

## Fit the material constant

The returned vector has a single entry, ``C_1``.

````julia
mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
C1 = mat_cons_solver[1]
````

## Evaluate the fitted model

The model is evaluated on 100 strains spanning the data range. The lateral stretches
from incompressibility are computed for completeness.

````julia
ϵ = collect(LinRange(strainExp[1], strainExp[end], 100))

λ1 = @. ϵ + 1
λ = λ1
λ2 = @. 1 / sqrt(λ)
λ3 = λ2
````

Uniaxial neo-Hookean nominal stress.

````julia
P_model = @. 2 * C1 * (λ - 1 / λ^2)
````

## Plot fit versus experiment

````julia
GLMakie.closeall()

fig = Figure(size = (800, 600), fontsize = 26)
ax = Axis(fig[1, 1], xlabel = L"\mathscr{ε}", ylabel = L"P", xgridvisible = false, ygridvisible = false)

lines!(ax, ϵ, P_model, color = :black, label = "Fit, neo-Hookean")
scatter!(ax, strainExp, P_exp, marker = :circle, color = :red, label = "Uniaxial experiment")

axislegend(ax, position = :lt, backgroundcolor = (:white, 0.7), framecolor = :gray)
display(fig)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

