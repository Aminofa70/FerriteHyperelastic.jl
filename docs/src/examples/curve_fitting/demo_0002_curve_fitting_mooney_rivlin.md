# Mooney-Rivlin Fit to Treloar's Uniaxial Data

This example fits the incompressible two-parameter Mooney-Rivlin model to the classic
uniaxial tension data of Treloar (1944) for vulcanized natural rubber, then plots the
fitted nominal stress-strain curve against the experiment. The strain-energy density is

```math
W = C_1 (I_1 - 3) + C_2 (I_2 - 3).
```

For incompressible uniaxial tension with stretch ``\lambda`` the principal stretches are
``\lambda_1 = \lambda`` and ``\lambda_2 = \lambda_3 = \lambda^{-1/2}``, and the nominal
(first Piola-Kirchhoff) stress is

```math
P = 2\left(\lambda - \frac{1}{\lambda^2}\right)\left(C_1 + \frac{C_2}{\lambda}\right).
```

Since ``P`` is linear in ``C_1`` and ``C_2``, `solver_constants_hyper` determines them by a
weighted linear least-squares fit (weights ``1/P_\text{exp}``, so the relative error is
minimized).

## Packages and experimental data

GLMakie is used for plotting and the `HyperData` package provides the Treloar data set.
`read_data!` returns the measured stretches ``\lambda`` and nominal stresses ``P``.

````julia
using FerriteHyperelastic
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.HyperData

GLMakie.activate!()
λ_exp, P_exp = read_data!(Treloar_1944, uniaxial)
````

## Fitting options

The loading mode (`"uniaxial"`) and model (`"mooney-rivlin"`) are selected by strings.
The fitting routine expects engineering strain, so the measured stretches are converted
with ``\varepsilon = \lambda - 1``.

````julia
inputDataType = "lambda"
data_type = "uniaxial"
modelType = "mooney-rivlin"    # Changed to mooney-rivlin

Sexp = P_exp
strainExp = λ_exp .- 1
````

## Fit the material constants

The returned vector holds ``[C_1, C_2]``; the routine also prints whether the constants
satisfy Drucker stability.

````julia
mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
C1, C2 = mat_cons_solver[1], mat_cons_solver[2]
````

## Evaluate the fitted model

The model is evaluated on 100 evenly spaced strains spanning the experimental range.
The lateral stretches ``\lambda_2 = \lambda_3 = \lambda^{-1/2}`` follow from
incompressibility (they are computed for completeness but not needed in the stress
formula).

````julia
ϵ = collect(LinRange(strainExp[1], strainExp[end], 100))

λ1 = @. ϵ + 1
λ = λ1
λ2 = @. 1 / sqrt(λ)
λ3 = λ2
````

Uniaxial Mooney-Rivlin nominal stress, as given above.

````julia
P_model = @. 2 * (λ - 1 / λ^2) * (C1 + C2 / λ)
````

## Plot fit versus experiment

The fitted curve (black line) is compared with the Treloar measurements (red markers)
in the nominal stress versus engineering strain plane.

````julia
GLMakie.closeall()

fig = Figure(size = (800, 600), fontsize = 26)
ax = Axis(fig[1, 1], xlabel = L"\mathscr{ε}", ylabel = L"P", xgridvisible = false, ygridvisible = false)

lines!(ax, ϵ, P_model, color = :black, label = "Fit, Mooney-Rivlin")
scatter!(ax, strainExp, P_exp, marker = :circle, color = :red, label = "Uniaxial experiment")

axislegend(ax, position = :lt, backgroundcolor = (:white, 0.7), framecolor = :gray)
display(fig)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

