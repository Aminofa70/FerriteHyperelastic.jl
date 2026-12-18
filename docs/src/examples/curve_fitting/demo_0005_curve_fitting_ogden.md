# Three-Term Ogden Fit to Treloar's Uniaxial Data

This example fits a three-term Ogden model to Treloar's (1944) uniaxial tension data for
natural rubber. The Ogden model is written directly in the principal stretches; in the
convention used by the fitting routine,

```math
W = \sum_{p=1}^{3} \frac{2\mu_p}{\alpha_p^2}
    \left(\lambda_1^{\alpha_p} + \lambda_2^{\alpha_p} + \lambda_3^{\alpha_p} - 3\right).
```

For incompressible uniaxial tension (``\lambda_1 = \lambda``,
``\lambda_2 = \lambda_3 = \lambda^{-1/2}``) the nominal stress is

```math
P = \sum_{p=1}^{3} \frac{2\mu_p}{\alpha_p}
    \left(\lambda^{\alpha_p - 1} - \lambda^{-1-\alpha_p/2}\right).
```

Unlike the invariant-based models, ``P`` is nonlinear in the exponents ``\alpha_p``. The
routine therefore first fits the moduli ``\mu_p`` linearly for fixed initial exponents
and then refines all six parameters with an iterative nonlinear least-squares solver,
followed by a Drucker stability check.

## Packages and experimental data

````julia
using FerriteHyperelastic
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.HyperData

GLMakie.activate!()

λ_exp, P_exp = read_data!(Treloar_1944, uniaxial)
````

## Fitting options

Uniaxial loading mode and Ogden model; stretches are converted to engineering strain
``\varepsilon = \lambda - 1``.

````julia
inputDataType = "lambda"
data_type = "uniaxial"
modelType = "ogden"   # <-- switched to Ogden

Sexp = P_exp
strainExp = λ_exp .- 1
````

## Fit the material constants

The returned vector is ordered as ``[\mu_1, \alpha_1, \mu_2, \alpha_2, \mu_3, \alpha_3]``.

````julia
mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
μ1, α1, μ2, α2, μ3, α3 = mat_cons_solver
````

## Evaluate the fitted model

The model is evaluated on 200 strains spanning the data range, with ``\lambda = 1 + \varepsilon``.

````julia
ϵ = collect(LinRange(strainExp[1], strainExp[end], 200))

λ = @. ϵ + 1
````

Uniaxial three-term Ogden nominal stress.

````julia
P_model = @. (2 * μ1 / α1) * (λ^(α1 - 1) - λ^(-1 - α1 / 2)) +
    (2 * μ2 / α2) * (λ^(α2 - 1) - λ^(-1 - α2 / 2)) +
    (2 * μ3 / α3) * (λ^(α3 - 1) - λ^(-1 - α3 / 2))
````

## Plot fit versus experiment

````julia
GLMakie.closeall()
fig = Figure(size = (800, 600), fontsize = 26)
ax = Axis(
    fig[1, 1], xlabel = L"\varepsilon", ylabel = L"P",
    xgridvisible = false, ygridvisible = false
)

lines!(ax, ϵ, P_model, color = :black, label = "Fit, Ogden (3-term)")
scatter!(ax, strainExp, P_exp, marker = :circle, color = :red, label = "Uniaxial experiment")

axislegend(ax, position = :lt, backgroundcolor = (:white, 0.7), framecolor = :gray)
display(fig)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

