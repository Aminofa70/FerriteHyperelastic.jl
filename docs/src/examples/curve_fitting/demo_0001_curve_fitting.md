# Fitting Mooney-Rivlin Constants to Tabulated Biaxial Data

This minimal example shows the core curve-fitting call of FerriteHyperelastic:
`solver_constants_hyper` takes a set of experimental stress-strain pairs for one
homogeneous loading mode and returns the material constants of an incompressible
hyperelastic model. Here a small hand-entered data table from an equibiaxial test is
fitted with the two-parameter Mooney-Rivlin model

```math
W = C_1 (I_1 - 3) + C_2 (I_2 - 3),
```

whose equibiaxial nominal stress (``\lambda_1 = \lambda_2 = \lambda``, ``\lambda_3 = \lambda^{-2}``) is

```math
P = 2\left(\lambda - \lambda^{-5}\right)\left(C_1 + \lambda^2 C_2\right).
```

Because ``P`` is linear in the constants, the fit is a weighted linear least-squares
problem (weights ``1/P_\text{exp}``, i.e. relative error is minimized), solved with the
normal equations. No plotting is done; the constants are simply returned.

## Experimental data

The matrix `a` holds the raw test data. In this script the first column is used as the
nominal stress and the second column as the strain measure.

````julia
using FerriteHyperelastic
a = [
    0    0
    0.392330006    0.29642895
    0.632225693    0.701048497
    0.737471477    0.967418619
    0.947946539    1.519877146
    1.216990514    2.102009378
    1.42757286    2.526299067
    1.685063153    2.911229215
    1.954354706    3.197587206
    2.17095322    3.434562838
    2.411022212    3.632140416
]
````

## Fitting options

- `inputDataType`: whether the strain column holds engineering strain ``\varepsilon``
  (`"strain"`) or stretch ``\lambda = 1 + \varepsilon`` (`"lambda"`).
- `data_type`: loading mode of the test, one of `"uniaxial"`, `"biaxial"` (equibiaxial)
  or `"shear"` (pure shear).
- `modelType`: `"neo-hookean"`, `"mooney-rivlin"`, `"yeoh"` or `"ogden"`.

````julia
inputDataType = "strain"
data_type = "biaxial"
modelType = "mooney-rivlin"
Sexp = a[:, 1]
````

The fitting routine always works with engineering strain, so stretch input is
converted with ``\varepsilon = \lambda - 1``.

````julia
if inputDataType == "lambda"
    strainExp = a[:, 2] .- 1
elseif inputDataType == "strain"
    strainExp = a[:, 2]
else
    error("Unknown inputDataType: $inputDataType")
end
````

## Fit the material constants

The result is the vector ``[C_1, C_2]``. The routine also checks Drucker stability of
the fitted constants and prints whether the fit is stable.

````julia
mat_cons_solver = solver_constants_hyper(data_type, modelType, strainExp, Sexp)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

