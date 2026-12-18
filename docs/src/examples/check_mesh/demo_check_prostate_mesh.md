# Inspecting the tetrahedral mesh of a patient-specific prostate

This example builds the tetrahedral prostate mesh used in the BPH growth tutorial and
provides an interactive check of its quality. A prostate surface from an STL file is
cleaned, remeshed with Geogram and filled with linear tetrahedra using TetGen. The
volume of the tetrahedral mesh is compared with the volume enclosed by the original
surface. The mesh is then shown in two views: the full boundary surface, and a cut
view with a slider that moves a plane through the gland to expose the interior elements.

## Packages

GLMakie is used to get an interactive 3D window. The commented-out lines switch to
CairoMakie for publication-quality static figures.

````julia
#= this demo produces Figure 4(a) of the paper:
FerriteHyperelastic: A Julia Package for Finite Element Analysis
of Hyperelastic Materials
=#

using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
# using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.Geogram
using FerriteHyperelastic.Geogram.FileIO
using FerriteHyperelastic.Printf
using FerriteHyperelastic.Statistics
# CairoMakie.activate!()
# set_theme!(theme_latexfonts())
GLMakie.closeall()
GLMakie.activate!()
````

## Load the prostate surface

The prostate surface is read from an STL file in the package `assets` folder and
converted to Comodo faces and vertices. The number of surface vertices and the enclosed
volume (in cc, i.e. mL) are printed for reference.

````julia
fileName_prostate = joinpath(FerriteHyperelastic_dir(), "assets", "stl", "prostate_0002.stl")
M_pr = load(fileName_prostate)
F_pr = tofaces(faces(M_pr))
V_pr = topoints(coordinates(M_pr))
length(V_pr)

printstyled("\n★★ Orginal Number Of The Prostate Surface Vertices ★★\n"; color=:cyan, bold=true)
printstyled(@sprintf("%.4f", length(V_pr)); color=:yellow, bold=true)
println("----------------------------")

vol_mm³_pr_stl = surfacevolume(F_pr, V_pr)
vol_cc_pr_stl = vol_mm³_pr_stl / 1000
printstyled("\n★★ Orginal Surface Volume Of The Prostate ★★\n"; color=:cyan, bold=true)
printstyled(@sprintf("%.4f cc\n", vol_cc_pr_stl); color=:yellow, bold=true)
print()
println("----------------------------")
````

## Clean and remesh the surface

Duplicate vertices from the STL format are merged to obtain a connected surface.

````julia
F_pr, V_pr, _, _ = mergevertices(F_pr, V_pr; roundVertices=true)
````

The surface is remeshed with Geogram into an isotropic triangulation with about
`nb_pts` vertices.

````julia
nb_pts = 2550
F_pr, V_pr = ggremesh(F_pr, V_pr;
    nb_pts=nb_pts, remesh_anisotropy=0.0, remesh_gradation=0.0,
    pre_max_hole_area=0, pre_max_hole_edges=0,
    post_max_hole_area=0, quiet=0, suppress=true)
````

## Tetrahedral meshing with TetGen

The volume is filled with linear tetrahedra. The maximum element volume is that of a
regular tetrahedron whose edge length equals the median surface edge length,
``h^3/(6\sqrt{2})``. The TetGen switches request a quality mesh (`q1.414`) with this
volume bound (`a`), keep the boundary surface unchanged (`Y`), enable mesh optimisation
(`O3/7`) and run quietly (`Q`). The total element volume and the element count are
printed so they can be compared with the surface volume.

````julia
D = Comodo.edgelengths(F_pr, V_pr)
h_target = median(D)
tet_vol_regular = h_target^3 / (6.0 * sqrt(2.0))
volume_scale = 1.0
max_tet_vol = volume_scale * tet_vol_regular
q_number = 1.2
stringOpt = "pq1.414a$(max_tet_vol)YO3/7Q"
E_tet, V_tet, CE_tet, Fb_tet, CFb_tet = Comodo.tetgenmesh(F_pr, V_pr; stringOpt=stringOpt)
F_tet = Comodo.element2faces(E_tet)
tet_volumes_mm³ = Comodo.tetvolume(E_tet, V_tet)
tet_volumes_cc = tet_volumes_mm³/1000
printstyled("\n★★ Tet4 Volume Of The Prostate ★★\n"; color=:red, bold=true)
printstyled(@sprintf("%.4f cc\n", sum(tet_volumes_cc)); color=:yellow, bold=true)
print()
println("----------------------------")

printstyled("\n★★ Tet4 Elements ★★\n"; color=:red, bold=true)
printstyled(@sprintf("%.4f", length(E_tet)); color=:yellow, bold=true)
print()
println("----------------------------")
````

## Boundary mesh extraction

For plotting, the boundary faces are given their own copies of the vertices
(`separate_vertices`), so each face can be shaded independently. The TetGen boundary
face labels are mapped to vertex data with `simplex2vertexdata`.

````julia
Fbs, Vbs = separate_vertices(Fb_tet, V_tet)
Cbs_V = simplex2vertexdata(Fbs, CFb_tet)
M = GeometryBasics.Mesh(Vbs, Fbs)
````

## Visualization

The left panel shows the boundary surface mesh. The right panel is used for the cut
view and is updated by the slider below.

````julia
fig = Figure(size = (1000, 800))

ax1 = AxisGeom(fig[1, 1], title = "Mesh")
hp2 = meshplot!(ax1, Fbs, Vbs; strokewidth = 2)

ax2 = AxisGeom(fig[1, 2], title = "Cut view of mesh")
hp3 = meshplot!(ax2, Fbs, Vbs; strokewidth = 2, color = :white)
````

### Interactive slice

The ``z`` coordinates of the element centroids are computed. A slider is created with
`numSlicerSteps` cut heights between the lowest and highest node of the mesh, starting
at mid-height.

````julia
VE = simplexcenter(E_tet, V_tet)
ZE = [v[3] for v in VE]
Z = [v[3] for v in V_tet]
zMax = maximum(Z)
zMin = minimum(Z)

numSlicerSteps = 10

stepRange = range(zMin, zMax, numSlicerSteps)
hSlider = Slider(fig[2, :], range = stepRange, startvalue = mean(stepRange), linewidth = 30)
````

### Slice update

Whenever the slider moves, only the elements whose centroid lies at or below the
current height ``z`` are kept. Their faces are extracted and shown in the cut view, so
the interior tetrahedra become visible. If no element is selected, the plot is hidden.

````julia
on(hSlider.value) do z
    B = ZE .<= z
    indShow = findall(B)
    if isempty(indShow)
        hp3.visible = false
    else
        hp3.visible = true
        Fs = element2faces(E_tet[indShow])
        Fs, Vs = separate_vertices(Fs, V_tet)
        Ms = GeometryBasics.Mesh(Vs, Fs)
        hp3[1] = Ms
    end
end
slidercontrol(hSlider, ax2)
display(GLMakie.Screen(), fig)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

