# Checking the urethra and exterior boundary sets of a prostate mesh

Before a prostate model can be loaded or supported, the boundary of the tetrahedral mesh
has to be split into the inner surface of the urethral channel and the outer surface of
the gland. This example builds the prostate mesh used in the BPH growth tutorial and
applies `FerriteHyperelastic.add_boundary` to perform the split. It then registers both
regions as Ferrite facet sets and plots the nodes of each set on a semi-transparent
rendering of the surface. This visual check confirms that the urethra and exterior
boundary conditions act on the intended faces.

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

## Split the boundary into urethra and exterior

`add_boundary` compares each boundary face normal with the direction from the mesh
centroid to the face centre. Faces that point inwards seed the urethra region, which
then grows across neighbouring faces whose alignment value stays below `threshold`.
All other faces form the exterior. The threshold may need tuning for other geometries.

````julia
threshold = 0.7 ## use different values to capture accurately
Fb_urethra, Fb_exterior = FerriteHyperelastic.add_boundary(Fb_tet, V_tet, threshold)
````

## Convert to a Ferrite grid

The mesh is converted to a Ferrite `Grid` with ComodoFerrite.jl, and the two boundary
regions are added as the facet sets `"urethra"` and `"exterior"`.

````julia
grid = ComodoToFerrite( E_tet, V_tet)
addface!(grid, "urethra", Fb_urethra)
addface!(grid, "exterior", Fb_exterior)
````

## Visualize the boundary sets

The boundary surface is drawn semi-transparently in two panels. The nodes of the
`"urethra"` facet set (left) and the `"exterior"` facet set (right) are retrieved from
the Ferrite grid and overlaid as blue markers. The urethra nodes should trace the inner
channel only, and the exterior nodes should cover the rest of the gland surface.

````julia
Mb = GeometryBasics.Mesh(V_tet, Fb_tet, normal = face_normals(V_tet, Fb_tet))

fig = Figure(size = (1200,1000))
ax1 = AxisGeom(fig[1, 1], title = "urethra BC")
hp1 = meshplot!(ax1, Mb, color=(Gray(0.95), 0.3),  strokecolor=:black, strokewidth= 0.0, shading=true, transparency = true)

face_urethra = get_boundary_points(grid, getfacetset(grid, "urethra"))
scatter!(ax1, face_urethra, color=:blue,markersize=5.0, marker=:circle,label = "urethra")

ax2 = AxisGeom(fig[1, 2], title = "exterior BC")
hp2 = meshplot!(ax2, Mb, color=(Gray(0.95), 0.3),  strokecolor=:black, strokewidth= 0.0, shading=true, transparency = true)

face_exterior = get_boundary_points(grid, getfacetset(grid, "exterior"))
scatter!(ax2, face_exterior, color=:blue, markersize=5.0, marker=:circle, label = "exterior")

display(GLMakie.Screen(), fig)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

