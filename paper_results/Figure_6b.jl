# Figure 6b: Prostate mesh with the urethra highlighted.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry: prostate surface loaded from assets/stl/prostate_0002.stl (mm), cleaned and remeshed with
# Geogram, then filled with linear tetrahedra using TetGen (via Comodo).
# The boundary is split into the urethra (inner channel) and the exterior surface, and both are stored
# as face sets of a Ferrite grid. No simulation is run.
# Plot: transparent exterior surface with the urethra nodes as red dots, saved as Figure_6b (SVG, PDF, PNG).

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.Geogram
using FerriteHyperelastic.Geogram.FileIO
using FerriteHyperelastic.Printf
using FerriteHyperelastic.Statistics

# Vector-graphics backend and LaTeX fonts for publication figures.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Prostate surface ---
# Load the prostate surface (STL, units mm) and convert it to Comodo faces/points.
fileName_prostate = joinpath(FerriteHyperelastic_dir(), "assets", "stl", "prostate_0002.stl")
M_pr = load(fileName_prostate)
F_pr = tofaces(faces(M_pr))
V_pr = topoints(coordinates(M_pr))
length(V_pr)

# Report the vertex count and the enclosed volume of the original surface (1 cc = 1000 mm^3).
printstyled("\n★★ Orginal Number Of The Prostate Surface Vertices ★★\n"; color=:cyan, bold=true)
printstyled(@sprintf("%.4f", length(V_pr)); color=:yellow, bold=true)
println("----------------------------")

vol_mm³_pr_stl = surfacevolume(F_pr, V_pr)
vol_cc_pr_stl = vol_mm³_pr_stl / 1000
printstyled("\n★★ Orginal Surface Volume Of The Prostate ★★\n"; color=:cyan, bold=true)
printstyled(@sprintf("%.4f cc\n", vol_cc_pr_stl); color=:yellow, bold=true)
print()
println("----------------------------")

# --- Surface clean-up and remeshing ---
# Merge duplicate vertices, then remesh the surface with Geogram to about nb_pts uniform points.
F_pr, V_pr, _, _ = mergevertices(F_pr, V_pr; roundVertices=true)

nb_pts = 2550
F_pr, V_pr = ggremesh(F_pr, V_pr;
    nb_pts=nb_pts, remesh_anisotropy=0.0, remesh_gradation=0.0,
    pre_max_hole_area=0, pre_max_hole_edges=0,
    post_max_hole_area=0, quiet=0, suppress=true)

# --- Tetrahedral mesh ---
# Target element volume = volume of a regular tetrahedron with edge length equal to the
# median surface edge length: h^3 / (6 sqrt(2)).
D = Comodo.edgelengths(F_pr, V_pr)
h_target = median(D)
tet_vol_regular = h_target^3 / (6.0 * sqrt(2.0))
volume_scale = 1.0
max_tet_vol = volume_scale * tet_vol_regular
q_number = 1.2

# TetGen switches: p = mesh the closed surface, q1.414 = radius-edge quality bound,
# a = maximum element volume, Y = keep boundary faces unsplit, O3/7 = mesh optimisation, Q = quiet.
stringOpt = "pq1.414a$(max_tet_vol)YO3/7Q"
E_tet, V_tet, CE_tet, Fb_tet, CFb_tet = Comodo.tetgenmesh(F_pr, V_pr; stringOpt=stringOpt)

# Faces of all elements and the total meshed volume (compare with the STL volume above).
F_tet = Comodo.element2faces(E_tet)
tet_volumes_mm³ = Comodo.tetvolume(E_tet, V_tet)
tet_volumes_cc = tet_volumes_mm³/1000
printstyled("\n★★ Tet4 Volume Of The Prostate ★★\n"; color=:red, bold=true)
printstyled(@sprintf("%.4f cc\n", sum(tet_volumes_cc)); color=:yellow, bold=true)
print()
println("----------------------------")

# Report the number of linear tetrahedral (Tet4) elements.
printstyled("\n★★ Tet4 Elements ★★\n"; color=:red, bold=true)
printstyled(@sprintf("%.4f", length(E_tet)); color=:yellow, bold=true)
print()
println("----------------------------")

# --- Boundary surfaces ---
# Split the boundary faces into the inner urethra channel and the outer surface. Faces whose
# normal points towards the centroid seed the urethra; neighbours with normal·(outward direction)
# < threshold are added to it. Tune threshold to capture the urethra accurately.
threshold = 0.7
Fb_urethra, Fb_exterior = FerriteHyperelastic.add_boundary(Fb_tet, V_tet, threshold)

# Convert the Comodo mesh to a Ferrite grid and register both surfaces as face sets.
grid = ComodoToFerrite( E_tet, V_tet)
addface!(grid, "urethra", Fb_urethra)
addface!(grid, "exterior", Fb_exterior)

# --- Plot ---
# Outer surface drawn semi-transparent; urethra nodes drawn as red dots.
fig = Figure(size=(1000, 1000), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=700, height=700,
              viewmode=:fitzoom, protrusions=(70, 30, 25, 0),
              xlabel=L"x\ \mathrm{[mm]}", ylabel=L"y\ \mathrm{[mm]}", zlabel=L"z\ \mathrm{[mm]}",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

meshplot!(ax, Fb_exterior, V_tet, color=(RGB(0.70, 0.78, 0.88), 0.4),
          strokecolor=(:black, 0.6), strokewidth=0.5,
          shading=true, transparency=true, rasterize=4)

urethra_p = V_tet[elements2indices(Fb_urethra)]
scatter!(ax, urethra_p, marker=:circle, markersize=8,
         color=RGB(0.85, 0.15, 0.15), strokecolor=RGB(0.5, 0.0, 0.0), strokewidth=0.8)

# --- Save ---
# Write the figure as SVG, PDF and PNG into assets/paper_figures/<format>/.
Fig_case = "Figure_6b"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

fig
