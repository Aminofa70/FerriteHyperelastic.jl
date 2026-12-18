# Figure 2e: boundary conditions of the cube compression test.
# From the paper "FerriteHyperelastic: A Julia Package for Finite Element Analysis
# of Hyperelastic Materials".
#
# This script draws the problem setup only; it does not solve anything.
# - Geometry/mesh: 10 x 10 x 10 mm cube with 5 x 5 x 5 hexahedral elements (Comodo `hexbox`).
# - Boundary conditions shown: u_3 = 0 on the bottom face, u_2 = 0 on the front face,
#   u_1 = 0 on the left face, and a prescribed displacement u_3 = u_bar(t) on the top face.
# - The solved deformed state of this test is shown in Figure 2f.
# - Output: Figure_2e as SVG, PDF and PNG in assets/paper_figures/.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics

# Use the vector (Cairo) backend and LaTeX-style fonts for publication output.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Mesh ---
# Same cube mesh as the solver script for Figure 2f. E: elements, V: vertices,
# Fb: boundary faces, Cb: boundary face labels (1 bottom, 2 top, 3 front, 6 left).
boxDim = [10, 10, 10]
boxEl  = [5, 5, 5]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
grid = ComodoToFerrite(E, V)

# Register the labelled boundary faces as named facet sets on the Ferrite grid.
Fb_bottom = Fb[Cb .== 1]
addface!(grid, "bottom", Fb_bottom)
Fb_front = Fb[Cb .== 3]
addface!(grid, "front", Fb_front)
Fb_top = Fb[Cb .== 2]
addface!(grid, "top", Fb_top)
Fb_left = Fb[Cb .== 6]
addface!(grid, "left", Fb_left)

# Surface mesh of the cube used for drawing.
Mb = GeometryBasics.Mesh(V, Fb, normal = face_normals(V, Fb))

# --- Boundary nodes ---
# Node coordinates on each constrained or loaded face.
bottom_p = get_boundary_points(grid, getfacetset(grid, "bottom"))
front_p  = get_boundary_points(grid, getfacetset(grid, "front"))
left_p   = get_boundary_points(grid, getfacetset(grid, "left"))
top_p    = get_boundary_points(grid, getfacetset(grid, "top"))

# Colours for each boundary condition; α_fill is the fill opacity of the node markers.
c_bot   = colorant"blue"
c_front = colorant"green"
c_left  = colorant"red"
c_load  = colorant"black"
α_fill  = 0.3

# --- Figure ---
fig = Figure(size=(1000, 1100), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=700, height=700,
              viewmode=:fitzoom, protrusions=(30, 30, 25, 0),
              xlabel=L"x\ \mathrm{[mm]}", ylabel=L"y\ \mathrm{[mm]}", zlabel=L"z\ \mathrm{[mm]}",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

# Semi-transparent cube surface. Only the mesh is rasterised (at high resolution);
# the rest of the figure stays vector graphics.
meshplot!(ax, Mb, color=(Gray(0.95), 0.1), strokecolor=:black, strokewidth=1.0,
          shading=true, transparency=true, rasterize=10)

# Support markers. Nodes on shared edges belong to several faces, so the ring sizes
# differ (largest drawn first) to keep coinciding markers visible.
scatter!(ax, bottom_p, marker=:circle, markersize=20,
         color=(c_bot, α_fill), strokecolor=c_bot, strokewidth=2.0)
scatter!(ax, left_p, marker=:circle, markersize=14,
         color=(c_left, α_fill), strokecolor=c_left, strokewidth=2.0)
scatter!(ax, front_p, marker=:circle, markersize=20,
         color=(c_front, α_fill), strokecolor=c_front, strokewidth=2.0)

# Small dots on the loaded top-face nodes.
scatter!(ax, top_p, marker=:circle, markersize=6, color=:black)

# Prescribed displacement on the top face: arrows of length La that start above
# each node and point down (-z) onto it, i.e. compression.
La = 1.5
arrows3d!(ax, [Point3f(p[1], p[2], p[3] + La) for p in top_p],
          fill(Vec3f(0, 0, -La), length(top_p)), color=c_load,
          markerscale=1.0, shaftradius=0.04, tipradius=0.12, tiplength=0.35,
          rasterize=10)

# Legend above the axis. The last entry combines a line and a downward triangle
# to mimic the load arrow.
Legend(fig[0, 1],
    [MarkerElement(marker=:circle, markersize=20, color=(c_bot, α_fill),   strokecolor=c_bot,   strokewidth=2.0),
     MarkerElement(marker=:circle, markersize=20, color=(c_front, α_fill), strokecolor=c_front, strokewidth=2.0),
     MarkerElement(marker=:circle, markersize=14, color=(c_left, α_fill),  strokecolor=c_left,  strokewidth=2.0),
     [LineElement(color=c_load, linewidth=3, points=Point2f[(0.5, 1.0), (0.5, 0.2)]),
      MarkerElement(marker=:dtriangle, color=c_load, markersize=16, points=Point2f[(0.5, 0.1)])]],
    [L"u_3 = 0", L"u_2 = 0", L"u_1 = 0", L"u_3 = \bar{u}(t)"],
    labelsize=28, orientation=:horizontal, framevisible=false,
    tellwidth=false, tellheight=true)

# No caption is drawn (the paper sets it); a "(e) ..." caption Label and row gaps
# can be added here if a standalone figure is wanted.
resize_to_layout!(fig)

# --- Save ---
# Write SVG, PDF and a 4x-resolution PNG to assets/paper_figures/, creating the folders if needed.
Fig_case = "Figure_2e"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
