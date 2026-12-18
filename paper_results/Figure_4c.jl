# Figure 4c: boundary conditions of the pure shear test on a cube.
# From the paper "FerriteHyperelastic: A Julia Package for Finite Element Analysis
# of Hyperelastic Materials".
#
# This script draws the problem setup only; it does not solve anything.
# - Geometry/mesh: unit cube [0, 1]^3 with 4 x 4 x 4 hexahedral elements (Ferrite `generate_grid`).
# - Boundary conditions shown: u_3 = 0 on the bottom face, u_2 = 0 on both the front and
#   back faces (no lateral contraction in y, which gives pure shear), u_1 = 0 on the left face,
#   and a prescribed displacement u_1 = u_bar(t) on the right face.
# - Output: Figure_4c as SVG, PDF and PNG in assets/paper_figures/.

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
# Block [0, L] x [0, W] x [0, H] of nx x ny x nz hexahedra. Ferrite adds the facet sets
# left/right (x), front/back (y) and bottom/top (z) automatically. Returns the grid.
function create_grid(L, W, H, nx, ny, nz)
    grid = generate_grid(Hexahedron, (nx, ny, nz),
        Ferrite.Vec{3}((0.0, 0.0, 0.0)), Ferrite.Vec{3}((L, W, H)))
    return grid
end

L, W, H    = 1.0, 1.0, 1.0
nx, ny, nz = 4, 4, 4
grid = create_grid(L, W, H, nx, ny, nz)

# Convert to Comodo format; the boundary faces Fb give the surface mesh used for drawing.
E , V, F, Fb, CFb_type   = FerriteToComodo(grid)

M = GeometryBasics.Mesh(Point3f.(V), Fb)

# --- Boundary nodes ---
# Node coordinates on each constrained or loaded face.
bottom_p = get_boundary_points(grid, getfacetset(grid, "bottom"))
front_p  = get_boundary_points(grid, getfacetset(grid, "front"))
back_p   = get_boundary_points(grid, getfacetset(grid, "back"))
left_p   = get_boundary_points(grid, getfacetset(grid, "left"))
right_p  = get_boundary_points(grid, getfacetset(grid, "right"))

# Colours for each boundary condition; α_fill is the fill opacity of the node markers.
c_bot   = colorant"blue"
c_front = colorant"green"
c_back  = colorant"darkorange"
c_left  = colorant"red"
c_load  = colorant"black"
α_fill  = 0.3

# --- Figure ---
fig = Figure(size=(1000, 1100), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=700, height=700,
              viewmode=:fitzoom, protrusions=(70, 30, 25, 0),
              xlabel=L"x\ \mathrm{[mm]}", ylabel=L"y\ \mathrm{[mm]}", zlabel=L"z\ \mathrm{[mm]}",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

# Semi-transparent cube surface, rasterised at high resolution.
meshplot!(ax, M, color=(Gray(0.95), 0.1), strokecolor=:black, strokewidth=1.0,
          shading=true, transparency=true, rasterize=10)

# Support markers. Nodes on shared edges belong to several faces, so the ring sizes
# differ (largest drawn first) to keep coinciding markers visible.
scatter!(ax, bottom_p, marker=:circle, markersize=20,
         color=(c_bot, α_fill), strokecolor=c_bot, strokewidth=2.0)
scatter!(ax, left_p, marker=:circle, markersize=14,
         color=(c_left, α_fill), strokecolor=c_left, strokewidth=2.0)
scatter!(ax, front_p, marker=:circle, markersize=20,
         color=(c_front, α_fill), strokecolor=c_front, strokewidth=2.0)
scatter!(ax, back_p, marker=:circle, markersize=20,
         color=(c_back, α_fill), strokecolor=c_back, strokewidth=2.0)

# Small dots on the loaded right-face nodes.
scatter!(ax, right_p, marker=:circle, markersize=6, color=:black)

# Prescribed displacement on the right face: arrows of length La = 0.15 L pointing
# outward in +x from each node, i.e. tension.
La = 0.15L
arrows3d!(ax, right_p, fill(Vec3f(La, 0, 0), length(right_p)), color=c_load,
          markerscale=1.0, shaftradius=0.008, tipradius=0.025, tiplength=0.06,
          rasterize=10)

# Legend above the axis. The last entry combines a line and a right-pointing triangle
# to mimic the load arrow.
Legend(fig[0, 1],
    [MarkerElement(marker=:circle, markersize=20, color=(c_bot, α_fill),   strokecolor=c_bot,   strokewidth=2.0),
     MarkerElement(marker=:circle, markersize=20, color=(c_front, α_fill), strokecolor=c_front, strokewidth=2.0),
     MarkerElement(marker=:circle, markersize=20, color=(c_back, α_fill),  strokecolor=c_back,  strokewidth=2.0),
     MarkerElement(marker=:circle, markersize=14, color=(c_left, α_fill),  strokecolor=c_left,  strokewidth=2.0),
     [LineElement(color=c_load, linewidth=3),
      MarkerElement(marker=:rtriangle, color=c_load, markersize=16, points=Point2f[(0.9, 0.5)])]],
    [L"u_3 = 0", L"u_2 = 0", L"u_2 = 0", L"u_1 = 0", L"u_1 = \bar{u}(t)"],
    labelsize=28, orientation=:horizontal, framevisible=false,
    tellwidth=false, tellheight=true)

# No caption is drawn (the paper sets it). Unlike Figures 2e/2g, resize_to_layout!(fig)
# is not called here, so the figure keeps its fixed 1000 x 1100 size.

# --- Save ---
# Write SVG, PDF and a 4x-resolution PNG to assets/paper_figures/, creating the folders if needed.
Fig_case = "Figure_4c"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
