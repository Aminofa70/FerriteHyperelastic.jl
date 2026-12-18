# Figure 2a: boundary-condition sketch for uniaxial tension of an isotropic cube.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# - Geometry: 10 x 10 x 10 mm cube, 5 x 5 x 5 hex8 elements (Comodo hexbox, converted to a Ferrite grid).
# - Boundary conditions shown: u3 = 0 on the bottom face, u2 = 0 on the front face, u1 = 0 on the
#   left face, and a prescribed displacement u3 = ū(t) on the top face (arrows in z).
# - No analysis is run; the script only draws the mesh, the constrained nodes and the load.
# - Output: saved as SVG, PDF and PNG in assets/paper_figures/.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics

CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Geometry and mesh ---
# Build the cube with the same grid as the solver script and name the faces used for boundary conditions.
# hexbox face labels Cb: 1 = bottom, 2 = top, 3 = front, 6 = left.
boxDim = [10, 10, 10]
boxEl  = [5, 5, 5]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
grid = ComodoToFerrite(E, V)

Fb_bottom = Fb[Cb .== 1]
addface!(grid, "bottom", Fb_bottom)
Fb_front = Fb[Cb .== 3]
addface!(grid, "front", Fb_front)
Fb_top = Fb[Cb .== 2]
addface!(grid, "top", Fb_top)
Fb_left = Fb[Cb .== 6]
addface!(grid, "left", Fb_left)

# Boundary surface mesh for plotting.
Mb = GeometryBasics.Mesh(V, Fb, normal = face_normals(V, Fb))

# --- Boundary points ---
# Node coordinates on each named face, used for the markers and arrows.
bottom_p = get_boundary_points(grid, getfacetset(grid, "bottom"))
front_p  = get_boundary_points(grid, getfacetset(grid, "front"))
left_p   = get_boundary_points(grid, getfacetset(grid, "left"))
top_p    = get_boundary_points(grid, getfacetset(grid, "top"))

# Colours per boundary condition; α_fill is the fill opacity of the marker rings.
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

# Mesh surface, rasterised at high resolution while the rest of the figure stays vector.
meshplot!(ax, Mb, color=(Gray(0.95), 0.1), strokecolor=:black, strokewidth=1.0,
          shading=true, transparency=true, rasterize=10)

# Supports: rings of different sizes so that nodes shared by two faces stay visible.
scatter!(ax, bottom_p, marker=:circle, markersize=20,
         color=(c_bot, α_fill), strokecolor=c_bot, strokewidth=2.0)
scatter!(ax, left_p, marker=:circle, markersize=14,
         color=(c_left, α_fill), strokecolor=c_left, strokewidth=2.0)
scatter!(ax, front_p, marker=:circle, markersize=20,
         color=(c_front, α_fill), strokecolor=c_front, strokewidth=2.0)

# Nodes on the loaded top face.
scatter!(ax, top_p, marker=:circle, markersize=6, color=:black)

# Prescribed displacement on the top face: one arrow of length La in +z per node.
La = 1.5
arrows3d!(ax, top_p, fill(Vec3f(0, 0, La), length(top_p)), color=c_load,
          markerscale=1.0, shaftradius=0.04, tipradius=0.12, tiplength=0.35,
          rasterize=10)

# Legend above the axis (row 0); the last entry is a hand-built arrow (line plus triangle).
Legend(fig[0, 1],
    [MarkerElement(marker=:circle, markersize=20, color=(c_bot, α_fill),   strokecolor=c_bot,   strokewidth=2.0),
     MarkerElement(marker=:circle, markersize=20, color=(c_front, α_fill), strokecolor=c_front, strokewidth=2.0),
     MarkerElement(marker=:circle, markersize=14, color=(c_left, α_fill),  strokecolor=c_left,  strokewidth=2.0),
     [LineElement(color=c_load, linewidth=3, points=Point2f[(0.5, 0.0), (0.5, 0.8)]),
      MarkerElement(marker=:utriangle, color=c_load, markersize=16, points=Point2f[(0.5, 0.9)])]],
    [L"u_3 = 0", L"u_2 = 0", L"u_1 = 0", L"u_3 = \bar{u}(t)"],
    labelsize=28, orientation=:horizontal, framevisible=false,
    tellwidth=false, tellheight=true)

# A caption label "(a) Uniaxial tension of an isotropic cube" and row gaps between legend,
# axis and caption can be added here if needed.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as SVG, PDF and high-resolution PNG, creating the folders if needed.
Fig_case = "Figure_2a"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
