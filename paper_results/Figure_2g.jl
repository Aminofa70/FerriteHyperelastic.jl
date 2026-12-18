# Figure 2g: boundary conditions of Cook's membrane.
# From the paper "FerriteHyperelastic: A Julia Package for Finite Element Analysis
# of Hyperelastic Materials".
#
# This script draws the problem setup only; it does not solve anything.
# - Geometry/mesh: 2D Cook's membrane, a tapered quadrilateral with corners (0,0), (48,44),
#   (48,60), (0,44) mm, meshed with 32 x 32 linear quadrilaterals.
# - Boundary conditions shown: left edge (x = 0) clamped, u_1 = u_2 = 0; right edge (x = 48)
#   loaded by a vertical (shear) traction t_bar. Point A, the top-right corner, is marked.
# - The solved deformed state is shown in Figure 2h.
# - Output: Figure_2g as SVG, PDF and PNG in assets/paper_figures/.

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
# Build the Cook's membrane grid with nx x ny quadrilaterals and add the facet sets
# "clamped" (edge x = 0) and "traction" (edge x = 48). Returns the Ferrite grid.
function create_cook_grid(nx, ny)
    corners = [
        Ferrite.Vec{2}((0.0, 0.0)),
        Ferrite.Vec{2}((48.0, 44.0)),
        Ferrite.Vec{2}((48.0, 60.0)),
        Ferrite.Vec{2}((0.0, 44.0)),
    ]
    grid = generate_grid(Quadrilateral, (nx, ny), corners)
    addfacetset!(grid, "clamped", x -> norm(x[1]) ≈ 0.0)
    addfacetset!(grid, "traction", x -> norm(x[1]) ≈ 48.0)
    return grid
end;

nx, ny = 32, 32
grid = create_cook_grid(nx, ny)

# Convert to Comodo faces/vertices and build a Makie mesh for drawing.
F, V = FerriteToComodo(grid)
M = GeometryBasics.Mesh(V, F)

# --- Boundary nodes ---
# 2D coordinates of the nodes on a facet set, sorted by y.
pts2d(set) = sort([Point2f(p[1], p[2]) for p in get_boundary_points(grid, getfacetset(grid, set))],
                  by = p -> p[2])
clamped_p  = pts2d("clamped")
traction_p = pts2d("traction")

c_clamp = colorant"royalblue"
c_load  = colorant"darkgreen"

# --- Figure ---
fig = Figure(size=(900, 1100), fontsize=24,backgroundcolor = :transparent)
ax = Axis(fig[1, 1], aspect=DataAspect(), width=700, height=700,
          xlabel=L"x\ \mathrm{[mm]}", ylabel=L"y\ \mathrm{[mm]}",
          xlabelsize=32, ylabelsize=32,
          xticklabelsize=26, yticklabelsize=26,
          xtickwidth=1.5, ytickwidth=1.5, spinewidth=1.5)

# Square 71 x 71 mm view window (overridden by the second limits! call below).
limits!(ax, -8, 63, -5, 66)

meshplot!(ax, M, color=RGB(0.88, 0.90, 0.94), strokecolor=:black, strokewidth=0.6)

# Clamped edge (x = 0): a wall line plus 12 inclined hatch strokes to its left.
lines!(ax, [Point2f(0, -1), Point2f(0, 45)], color=c_clamp, linewidth=3)
hatch = [(Point2f(0, y), Point2f(-3, y - 3)) for y in range(1.0, 45.0, length=12)]
linesegments!(ax, hatch, color=c_clamp, linewidth=2)

# Traction on the right edge (x = 48): upward arrows of length La, offset by gap from
# the edge and centred on every 4th node so the plot stays readable.
La  = 5.0
gap = 2.0
arrow_p = traction_p[1:4:end]
arrows2d!(ax, [Point2f(48 + gap, p[2] - La / 2) for p in arrow_p],
          fill(Vec2f(0, La), length(arrow_p)), color=c_load)
text!(ax, 48 + gap + 2.0, 52.0, text=L"\bar{t}", align=(:left, :center),
      color=c_load, fontsize=32)

limits!(ax, -8, 62, -5, 66)

# Legend above the axis. The first entry draws a wall line with inclined hatch strokes;
# the second combines a line and an upward triangle to mimic the load arrow.
Legend(fig[0, 1],
    [[LineElement(color=c_clamp, linewidth=3, points=Point2f[(0.7, 0.0), (0.7, 1.0)]);
      [LineElement(color=c_clamp, linewidth=2,
                   points=Point2f[(0.7, y), (0.4, y - 0.3)]) for y in (0.35, 0.6, 0.85, 1.0)]],
     [LineElement(color=c_load, linewidth=3, points=Point2f[(0.5, 0.0), (0.5, 0.8)]),
      MarkerElement(marker=:utriangle, color=c_load, markersize=16, points=Point2f[(0.5, 0.9)])]],
    [L"u_1 = u_2 = 0", L"\mathrm{Traction}\ \bar{t}"],
    labelsize=28, orientation=:horizontal, framevisible=false,
    tellwidth=false, tellheight=true)

# No caption is drawn (the paper sets it); a "(g) Cook's membrane" caption Label in a
# row below the axis can be added here if a standalone figure is wanted.
resize_to_layout!(fig)

# Mark point A, the top-right corner (x = 48, y = 60).
pA = Point2f(48.0, 60.0)
scatter!(ax, [pA], color=:red, markersize=16, strokecolor=:black, strokewidth=1)
text!(ax, pA[1] - 1.5, pA[2] + 1.0, text=L"A", color=:red, fontsize=32,
      align=(:right, :bottom))

# --- Save ---
# Write SVG, PDF and a 4x-resolution PNG to assets/paper_figures/, creating the folders if needed.
Fig_case = "Figure_2g"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
