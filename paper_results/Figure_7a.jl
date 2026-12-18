# Figure 7a: Breast model mesh with the fixed chest-wall nodes.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry: idealised breast surface (hemisphere of radius r = 40 mm with areola and nipple) built by
# Mammo.breast_surface, meshed with linear tetrahedra by TetGen.
# Boundary condition shown: chest-wall nodes (surface marker 2) are fully fixed, u1 = u2 = u3 = 0.
# No simulation is run. Plot: boundary mesh with the fixed nodes as blue dots, saved as Figure_7a
# (SVG, PDF, PNG).

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Mammo
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.Geogram

# Vector-graphics backend and LaTeX fonts for publication figures.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Geometry parameters (lengths in mm) ---
# n: refinement level of the geodesic sphere; r: breast radius; r1, r2: areola and nipple radii;
# w: areola height; h: nipple height; sy: squeeze factor in y;
# gravityShiftPercentage: shift of the shape due to gravity.
n = 3
r = 40.0
r1 = r/2.5
r2 = r/7.0
w = (r1-r2)/20.0;
h = r2/1.5
sy = 1.0
gravityShiftPercentage = 0.5;

# Breast surface: faces F1, points V1, face labels C1 (used as TetGen facet markers).
F1, V1, C1, C_skin = breast_surface(n,r,r1,r2,w,h,sy,gravityShiftPercentage)
pointSpacing = mean(edgelengths(F1,V1))

# --- Tetrahedral mesh ---
# Region seed point at the centroid; target element volume = 20 x the volume of a regular
# tetrahedron with edge length equal to the mean surface edge length.
v_region = mean(V1)
vol1 = 20.0*pointSpacing^3 / (6.0*sqrt(2.0))

# TetGen switches: p = mesh the surface, a = volume constraint, A = region attributes,
# q = quality mesh, Y = keep boundary faces unsplit.
stringOpt = "paAqY"
E,V,CE,Fb,Cb = tetgenmesh( F1, V1; facetmarkerlist=C1, V_regions=[v_region], region_vol=vol1,stringOpt)

# Chest-wall nodes: nodes of the boundary faces with marker 2.
indices_chest_nodes = unique(reduce(vcat,Fb[Cb .== 2]))
F = element2faces(E)

# Boundary surface mesh with face normals (for shading) and the fixed node coordinates.
Mb = GeometryBasics.Mesh(V, Fb, normal = face_normals(V, Fb))
fixed_p = V[indices_chest_nodes]

c_mesh = (Gray(0.95), 0.1)

# --- Plot ---
fig = Figure(size=(700, 800), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=700, height=700,
              viewmode=:fitzoom, protrusions=(30, 70, 25, 0),
              azimuth=1.675π, elevation=π/8,
              xlabel=L"x\ \mathrm{[mm]}", ylabel=L"y\ \mathrm{[mm]}", zlabel=L"z\ \mathrm{[mm]}",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

# Boundary surface with thin edges (rasterised; axes and labels stay vector).
meshplot!(ax, Mb, color=c_mesh, strokecolor=:black, strokewidth=0.5,
          shading=true, transparency=false, rasterize=10)

# Fixed chest-wall nodes as blue dots
scatter!(ax, fixed_p, marker=:circle, markersize=6, color=:blue)

# Legend above the axis explaining the blue dots
Legend(fig[0, 1],
    [MarkerElement(marker=:circle, markersize=10, color=:blue)],
    [L"u_1 = u_2 = u_3 = 0"],
    labelsize=28, orientation=:horizontal, framevisible=false,
    tellwidth=false, tellheight=true)

resize_to_layout!(fig)

# --- Save ---
# Write the figure as SVG, PDF and PNG into assets/paper_figures/<format>/.
Fig_case = "Figure_7a"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
