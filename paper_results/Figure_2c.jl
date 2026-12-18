# Figure 2c: boundary-condition sketch for twisting of a beam.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# - Geometry: 10 x 40 x 10 mm beam, 5 x 20 x 5 hex8 elements (Comodo hexbox), the same mesh as the
#   FEBio and Ferrite runs.
# - Boundary conditions shown: back face fully fixed (u1 = u2 = u3 = 0); front face is a rigid plate
#   rotated by θ̄ about the beam axis (y direction) through the front-face centre.
# - No analysis is run; the script only draws the mesh, the support, the plate and the rotation.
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
# Hex8 beam; boxEl is set by hand (ceil.(Int64, boxDim ./ pointSpacing) is an alternative).
pointSpacing = 3.0
boxDim = [10.0, 40.0, 10.0]
boxEl = [5,20,5]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
elementType = "hex8"
faceType = "quad4"

# Back face (Cb = 4) is the support; front face (Cb = 3) is the rotated plate.
indNodesBack = elements2indices(Fb[Cb .== 4])
F2 = Fb[Cb .== 3]
indNodesFront = elements2indices(F2)
V2_centre = mean(V[indNodesFront])

# Boundary surface mesh for plotting.
Mb = GeometryBasics.Mesh(V, Fb, normal = face_normals(V, Fb))

# --- Rotation symbol geometry ---
# s = ±1 points from the back face to the front face along y, so the symbol sits outside the beam.
back_p  = V[indNodesBack]
cx, cz  = V2_centre[1], V2_centre[3]
y_front = V2_centre[2]
y_back  = mean(back_p)[2]
s       = sign(y_front - y_back)

# Circular arc of radius r_arc in the x-z plane, 3 mm beyond the front face, sweeping 0 to 1.6π.
# The arrow at its end points along the arc tangent, scaled to length 1.5.
r_arc  = 0.75 * max(boxDim[1], boxDim[3])
y_arc  = y_front + s * 3.0
θ_arc  = range(0.0, 1.6π, length = 100)
arc_pts = [Point3f(cx + r_arc * cos(θ), y_arc, cz - r_arc * sin(θ)) for θ in θ_arc]
θe      = θ_arc[end]
tangent = Vec3f(-r_arc * sin(θe), 0.0, -r_arc * cos(θe))
tangent = 1.5f0 * tangent / norm(tangent)

# Rotation axis drawn as a line through the plate centre, extended 3 mm past both ends.
axis_pts = [Point3f(cx, y_back - s * 3.0, cz), Point3f(cx, y_arc + s * 3.0, cz)]

# Colours; α_fill is the fill opacity of the support rings.
c_back  = colorant"blue"
c_plate = colorant"green"
c_rot   = colorant"black"
α_fill  = 0.3

# --- Figure ---
# Same style settings as Figure 2a.
fig = Figure(size=(1000, 1100), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=700, height=700,
              viewmode=:fitzoom, protrusions=(70, 30, 25, 0),
              xlabel=L"x\ \mathrm{[mm]}", ylabel=L"y\ \mathrm{[mm]}", zlabel=L"z\ \mathrm{[mm]}",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

# Beam surface and the highlighted rigid plate, both rasterised at high resolution.
meshplot!(ax, Mb, color=(Gray(0.95), 0.1), strokecolor=:black, strokewidth=1.0,
          shading=true, transparency=true, rasterize=10)
meshplot!(ax, F2, V, color=(c_plate, 0.35), strokecolor=c_plate, strokewidth=1.5,
          transparency=true, rasterize=10)

# Fixed support on the back face.
scatter!(ax, back_p, marker=:circle, markersize=14,
         color=(c_back, α_fill), strokecolor=c_back, strokewidth=2.0)

# Prescribed rotation: dashed axis, arc, arrow head and the θ̄ label.
lines!(ax, axis_pts, color=(:black, 0.6), linewidth=1.5, linestyle=:dash)
lines!(ax, arc_pts, color=c_rot, linewidth=2.5)
arrows3d!(ax, [arc_pts[end]], [tangent], color=c_rot,
          markerscale=1.0, shaftradius=0.08, tipradius=0.45, tiplength=1.2,
          rasterize=10)
text!(ax, Point3f(cx + 0.7 * r_arc, y_arc, cz + 1.05 * r_arc), text=L"\bar{\theta}",
      color=c_rot, fontsize=28, align=(:right, :bottom))

# Legend above the axis (row 0).
Legend(fig[0, 1],
    [MarkerElement(marker=:circle, markersize=18, color=(c_back, α_fill), strokecolor=c_back, strokewidth=2.0),
     PolyElement(color=(c_plate, 0.35), strokecolor=c_plate, strokewidth=1.5),
     LineElement(color=c_rot, linewidth=2.5)],
    [L"u_1 = u_2 = u_3 = 0", L"\mathrm{Rigid\ plate}", L"\mathrm{Rotation}\ \bar{\theta}"],
    labelsize=28, orientation=:horizontal, framevisible=false,
    tellwidth=false, tellheight=true)

# A caption label "(c) Twisting of a beam" and row gaps between legend, axis and caption
# (a negative legend gap, e.g. -50, moves the legend down) can be added here if needed.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as SVG, PDF and high-resolution PNG, creating the folders if needed.
Fig_case = "Figure_2c"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
