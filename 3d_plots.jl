include("constants.jl")

using GLMakie, ColorSchemes
GLMakie.activate!()
GLMakie.closeall()

dir = "./data/long_sim/profile.jld2"

N = FieldTimeSeries(dir, "N")
P = FieldTimeSeries(dir, "P")
N_lims = extrema(interior(N))
N_lims = Base.setindex(N_lims, 0.01, 1)
P_lims = extrema(interior(P))

nutrient_t(t) = interior(N[t])
phytoplankton_t(t) = interior(P[t])

vol_n = Observable(nutrient_t(1))
vol_p = Observable(phytoplankton_t(1))

fig = Figure(; size = (1200, 800))
volume_n = GLMakie.volume(fig[1, 1], 1 .. Lx, 1 .. Ly, -Lz .. 1, vol_n;
    colorrange = N_lims,
    colormap = Reverse(:bamako), transparency = true,
    axis = (;
        type = Axis3,
        perspectiveness = 0.5,
        azimuth = 1.275π,
        elevation = 0.57,
        aspect = (1, 1, 1),
        title="Nutrients",
    )
)
volume_p = GLMakie.volume(fig[1, 2], 1 .. Lx, 1 .. Ly, -Lz .. 1, vol_p;
    colorrange = P_lims,
    colormap = Reverse(:bamako), transparency = true,
    axis = (;
        type = Axis3,
        perspectiveness = 0.5,
        azimuth = 1.275π,
        elevation = 0.57,
        aspect = (1, 1, 1),
        title="Phytoplankton",
    )
)

color = GLMakie.Colorbar(fig[2, 1], label="Nutrient Concentration (mmol/m^3)", vertical = false, ticks = [N_lims[1], (N_lims[1] + N_lims[2]) / 2, N_lims[2]], limits=N_lims, colormap=Reverse(:bamako))
color = GLMakie.Colorbar(fig[2, 2], label="Phytoplankton Concentration (mmol/m^3)", vertical=false, ticks = [P_lims[1], (P_lims[1] + P_lims[2]) / 2, P_lims[2]], limits=P_lims, colormap=Reverse(:bamako))

slider = SliderGrid(fig[3, 1], (label = "t", range = 1:length(N), startvalue = 1))
on(slider.sliders[1].value) do t
        vol_n[] = nutrient_t(Int(t))
        vol_p[] = phytoplankton_t(Int(t))
end
colsize!(fig.layout, 1, Aspect(1, 1.0))
colsize!(fig.layout, 2, Aspect(1, 1.0))

wait(display(fig))