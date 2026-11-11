include("constants.jl")

uₛ = FieldTimeSeries(  string(data_dir, "surface.jld2") , "u")
T = FieldTimeSeries(string(data_dir, "profile.jld2"), "T")
N = FieldTimeSeries(string(data_dir, "profile.jld2"), "N")
P = FieldTimeSeries(string(data_dir, "profile.jld2"), "P")
file = jldopen(string(data_dir, "floes.jld2"), "r")

floePolys = file["poly"]
floeKeys = keys(floePolys)
xc, yc, zc = nodes(T)

# Output files can differ in length if the run stopped between writer flushes
nFrames = minimum(length, (uₛ.times, T.times, floeKeys))

n = Observable(nFrames)
uₛₙ = @lift uₛ[$n]
floesₙ = @lift floePolys[ floeKeys[$n] ]
tLabel = @lift @sprintf( "t = %.2f days",(uₛ.times[$n]/day))
Tₙ = @lift interior(mean(T[$n], dims=2), :, 1, :)
Nₙ = @lift interior(mean(N[$n], dims=2), :, 1, :)
Pₙ = @lift interior(mean(P[$n], dims=2), :, 1, :)
N_lims = extrema(interior(N))
P_lims = extrema(interior(P))
T_lims = extrema(interior(T))

N_lims = Base.setindex(N_lims, 0.01, 1)

fh = Figure( size=(1000,1500), fontsize=18 )

axis_kwargs = (xlabel = "x (m)", ylabel = "z (m)", width = 770, yticks = [-35, 0])

ax = Axis( fh[1,1], limits=(0,Lx,0,Ly), xlabel="x [m]", ylabel="y [m]" )
ax2 = Axis(fh[2, 1]; title = "Nutrients concentration (mmol N / m³)", axis_kwargs...)
ax3 = Axis(fh[3, 1]; title = "Phytoplankton concentration (mmol N / m³)", axis_kwargs...)

hm = heatmap!(ax, uₛₙ; colorrange=U.*(-1,1), colormap=Reverse(:RdBu) ) #(N²*Lz/2).+Δb.*(0.0,1.5)
hm2 = heatmap!(ax2, xc, zc, Nₙ, colorrange = N_lims, colormap = Reverse(:bamako), interpolate = true)
hm3 = heatmap!(ax3, xc, zc, Pₙ, colorrange = P_lims, colormap = Reverse(:bamako), interpolate = true)

poly!(ax, floesₙ; color=(:white,0.5), strokecolor=:black, strokewidth=0.5 )

Colorbar(fh[1,2], hm; label="u [m/s]" )
Colorbar(fh[2, 2], hm2, ticks = [N_lims[1], (N_lims[1] + N_lims[2]) / 2, N_lims[2]])
Colorbar(fh[3, 2], hm3, ticks = [P_lims[1], (P_lims[1] + P_lims[2]) / 2, P_lims[2]])

Label(fh[0,1],tLabel,tellwidth=tellheight=false )
rowsize!(fh.layout,1,Aspect(1,Ly/Lx) )
rowsize!(fh.layout, 2, Relative(0.1))
rowsize!(fh.layout, 3, Relative(0.1))
rowgap!(fh.layout, 0)

display(fh)

frames = 1:nFrames
CairoMakie.record(fh, string(output_dir, output_name), frames, framerate=24) do i
    n[] = i
end

close(file)