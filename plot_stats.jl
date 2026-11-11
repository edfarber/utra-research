include("constants.jl")
using Statistics
CairoMakie.activate!()

dir   = string(data_dir, "halved_delta/profile.jld2")
names = ("N", "P", "T")

fts = Dict(name => FieldTimeSeries(dir, name; backend = OnDisk()) for name in names)

times = fts["N"].times ./ day
Nt    = length(times)
_, _, zc = nodes(fts["N"])

function horizontal_stats(f, Nt)
    μ  = zeros(Nz, Nt)
    σ² = zeros(Nz, Nt)
    for n in 1:Nt
        c = interior(f[n])
        μ[:, n]  .= vec(mean(c, dims = (1, 2)))
        σ²[:, n] .= vec(var(c,  dims = (1, 2)))
    end
    return μ, σ²
end

stats = Dict(name => horizontal_stats(fts[name], Nt) for name in names)
labels = Dict("N" => "Nutrients (mmol N m⁻³)",
              "P" => "Phytoplankton (mmol N m⁻³)",
              "T" => "Temperature (°C)")
cmaps  = Dict("N" => Reverse(:bamako), "P" => Reverse(:bamako), "T" => :thermal)

fig1 = Figure(size = (1300, 1000), fontsize = 16)

for (i, name) in enumerate(names)
    μ, σ² = stats[name]

    axμ = Axis(fig1[i, 1]; title = "Horizontal mean: " * labels[name],
               xlabel = "t (days)", ylabel = "z (m)")
    hmμ = heatmap!(axμ, times, zc, permutedims(μ); colormap = cmaps[name])
    Colorbar(fig1[i, 2], hmμ)

    axσ = Axis(fig1[i, 3]; title = "Horizontal variance: " * name,
               xlabel = "t (days)", ylabel = "z (m)")
    hmσ = heatmap!(axσ, times, zc, permutedims(σ²); colormap = :viridis,
                   colorrange = (0, max(maximum(σ²), eps())))
    Colorbar(fig1[i, 4], hmσ)
end

save(string(output_dir, "depth_profile_mean_variance.png"), fig1)


depths = (-2.5, -20.0, -50.0) 
ks     = [argmin(abs.(zc .- z0)) for z0 in depths]

fig2 = Figure(size = (1200, 1000), fontsize = 16)

for (i, name) in enumerate(names)
    μ, σ² = stats[name]

    axμ = Axis(fig2[i, 1]; title = "Mean: " * labels[name], xlabel = "t (days)")
    axσ = Axis(fig2[i, 2]; title = "Variance: " * name,     xlabel = "t (days)")

    for k in ks
        lbl = @sprintf("z = %.1f m", zc[k])
        lines!(axμ, times, μ[k, :];  label = lbl)
        lines!(axσ, times, σ²[k, :]; label = lbl)
    end
    lines!(axμ, times, vec(mean(μ, dims = 1));
           color = :black, linestyle = :dash, label = "column mean")

    i == 1 && Legend(fig2[1, 3], axμ)
end

save(string(output_dir, "timeseries_mean_variance.png"), fig2)

display(fig1)
display(fig2)