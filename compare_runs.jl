include("constants.jl")
using Statistics
CairoMakie.activate!()

# Fingerprint of the phytoplankton/nutrient dynamics of every run in data_dir.
# Each run is described on its own, with no reference run, by four attributes:
#   growth     : mean net specific growth rate of domain-mean P, (ln P_end - ln P₀) / Δt
#   drawdown   : fraction of domain-mean N used, (N₀ - N_end) / N₀
#   depth      : depth of P's center of mass, time mean
#   patchiness : horizontal coefficient of variation of P, Σₖ σₖ / Σₖ μₖ over levels k, time mean
# The grid is uniform, so domain means stand in for domain totals.

function find_runs(root)
    runs = String[]
    for (dir, _, files) in walkdir(root)
        "profile.jld2" in files && push!(runs, replace(relpath(dir, root), "\\" => "/"))
    end
    return runs
end

load_run(run, name) = FieldTimeSeries(joinpath(data_dir, run, "profile.jld2"), name; backend = OnDisk())

snapshot(f, n) = Array{Float64}(interior(f[n]))

function fingerprint(run)
    P, N = load_run(run, "P"), load_run(run, "N")
    _, _, zc = nodes(P)
    Nt = length(P.times)

    P̄, N̄, depth, patchiness = zeros(Nt), zeros(Nt), zeros(Nt), zeros(Nt)
    for n in 1:Nt
        p = snapshot(P, n)
        μ = vec(mean(p, dims = (1, 2)))
        σ = vec(std(p, dims = (1, 2)))
        P̄[n]          = mean(μ)
        N̄[n]          = mean(snapshot(N, n))
        depth[n]      = -sum(zc .* μ) / sum(μ)
        patchiness[n] = sum(σ) / sum(μ)
    end

    t = P.times ./ day
    series = (; t, P = P̄ ./ P̄[1], N = N̄ ./ N̄[1], depth, patchiness)
    scalars = (growth     = log(P̄[end] / P̄[1]) / (t[end] - t[1]),
               drawdown   = 1 - N̄[end] / N̄[1],
               depth      = mean(depth),
               patchiness = mean(patchiness))
    return series, scalars
end

function print_fingerprints(runs, scalars)
    @printf("\n%-45s %14s %10s %10s %11s\n", "run", "growth (d⁻¹)", "drawdown", "depth (m)", "patchiness")
    for run in runs
        s = scalars[run]
        @printf("%-45s %14.4f %10.4f %10.2f %11.4f\n", run, s.growth, s.drawdown, s.depth, s.patchiness)
    end
end

function write_fingerprints(path, runs, scalars)
    open(path, "w") do io
        println(io, "run,growth_per_day,drawdown,depth_m,patchiness")
        for run in runs
            s = scalars[run]
            @printf(io, "%s,%.6f,%.6f,%.4f,%.6f\n", run, s.growth, s.drawdown, s.depth, s.patchiness)
        end
    end
end

function plot_fingerprints(runs, series)
    fig = Figure(size = (1500, 1000), fontsize = 16)
    colors = Makie.wong_colors()
    color(i)     = colors[mod1(i, length(colors))]
    linestyle(i) = (:solid, :dash, :dot)[mod1(cld(i, length(colors)), 3)]

    axes = (Axis(fig[1, 1]; title = "Growth: P / P₀", ylabel = "P / P₀", yscale = log10),
            Axis(fig[1, 2]; title = "Nutrient use: N / N₀", ylabel = "N / N₀"),
            Axis(fig[2, 1]; title = "Vertical position: P center of mass", ylabel = "depth (m)",
                 yreversed = true),
            Axis(fig[2, 2]; title = "Patchiness of P: Σσ / Σμ", ylabel = "coefficient of variation"))
    fields = (:P, :N, :depth, :patchiness)

    for ax in axes
        ax.xlabel = "t (days)"
    end
    for (i, run) in enumerate(runs), (ax, field) in zip(axes, fields)
        lines!(ax, series[run].t, getproperty(series[run], field);
               color = color(i), linestyle = linestyle(i), label = run)
    end
    Legend(fig[1:2, 3], axes[1]; framevisible = false)

    save(string(output_dir, "fingerprint.png"), fig)
    return fig
end

runs    = find_runs(data_dir)
results = Dict(run => fingerprint(run) for run in runs)
series  = Dict(run => results[run][1] for run in runs)
scalars = Dict(run => results[run][2] for run in runs)

print_fingerprints(runs, scalars)
write_fingerprints(string(output_dir, "fingerprint.csv"), runs, scalars)
display(plot_fingerprints(runs, series))
