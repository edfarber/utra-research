include("constants.jl")
CairoMakie.activate!()

# Fingerprint of the phytoplankton/nutrient dynamics of every run in data_dir.
# Each run is described on its own, with no reference run, by four attributes:
#   growth     : mean net specific growth rate of domain-mean P, (ln P_end - ln P₀) / Δt
#   drawdown   : fraction of domain-mean N used, (N₀ - N_end) / N₀
#   depth      : depth of P's center of mass, time mean
#   patchiness : horizontal coefficient of variation of P, Σₖ σₖ / Σₖ μₖ over levels k, time mean
# The grid is uniform, so domain means stand in for domain totals.
#
# Runs started with different amounts of P (e.g. blobs vs. a full layer) are compared through
# quantities normalized by the initial inventory:
#   excess     : P above the uniform background P_bg, relative to its initial value,
#                (P̄_end - P_bg) / (P̄₀ - P_bg). The background is ~40% of P̄₀ in the blob runs
#                but ~7% in the layer runs, so P / P₀ alone mixes the two.
#   N_per_P₀   : nitrogen used per unit of initial P, (N̄₀ - N̄_end) / P̄₀ (both mmol N m⁻³)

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
    series = (; t, P = P̄ ./ P̄[1], excess = (P̄ .- P_bg) ./ (P̄[1] - P_bg),
              N = N̄ ./ N̄[1], N_per_P₀ = (N̄[1] .- N̄) ./ P̄[1], depth, patchiness)
    scalars = (growth     = log(P̄[end] / P̄[1]) / (t[end] - t[1]),
               excess     = series.excess[end],
               drawdown   = 1 - N̄[end] / N̄[1],
               N_per_P₀   = series.N_per_P₀[end],
               depth      = mean(depth),
               patchiness = mean(patchiness))
    return series, scalars
end

function print_fingerprints(runs, scalars)
    @printf("\n%-45s %14s %10s %10s %10s %10s %11s\n",
            "run", "growth (d⁻¹)", "excess", "drawdown", "N used/P₀", "depth (m)", "patchiness")
    for run in runs
        s = scalars[run]
        @printf("%-45s %14.4f %10.4f %10.4f %10.4f %10.2f %11.4f\n",
                run, s.growth, s.excess, s.drawdown, s.N_per_P₀, s.depth, s.patchiness)
    end
end

function write_fingerprints(path, runs, scalars)
    open(path, "w") do io
        println(io, "run,growth_per_day,excess_ratio,drawdown,N_used_per_P0,depth_m,patchiness")
        for run in runs
            s = scalars[run]
            @printf(io, "%s,%.6f,%.6f,%.6f,%.6f,%.4f,%.6f\n",
                    run, s.growth, s.excess, s.drawdown, s.N_per_P₀, s.depth, s.patchiness)
        end
    end
end

function plot_fingerprints(runs, series)
    fig = Figure(size = (2000, 1000), fontsize = 16)
    colors = Makie.wong_colors()
    color(i)     = colors[mod1(i, length(colors))]
    linestyle(i) = (:solid, :dash, :dot)[mod1(cld(i, length(colors)), 3)]

    axes = (Axis(fig[1, 1]; title = "Growth: P / P₀", ylabel = "P / P₀", yscale = log10),
            Axis(fig[1, 2]; title = "Growth above background: (P - P_bg) / (P₀ - P_bg)",
                 ylabel = "excess P / excess P₀"),
            Axis(fig[1, 3]; title = "Nutrient use: N / N₀", ylabel = "N / N₀"),
            Axis(fig[2, 1]; title = "Nutrient use per initial P: (N₀ - N) / P₀", ylabel = "N used / P₀"),
            Axis(fig[2, 2]; title = "Vertical position: P center of mass", ylabel = "depth (m)",
                 yreversed = true),
            Axis(fig[2, 3]; title = "Patchiness of P: Σσ / Σμ", ylabel = "coefficient of variation"))
    fields = (:P, :excess, :N, :N_per_P₀, :depth, :patchiness)

    for ax in axes
        ax.xlabel = "t (days)"
    end
    for (i, run) in enumerate(runs), (ax, field) in zip(axes, fields)
        lines!(ax, series[run].t, getproperty(series[run], field);
               color = color(i), linestyle = linestyle(i), label = run)
    end
    Legend(fig[1:2, 4], axes[1]; framevisible = false)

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
