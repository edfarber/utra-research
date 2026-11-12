include("constants.jl")
CairoMakie.activate!()

# Fingerprint of the phytoplankton/nutrient dynamics of every run in data_dir.
# Each run is described on its own, with no reference run, by three attributes:
#   growth     : mean net specific growth rate of domain-mean P, (ln P_end - ln P₀) / Δt
#   drawdown   : fraction of domain-mean N used, (N₀ - N_end) / N₀
#   patchiness : horizontal coefficient of variation of P, Σₖ σₖ / Σₖ μₖ over levels k, time mean
#   KE         : kinetic energy of the ocean, ½ ρₒ ∫ (u² + v²) dV, time mean. The density and the
#                volume are fixed, so this changes only with the velocities. w is not written to
#                profile.jld2 and is left out; it is small next to u and v here.
# The grid is uniform, so domain means stand in for domain totals.
#
# Runs started with different amounts of P (e.g. blobs vs. a full layer) are compared through
# P normalized by its initial inventory:
#   excess     : P above the uniform background P_bg, relative to its initial value,
#                (P̄_end - P_bg) / (P̄₀ - P_bg). The background is ~40% of P̄₀ in the blob runs
#                but ~7% in the layer runs, so P / P₀ alone mixes the two.
#
# Runs that differ only slightly (e.g. baseline vs. still_uniform) sit on top of each other in the
# fingerprint plot, so each run is also plotted as its difference from the reference run that
# started from the same P̄₀ (fingerprint_diff.png).
const references = ["baseline", "still_blobs"]

# Related runs plotted together, one fingerprint_<group>.png each. Names are matched within each
# experiment folder of data_dir (e.g. "baseline" → "nonlinear_eos/baseline").
const groups = ["blobs"   => ["still_blobs", "moving_blobs"],
                "uniform" => ["baseline", "still_uniform"],
                "shading" => ["baseline", "shading_still", "shading_moving"],
                "wind"    => ["baseline", "uncoupled_and_wind", "coupled_and_wind"]]

experiment(run) = dirname(run)
in_experiment(exp, name) = isempty(exp) ? name : "$exp/$name"

function find_runs(root)
    runs = String[]
    for (dir, _, files) in walkdir(root)
        "profile.jld2" in files && push!(runs, replace(relpath(dir, root), "\\" => "/"))
    end
    return runs
end

load_run(run, name; kw...) = FieldTimeSeries(joinpath(data_dir, run, "profile.jld2"), name; backend = OnDisk(), kw...)

snapshot(f, n) = Array{Float64}(interior(f[n]))

function fingerprint(run)
    P, N = load_run(run, "P"), load_run(run, "N")
    # [ the saved boundary conditions of u and v hold the surface stress, which can't be rebuilt
    #   from the file; only interiors are used here, so load them without boundary conditions ]
    u, v = load_run(run, "u"; boundary_conditions = nothing), load_run(run, "v"; boundary_conditions = nothing)
    Nt = length(P.times)

    P̄, N̄, patchiness, KE = zeros(Nt), zeros(Nt), zeros(Nt), zeros(Nt)
    for n in 1:Nt
        p = snapshot(P, n)
        μ = vec(mean(p, dims = (1, 2)))
        σ = vec(std(p, dims = (1, 2)))
        P̄[n]          = mean(μ)
        N̄[n]          = mean(snapshot(N, n))
        patchiness[n] = sum(σ) / sum(μ)
        # [ u and v live on cell faces, so their arrays can differ in size; on the uniform grid
        #   the mean of each over its own points times the volume gives its integral ]
        KE[n]         = ρₒ / 2 * Lx * Ly * Lz * (mean(abs2, snapshot(u, n)) + mean(abs2, snapshot(v, n)))
    end

    t = P.times ./ day
    series = (; t, P₀ = P̄[1], P = P̄ ./ P̄[1], excess = (P̄ .- P_bg) ./ (P̄[1] - P_bg),
              N = N̄ ./ N̄[1], patchiness, KE)
    scalars = (growth     = log(P̄[end] / P̄[1]) / (t[end] - t[1]),
               excess     = series.excess[end],
               drawdown   = 1 - N̄[end] / N̄[1],
               patchiness = mean(patchiness),
               KE         = mean(KE))
    return series, scalars
end

function print_fingerprints(runs, scalars)
    @printf("\n%-45s %14s %10s %10s %11s %12s\n",
            "run", "growth (d⁻¹)", "excess", "drawdown", "patchiness", "KE (J)")
    for run in runs
        s = scalars[run]
        @printf("%-45s %14.4f %10.4f %10.4f %11.4f %12.4e\n",
                run, s.growth, s.excess, s.drawdown, s.patchiness, s.KE)
    end
end

function write_fingerprints(path, runs, scalars)
    open(path, "w") do io
        println(io, "run,growth_per_day,excess_ratio,drawdown,patchiness,kinetic_energy_J")
        for run in runs
            s = scalars[run]
            @printf(io, "%s,%.6f,%.6f,%.6f,%.6f,%.6e\n",
                    run, s.growth, s.excess, s.drawdown, s.patchiness, s.KE)
        end
    end
end

const colors = Makie.wong_colors()
color(i)     = colors[mod1(i, length(colors))]
linestyle(i) = (:solid, :dash, :dot)[mod1(cld(i, length(colors)), 3)]

function plot_fingerprints(runs, series, path)
    fig = Figure(size = (1600, 1400), fontsize = 16)

    # [ log scale so exponential growth/decay is a straight line, but with plain-number ticks:
    #   P / P₀ spans less than a decade, where log ticks read as 10^-0.1, 10^-0.2, ... ]
    axes = (Axis(fig[1, 1]; title = "Growth: P / P₀", ylabel = "P / P₀", yscale = log10,
                 yticks = WilkinsonTicks(6; k_min = 4)),
            Axis(fig[1, 2]; title = "Growth above background: (P - P_bg) / (P₀ - P_bg)",
                 ylabel = "excess P / excess P₀"),
            Axis(fig[2, 1]; title = "Nutrient use: N / N₀", ylabel = "N / N₀"),
            Axis(fig[2, 2]; title = "Patchiness of P: Σσ / Σμ", ylabel = "coefficient of variation"),
            Axis(fig[3, 1:2]; title = "Kinetic energy: ½ ρₒ ∫ (u² + v²) dV", ylabel = "KE (J)"))
    fields = (:P, :excess, :N, :patchiness, :KE)

    for ax in axes
        ax.xlabel = "t (days)"
    end
    for (i, run) in enumerate(runs), (ax, field) in zip(axes, fields)
        lines!(ax, series[run].t, getproperty(series[run], field);
               color = color(i), linestyle = linestyle(i), label = run)
    end
    Legend(fig[1:3, 3], axes[1]; framevisible = false)

    save(path, fig)
    return fig
end

function plot_groups(runs, series)
    for exp in unique(experiment.(runs)), (group, names) in groups
        members = filter(in(runs), in_experiment.(exp, names))
        length(members) < 2 && continue
        tag = isempty(exp) ? group : "$(replace(exp, "/" => "_"))_$group"
        plot_fingerprints(members, series, string(output_dir, "fingerprint_$tag.png"))
    end
end

# Reference run in the same experiment with the same initial P as `run` (nothing if there is none)
function reference_for(run, series)
    candidates = in_experiment.(experiment(run), references)
    i = findfirst(r -> haskey(series, r) && isapprox(series[r].P₀, series[run].P₀; rtol = 1e-3), candidates)
    return isnothing(i) ? nothing : candidates[i]
end

function plot_differences(runs, series)
    fig = Figure(size = (2600, 600), fontsize = 16)

    axes = (Axis(fig[1, 1]; title = "P relative to reference", ylabel = "(P / P_ref) - 1 (%)"),
            Axis(fig[1, 2]; title = "N relative to reference", ylabel = "(N / N_ref) - 1 (%)"),
            Axis(fig[1, 3]; title = "Patchiness relative to reference", ylabel = "CV - CV_ref"),
            # [ a difference, not a ratio: the still reference runs have no kinetic energy ]
            Axis(fig[1, 4]; title = "Kinetic energy relative to reference", ylabel = "KE - KE_ref (J)"))
    diffs = ((s, r) -> 100 .* (s.P ./ r.P .- 1),
             (s, r) -> 100 .* (s.N ./ r.N .- 1),
             (s, r) -> s.patchiness .- r.patchiness,
             (s, r) -> s.KE .- r.KE)

    for ax in axes
        ax.xlabel = "t (days)"
        hlines!(ax, 0; color = :black, linewidth = 1, label = "reference ($(join(references, " / ")))")
    end
    for (i, run) in enumerate(runs)
        ref = reference_for(run, series)
        (isnothing(ref) || ref == run) && continue
        s, r = series[run], series[ref]
        n = min(length(s.t), length(r.t))
        s, r = map(x -> x isa AbstractVector ? x[1:n] : x, s), map(x -> x isa AbstractVector ? x[1:n] : x, r)
        for (ax, diff) in zip(axes, diffs)
            lines!(ax, s.t, diff(s, r); color = color(i), linestyle = linestyle(i), linewidth = 2,
                   label = "$run − $ref")
        end
    end
    Legend(fig[1, 5], axes[1]; framevisible = false)

    save(string(output_dir, "fingerprint_diff.png"), fig)
    return fig
end

runs    = find_runs(data_dir)
results = Dict(run => fingerprint(run) for run in runs)
series  = Dict(run => results[run][1] for run in runs)
scalars = Dict(run => results[run][2] for run in runs)

print_fingerprints(runs, scalars)
write_fingerprints(string(output_dir, "fingerprint.csv"), runs, scalars)
plot_fingerprints(runs, series, string(output_dir, "fingerprint.png"))
plot_groups(runs, series)
plot_differences(runs, series)
