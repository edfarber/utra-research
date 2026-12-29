include("constants.jl")
CairoMakie.activate!()

const baseline   = args["baseline"]
const references = [baseline, "still_blobs"]

const reference_overrides = Dict("shading_still" => "still_uniform")

# Runs drawn dashed and on top of the others, because they lie exactly under another run
# (shading_moving and shading_still are the same with no shading, apart from KE).
const dashed_runs = ["shading_moving"]

# What each run changes relative to the baseline (currents on, ice shading on, ice and ocean
# coupled, no wind, uniform P layer), shown in the legends. Runs not listed show their name only.
const descriptions = Dict(
    "still_uniform"      => "no currents",
    "still_blobs"        => "P in blobs, no currents",
    "moving_blobs"       => "P in blobs",
    "shading_still"      => "no shading, no currents",
    "shading_moving"     => "no shading",
    "uncoupled_and_wind" => "uncoupled, 2.5 m/s wind",
    "coupled_and_wind"   => "2.5 m/s wind",
    "baseline_vortex"    => "strong initial vortex in v")

function run_label(run)
    is_baseline(run) && return "$run (baseline)"
    d = get(descriptions, basename(run), nothing)
    return isnothing(d) ? run : "$run: $d"
end

# Related runs plotted together, one fingerprint_<group>.png each, always with the baseline added.
# Names are matched within each experiment folder of data_dir (e.g. "baseline" → "nonlinear_eos/baseline").
const groups = ["blobs"   => ["still_blobs", "moving_blobs"],
                "uniform" => ["still_uniform"],
                "shading" => ["still_uniform", "shading_still", "shading_moving"],
                "wind"    => ["uncoupled_and_wind", "coupled_and_wind"],
                "vortex"  => ["baseline_vortex"]]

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

# Horizontal variance of w at every w level (cell faces, top and bottom included) and output time:
# returns the face depths and an (Nz + 1) × Nt matrix, or (nothing, nothing) for runs whose
# profile.jld2 predates w being written.
function w_variance(run, Nt)
    file = joinpath(data_dir, run, "profile.jld2")
    if !jldopen(f -> haskey(f, "timeseries/w"), file)
        @warn "$run has no w in profile.jld2; left out of the w variance plots"
        return nothing, nothing
    end
    w = load_run(run, "w"; boundary_conditions = nothing)
    zw = collect(Float64, nodes(w)[3])
    Nt = min(Nt, length(w.times))
    w_var = zeros(length(zw), Nt)
    for n in 1:Nt
        w_var[:, n] .= vec(var(snapshot(w, n), dims = (1, 2)))
    end
    return zw, w_var
end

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
    zw, w_var = w_variance(run, Nt)
    t = P.times ./ day
    series = (; t, P₀ = P̄[1], P = P̄ ./ P̄[1], excess = (P̄ .- P_bg) ./ (P̄[1] - P_bg),
              N = N̄ ./ N̄[1], patchiness, KE = KE ./ 1e9,   # [ KE plotted in GJ ]
              zw, w_var)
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

is_baseline(run) = basename(run) == baseline
is_dashed(run)   = basename(run) in dashed_runs

# Line style of each run, fixed across all figures so a run looks the same in every plot.
# The baseline is a thick black line; the other runs take colors in order.
function run_styles(runs)
    others = sort(filter(!is_baseline, runs))
    styles = Dict{String, Any}(run => (color = color(i),
                                       linestyle = is_dashed(run) ? :dash : linestyle(i),
                                       linewidth = is_dashed(run) ? 3 : 2)
                               for (i, run) in enumerate(others))
    for run in filter(is_baseline, runs)
        styles[run] = (color = :black, linestyle = :solid, linewidth = 3)
    end
    return styles
end

# Baseline first, then the others in a fixed order, so legends read the same in every figure.
# Dashed runs go last, so they are drawn on top of the run they hide under.
function plot_order(runs)
    others = sort(filter(!is_baseline, runs))
    return [sort(filter(is_baseline, runs)); filter(!is_dashed, others); filter(is_dashed, others)]
end

const fields = (:P, :excess, :N, :patchiness, :KE)

# Axis limits of each panel over all runs, shared by every fingerprint figure.
# [ padded by 5% of the range ]
function shared_limits(runs, series)
    tmin = minimum(series[r].t[1] for r in runs)
    tmax = maximum(series[r].t[end] for r in runs)
    ylims = Dict{Symbol, Tuple{Float64, Float64}}()
    for field in fields
        lo = minimum(minimum(getproperty(series[r], field)) for r in runs)
        hi = maximum(maximum(getproperty(series[r], field)) for r in runs)
        pad = hi > lo ? 0.05 * (hi - lo) : max(abs(hi), 1) * 0.05
        ylims[field] = (lo - pad, hi + pad)
    end
    return (; t = (tmin, tmax), ylims)
end

function plot_fingerprints(runs, series, path, styles, limits)
    fig = Figure(size = (1600, 1400), fontsize = 16)

    # [ every panel takes one cell of the same size, so the time axes line up ]
    axes = (Axis(fig[1, 1]; title = "Growth: P / P₀", ylabel = "P / P₀"),
            Axis(fig[1, 2]; title = "Growth above background: (P - P_bg) / (P₀ - P_bg)",
                 ylabel = "excess P / excess P₀"),
            Axis(fig[2, 1]; title = "Nutrient use: N / N₀", ylabel = "N / N₀"),
            Axis(fig[2, 2]; title = "Patchiness of P: Σσ / Σμ", ylabel = "coefficient of variation"),
            Axis(fig[3, 1]; title = "Kinetic energy: ½ ρₒ ∫ (u² + v²) dV", ylabel = "KE (GJ)"))

    for (ax, field) in zip(axes, fields)
        ax.xlabel = "t (days)"
        limits!(ax, limits.t..., limits.ylims[field]...)
    end
    for run in plot_order(runs), (ax, field) in zip(axes, fields)
        lines!(ax, series[run].t, getproperty(series[run], field); styles[run]..., label = run_label(run))
    end
    Legend(fig[3, 2], axes[1]; framevisible = false, tellwidth = false, tellheight = false,
           labelsize = 20, patchsize = (40, 20))

    save(path, fig)
    return fig
end

# [ every group figure uses the axis limits of all runs (`limits`, `diff_limits`), so a line at
#   the same height means the same value in every figure ]
function plot_groups(runs, series, styles, limits, diff_limits, w_limits)
    for exp in unique(experiment.(runs)), (group, names) in groups
        base = in_experiment(exp, baseline)
        base in runs || @warn "baseline $base not found; fingerprint_$group plot for $(repr(exp)) is without it"
        members = filter(in(runs), unique([base; in_experiment.(exp, names)]))
        length(members) < 2 && continue
        tag = isempty(exp) ? group : "$(replace(exp, "/" => "_"))_$group"
        plot_fingerprints(members, series, string(output_dir, "fingerprint_$tag.png"), styles, limits)
        plot_differences(members, series, styles, string(output_dir, "fingerprint_diff_$tag.png"), diff_limits)
        plot_w_variance(members, series, string(output_dir, "w_variance_$tag.png"), w_limits)
    end
end

# Reference run in the same experiment with the same initial P as `run` (nothing if there is none)
function reference_for(run, series)
    override = get(reference_overrides, basename(run), nothing)
    if !isnothing(override)
        ref = in_experiment(experiment(run), override)
        haskey(series, ref) && return ref
        @warn "reference $ref for $run not found; using the default reference"
    end
    candidates = in_experiment.(experiment(run), references)
    i = findfirst(r -> haskey(series, r) && isapprox(series[r].P₀, series[run].P₀; rtol = 1e-3), candidates)
    return isnothing(i) ? nothing : candidates[i]
end

const diff_fields = (:P, :N, :patchiness, :KE)

# `run` minus its reference over their common times, or nothing if `run` has no other reference.
# P and N as % differences of the ratio; patchiness and KE as plain differences (the still
# reference runs have no kinetic energy, so a ratio would blow up).
function difference(run, series)
    ref = reference_for(run, series)
    (isnothing(ref) || ref == run) && return nothing
    s, r = series[run], series[ref]
    n = min(length(s.t), length(r.t))
    return (; ref, t = s.t[1:n],
              P = 100 .* (s.P[1:n] ./ r.P[1:n] .- 1),
              N = 100 .* (s.N[1:n] ./ r.N[1:n] .- 1),
              patchiness = s.patchiness[1:n] .- r.patchiness[1:n],
              KE = s.KE[1:n] .- r.KE[1:n])
end

# Axis limits of the difference panels over all runs, shared by every difference figure.
# [ always include zero, the reference line; padded by 5% of the range ]
function difference_limits(runs, series)
    ds = filter(!isnothing, [difference(r, series) for r in runs])
    tmin = minimum(series[r].t[1] for r in runs)
    tmax = maximum(series[r].t[end] for r in runs)
    ylims = Dict{Symbol, Tuple{Float64, Float64}}()
    for field in diff_fields
        lo = minimum([0.0; [minimum(getproperty(d, field)) for d in ds]])
        hi = maximum([0.0; [maximum(getproperty(d, field)) for d in ds]])
        pad = hi > lo ? 0.05 * (hi - lo) : 1.0
        ylims[field] = (lo - pad, hi + pad)
    end
    return (; t = (tmin, tmax), ylims)
end

# Each run minus its reference, one line per run. `runs` is all runs (fingerprint_diff.png) or one
# set of experiments (fingerprint_diff_<group>.png).
function plot_differences(runs, series, styles, path, limits)
    fig = Figure(size = (1600, 1150), fontsize = 16)

    axes = (Axis(fig[1, 1]; title = "P relative to reference", ylabel = "(P / P_ref) - 1 (%)"),
            Axis(fig[1, 2]; title = "N relative to reference", ylabel = "(N / N_ref) - 1 (%)"),
            Axis(fig[2, 1]; title = "Patchiness relative to reference", ylabel = "CV - CV_ref"),
            Axis(fig[2, 2]; title = "Kinetic energy relative to reference", ylabel = "KE - KE_ref (GJ)"))

    for (ax, field) in zip(axes, diff_fields)
        ax.xlabel = "t (days)"
        limits!(ax, limits.t..., limits.ylims[field]...)
        hlines!(ax, 0; color = :black, linewidth = 3, label = "reference (zero difference)")
    end
    drawn = false
    for run in plot_order(runs)
        d = difference(run, series)
        isnothing(d) && continue
        desc = get(descriptions, basename(run), nothing)
        label = "$run − $(d.ref)" * (isnothing(desc) ? "" : "  ($desc)")
        for (ax, field) in zip(axes, diff_fields)
            lines!(ax, d.t, getproperty(d, field); styles[run]..., label)
        end
        drawn = true
    end
    drawn || return nothing   # [ nothing in this set has a reference other than itself ]
    Legend(fig[3, 1:2], axes[1]; framevisible = false, orientation = :horizontal, nbanks = 2,
           tellheight = true, labelsize = 18, patchsize = (40, 20))

    save(path, fig)
    return fig
end

has_w(run, series) = hasproperty(series[run], :w_var) && !isnothing(series[run].w_var)

# Color range of the w variance panels over all runs, shared by every w variance figure.
function w_variance_limits(runs, series)
    wruns = filter(r -> has_w(r, series), runs)
    isempty(wruns) && return nothing
    # [ w spikes in the first hour as the model adjusts, so a linear scale hides everything after;
    #   a log scale from the 1st percentile of nonzero values keeps the later structure visible ]
    hi = max(maximum(maximum(series[r].w_var) for r in wruns), eps())
    nonzero = filter(>(0), reduce(vcat, vec(series[r].w_var) for r in wruns))
    lo = isempty(nonzero) ? hi * 1e-6 : clamp(quantile(nonzero, 0.01), hi * 1e-12, hi / 10)
    return (; t = (minimum(series[r].t[1] for r in runs), maximum(series[r].t[end] for r in runs)),
              z = (minimum(minimum(series[r].zw) for r in wruns), 0.0),
              colorrange = (lo, hi))
end

# Horizontal variance of w with depth over time, one heatmap per run in the same order as the
# legends of the other figures. `runs` is all runs (w_variance.png) or one set of experiments
# (w_variance_<group>.png); all figures share `limits`, so a color means the same in each.
function plot_w_variance(runs, series, path, limits)
    wruns = filter(r -> has_w(r, series), plot_order(runs))
    (isempty(wruns) || isnothing(limits)) && return nothing
    ncols = length(wruns) == 1 ? 1 : 2
    nrows = cld(length(wruns), ncols)
    fig = Figure(size = (800 * ncols + 150, 330 * nrows + 80), fontsize = 16)

    local hm
    for (i, run) in enumerate(wruns)
        row, col = fldmod1(i, ncols)
        s = series[run]
        nt = size(s.w_var, 2)
        ax = Axis(fig[row, col]; title = run_label(run), xlabel = "t (days)", ylabel = "z (m)")
        hm = heatmap!(ax, s.t[1:nt], s.zw, permutedims(max.(s.w_var, limits.colorrange[1]));
                      colormap = :viridis, colorrange = limits.colorrange, colorscale = log10)
        limits!(ax, limits.t..., limits.z...)
    end
    Colorbar(fig[1:nrows, ncols + 1], hm; label = "horizontal variance of w (m² s⁻²)")
    Label(fig[0, 1:ncols], "Vertical velocity variance: var_xy(w)"; fontsize = 22, font = :bold)

    save(path, fig)
    return fig
end

# [ reading every run's profile.jld2 is the slow part, so the time series are cached; with
#   --from-cache only the plots are redrawn (copy the cache anywhere to replot without the data) ]
const series_cache = string(output_dir, "fingerprint_series.jld2")
if args["from-cache"]
    isfile(series_cache) || error("$series_cache not found; run compare_runs.jl once without --from-cache")
    results = JLD2.load(series_cache, "results")
    runs    = sort(collect(keys(results)))
else
    runs    = find_runs(data_dir)
    results = Dict(run => fingerprint(run) for run in runs)
    jldsave(series_cache; results)
end
series  = Dict(run => results[run][1] for run in runs)
scalars = Dict(run => results[run][2] for run in runs)

print_fingerprints(runs, scalars)
write_fingerprints(string(output_dir, "fingerprint.csv"), runs, scalars)
styles  = run_styles(runs)
limits      = shared_limits(runs, series)
diff_limits = difference_limits(runs, series)
w_limits    = w_variance_limits(runs, series)
isnothing(w_limits) && @warn "no run has w variance (cache from before it was added? rerun without --from-cache)"

any(is_baseline, runs) || @warn "no run named $(repr(baseline)) in $data_dir; pass the baseline run's name with --baseline"
plot_fingerprints(runs, series, string(output_dir, "fingerprint.png"), styles, limits)
plot_groups(runs, series, styles, limits, diff_limits, w_limits)
plot_differences(runs, series, styles, string(output_dir, "fingerprint_diff.png"), diff_limits)
plot_w_variance(runs, series, string(output_dir, "w_variance.png"), w_limits)
