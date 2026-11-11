# Joins the sim's daily output files (<name>_part1.jld2, <name>_part2.jld2, ...) into a single
# <name>.jld2 for surface, profile and floes, so the plotting scripts can keep reading one file.
#
# The sim calls this at the end of a run. If a run stopped early (time limit, NaN check),
# run it by hand on that run's data directory:
#
#   julia --project=. merge_parts.jl ./data/nonlinear_eos/baseline/
#
# Part 1 already holds the grid and the field metadata, so only the time series entries
# (timeseries/<field>/<iteration>) of the later parts are copied into it. Those are plain
# numbers and arrays, so no Oceananigans types have to be loaded to copy them.
using JLD2
using Subzero   # so the floe polygons are read back as their real types, not reconstructed ones

function part_paths(dir, name)
    pattern = Regex("^" * name * "_part(\\d+)\\.jld2\$")
    parts = [(parse(Int, m[1]), joinpath(dir, f)) for f in readdir(dir)
             for m in (match(pattern, f),) if m !== nothing]
    return last.(sort(parts))
end

function merge_parts(dir, name)
    parts = part_paths(dir, name)
    isempty(parts) && return nothing
    target = joinpath(dir, name * ".jld2")
    isfile(target) && error("$target already exists; move it away before merging the parts")

    println("Merging $(length(parts)) parts into $target")
    jldopen(parts[1], "r+") do dest
        for path in parts[2:end]
            jldopen(path, "r") do src
                for field in keys(src["timeseries"])
                    group = src["timeseries/$field"]
                    for key in keys(group)
                        key == "serialized" && continue   # metadata, already in part 1
                        entry = "timeseries/$field/$key"
                        haskey(dest, entry) || (dest[entry] = group[key])
                    end
                end
            end
            # [ removed as soon as it's copied, so the merge needs little extra disk space;
            #   if the merge is interrupted, rerunning it picks up where it stopped ]
            rm(path)
        end
    end

    mv(parts[1], target)
    return nothing
end

# Floe output (written by the sim's writeFloes) has one group per field, <field>/<tstep>.
function merge_floe_parts(dir)
    parts = part_paths(dir, "floes")
    isempty(parts) && return nothing
    target = joinpath(dir, "floes.jld2")
    isfile(target) && error("$target already exists; move it away before merging the parts")

    println("Merging $(length(parts)) parts into $target")
    jldopen(parts[1], "r+") do dest
        for path in parts[2:end]
            jldopen(path, "r") do src
                for field in keys(src), key in keys(src[field])
                    entry = "$field/$key"
                    haskey(dest, entry) || (dest[entry] = src[entry])
                end
            end
            rm(path)
        end
    end

    mv(parts[1], target)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    dir = isempty(ARGS) ? "./data/" : ARGS[1]
    merge_parts(dir, "surface")
    merge_parts(dir, "profile")
    merge_floe_parts(dir)
end
