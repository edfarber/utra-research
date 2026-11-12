using JLD2
using Subzero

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
            rm(path)
        end
    end

    mv(parts[1], target)
    return nothing
end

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
