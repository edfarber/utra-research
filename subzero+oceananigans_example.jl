## SUBZERO + OCEANANIGANS COUPLED SIMULATION EXAMPLE
# S. Brenner, 2025
#
# This example is a channel model (periodic in x, bounded in y) for the purpose 
# of showing how SubZero and Oceananigans are coupled. The model is initialized 
# with a lateral shear flow, no Coriolis, and no T/S/buoyancy fields. Here, 
# Oceananigans is run with CPU architecture (so this can be simply tested on,  
# e.g., a personal laptop). Making use of Oceananigans GPU capabilities requires
# a few (fairly trivial) changes.
#
# Package versions used:  
#   Oceananigans v0.93.1
#   Subzero v0.1.0 `~/.julia/dev/Subzero`
# [ note that the more up-to-date versioins for both packages would be preferred 
#   and *should* work ]

################################################################################
## SETUP DOMAIN AND TIME CONSTANTS
################################################################################
include("constants.jl")

################################################################################
## SETUP OCEANANIGANS
################################################################################

# Setup grid
ocnGrid = RectilinearGrid(
    architecture,
    size = (Nx, Ny, Nz),
    x = (0,Lx),
    y = (0,Ly),
    z = (-Lz,0),
    topology = (Periodic, Bounded, Bounded)
)

# Setup boundary conditions
# [ initialize with empty Fields that will be populated during coupling ]
Qu = Field{Center, Center, Nothing}(ocnGrid) 
Qv = Field{Center, Center, Nothing}(ocnGrid)

# [ uncoupled: neither the ice nor the wind puts stress on the ocean, so Qu and Qv stay zero.
#   coupled: start from the open-water wind stress until the first coupling step replaces it ]
if coupled
    set!(Qu, τx)
    set!(Qv, τy)
end

@inline u_bottom_drag(x, y, t, u, v, Cd) = -Cd * u * sqrt(u^2 + v^2)
@inline v_bottom_drag(x, y, t, u, v, Cd) = -Cd * v * sqrt(u^2 + v^2)

u_drag_bc = FluxBoundaryCondition(u_bottom_drag, field_dependencies=(:u, :v), parameters=Cdb)
v_drag_bc = FluxBoundaryCondition(v_bottom_drag, field_dependencies=(:u, :v), parameters=Cdb)

u_bcs = FieldBoundaryConditions(top = FluxBoundaryCondition(Qu), bottom = u_drag_bc)
v_bcs = FieldBoundaryConditions(top = FluxBoundaryCondition(Qv), bottom = v_drag_bc)

using Oceananigans.Architectures: Adapt

struct IceShadedPAR{A, F} <: Function
    transmission :: A
    Δx :: F
    Δy :: F
end

Adapt.adapt_structure(to, s::IceShadedPAR) = IceShadedPAR(Adapt.adapt(to, s.transmission), s.Δx, s.Δy)

@inline function (s::IceShadedPAR)(x, y, t)
    i = clamp(unsafe_trunc(Int, x / s.Δx) + 1, 1, size(s.transmission, 1))
    j = clamp(unsafe_trunc(Int, y / s.Δy) + 1, 1, size(s.transmission, 2))
    @inbounds transmission = s.transmission[i, j]
    return transmission * PAR₀ * max(0, cos(t * π / 12hours))
end

ice_light = architecture isa GPU ? CUDA.ones(FT, Nx, Ny) : ones(FT, Nx, Ny)

surface_PAR = IceShadedPAR(ice_light, FT(Δx), FT(Δy))

# NPZD
npzd = NPZD(; grid = ocnGrid, scale_negatives=true,
              surface_photosynthetically_active_radiation = surface_PAR)

sig(z::FT, depth::Int) = 1 - (exp((z - depth) / smoothing) / (1 + exp((z - depth) / smoothing)))

# Create model
ocnModel = NonhydrostaticModel(;
    grid=ocnGrid,
    advection=WENO(; order=5),
    closure = VerticalScalarDiffusivity(ν=νᵥ), # momentum only; tracers keep κ = 0
    biogeochemistry = npzd,
    buoyancy = SeawaterBuoyancy(equation_of_state=TEOS10EquationOfState(), constant_temperature=-1.8), # nonlinear equation of state
    coriolis = FPlane(f=f),
    boundary_conditions = (; u=u_bcs, v=v_bcs ),
    tracers = (:N, :P, :Z, :D, :T, :S),
)

# Setup simulation
ocnSimulation = Oceananigans.Simulation(ocnModel, Δt=Δtₒ, stop_time=simTime ) 

# Add initial conditions

blob_rng = Xoshiro(1)
const blob_x = Tuple(rand(blob_rng, n_blobs) .* Lx)
const blob_y = Tuple(Ly/5 .+ rand(blob_rng, n_blobs) .* (3Ly/5)) 
dx_periodic(x, x₀) = (d = abs(x - x₀); min(d, Lx - d))

function blobs(x, y)
    s = zero(x)
    for i in 1:n_blobs
        r² = dx_periodic(x, blob_x[i])^2 + (y - blob_y[i])^2
        s += exp(-r² / r_blob^2)
    end
    return min(s, one(s))   # cap overlapping blobs at 1
end

ϵᵘ(x::FT,y::FT,z::FT) = 1e-3 * randn() # initial random guassian noise seed
uₒ(x::FT,y::FT,z::FT) = U * tanh( (y-Ly/2)/δ) + ϵᵘ(x,y,z) # U * tanh( (y-Ly/2)/δ) + ϵᵘ(x,y,z)
Nᵢ(x::FT,y::FT,z::FT) = N_intercept - N_smooth * exp(z / N_scale)
Sᵢ(x::FT,y::FT,z::FT) = S_intercept + S_smooth * exp(-z / S_scale)
Tᵢ(x::FT,y::FT,z::FT) = T_intercept * (-z - T_smooth)^2 - T_scale

if use_blobs
    Pᵢ(x::FT, y::FT, z::FT) = P_bg + P_max * blobs(x, y) * exp(-((z - z_P) / w_P)^2)
else
    Pᵢ(x::FT, y::FT, z::FT) = P_bg + P_max * exp(-((z - z_P) / w_P)^2)
end

# [ uₒ is a function, so it can't be reassigned; pick the initial u separately ]
u_init = still ? 0 : uₒ

set!(ocnModel; u=u_init, v=ϵᵘ, N=Nᵢ, P=Pᵢ, Z=0.2, S=Sᵢ, T=Tᵢ)

# Setup output diagnostics
# [ remove output left over from an earlier run in this directory, or the merge at the end
#   would mix it into this run's output ]
mkpath(data_dir)
for f in readdir(data_dir)
    occursin(r"^(surface|profile|floes)_part\d+\.jld2$|^floes\.jld2$", f) && rm(joinpath(data_dir, f))
end
u,v,w = ocnModel.velocities
PAR = ocnModel.biogeochemistry.light_attenuation.field
surfaceOutputs = (; u, v, PAR, ocnModel.tracers... )
ocnSimulation.output_writers[:top] = JLD2Writer(  ocnModel, surfaceOutputs;
                                                        filename = string(data_dir, "surface"),
                                                        schedule = TimeInterval(outputΔt),
                                                        file_splitting = TimeInterval(1day),
                                                        overwrite_existing = true,
                                                        indices = (:, :, ocnGrid.Nz) )

ocnSimulation.output_writers[:profile] = JLD2Writer(  ocnModel, surfaceOutputs;
                                                        filename = string(data_dir, "profile"),
                                                        schedule = TimeInterval(outputΔt),
                                                        file_splitting = TimeInterval(1day),
                                                        overwrite_existing = true,
                                                        indices = (:, :, :)  )


################################################################################
## SETUP SUBZERO
################################################################################


# Set up domain and grid
iceGrid = RegRectilinearGrid(; x0 = 0, xf = Lx, y0 = 0, yf = Ly, Δx = Δx, Δy = Δy)
nboundary = CollisionBoundary(North; grid=iceGrid)
sboundary = CollisionBoundary(South; grid=iceGrid)
eboundary = PeriodicBoundary(East; grid=iceGrid)
wboundary = PeriodicBoundary(West; grid=iceGrid)
domain = Domain(; north = nboundary, south = sboundary, east = eboundary, west = wboundary)

# Setup forcing
# [ initialize with `zero` values that will be populated during coupling ]
atmos = Atmos(; grid=iceGrid, u = windSpeedX, v = windSpeedY, temp = -1.8 )
ocean = Ocean(; grid=iceGrid, u = 0, v = 0, temp = -1.8 )

# Model options and parameters
my_consts = Constants(E=E, turnθ=0, f=f, Cd_io=Cio, ρo=ρₒ )
my_floe_settings = FloeSettings(
    subfloe_point_generator = SubGridPointsGenerator(FT; grid=iceGrid, npoint_per_cell=1), # 1 internal point per gridpoint
    min_floe_area = 1e4,
    maximum_ξ = 1
)
my_coupling_settings = CouplingSettings( two_way_coupling_on = coupled, ) # This tells Subzero to calculate ice-ocean stresses [ not needed when uncoupled ]
my_simp_settings = SimplificationSettings( smooth_vertices_on = false, )
my_coll_settings = CollisionSettings( collisions_on = true, floe_floe_max_overlap = 1.0, )

# Initialize floes
floe_array = initialize_floe_field(
    FT,
    250,    # Number of floes
    [0.85],  # Sea ice concentration
    domain,
    hmean,
    Δh;
    floe_settings = my_floe_settings,
)

# Create model
iceModel = Model(; grid=iceGrid, ocean=ocean, atmos=atmos, domain=domain, floes=floe_array)

# Setup output diagnostics
# initwriter = InitialStateOutputWriter(dir = "./", overwrite = true)
# [ floe output is written by `writeFloes` below, into one file per sim day; Subzero's own
#   writer reopens a single ever-growing file on every write, which got slower all run ]
writers = OutputWriters()

# Setup simulation
iceSimulation = Subzero.Simulation(
    model = iceModel,
    consts = my_consts,
    Δt = Int(Δtᵢ),
    nΔt = nΔtᵢ,
    verbose = true,
    writers = writers,
    floe_settings = my_floe_settings,
    coupling_settings = my_coupling_settings,
    simp_settings = my_simp_settings,
    collision_settings = my_coll_settings,
)


################################################################################
## SETUP COUPLING ROUTINES/CALLBACKS
################################################################################


# Velocities at gridcell centers
uᶜᶜᶜ = @at (Center, Center, Center) ocnModel.velocities.u
vᶜᶜᶜ = @at (Center, Center, Center) ocnModel.velocities.v
# "Surface" velocities at gridcell centers [actually at depth Δzₛ/2, as intended]
uᶜᶜˢ = Field( uᶜᶜᶜ, indices=(:, :, Nz) )
vᶜᶜˢ = Field( vᶜᶜᶜ, indices=(:, :, Nz) )

# Callback functions
function updateSurfaceFluxes(sim) 
    # Update values stored in the Qu and Qv fields
    # [ note, by convention, Oceananigans wants the opposite sign from Subzero ]
    # [ note, when running Oceananigans with GPUs, these need to be converted to CuArrays ]

    if architecture isa GPU
        temp_x = CUDA.CuArray(-iceSimulation.model.ocean.τx./ρₒ)
        temp_y = CUDA.CuArray(-iceSimulation.model.ocean.τy./ρₒ)
    else
        temp_x = -iceSimulation.model.ocean.τx./ρₒ
        temp_y = -iceSimulation.model.ocean.τy./ρₒ
    end

    Qu[0:Nx,0:Ny] .= temp_x # m² s⁻²
    Qv[0:Nx,0:Ny] .= temp_y  # m² s⁻²
    return nothing
end

function updateIceShading()
    shading || return nothing
    # [ si_frac is (Nx+1, Ny+1) on ice grid points; averaging each cell's four corners
    #   puts it at ocean cell centers ]
    sᵢ = iceSimulation.model.ocean.si_frac
    sᶜᶜ = @views (sᵢ[1:end-1, 1:end-1] .+ sᵢ[2:end, 1:end-1] .+ sᵢ[1:end-1, 2:end] .+ sᵢ[2:end, 2:end]) ./ 4
    copyto!(ice_light, 1 .- (1 - ice_transmission) .* clamp.(sᶜᶜ, 0, 1))
    return nothing
end

tstepnᵢ = 0 # current timestep number for sea ice
const ice_seconds = Ref(0.0)  # wall time spent in the ice model, for the progress report
const floe_write_seconds = Ref(0.0)  # part of ice_seconds spent writing floe output

# Floe output, in the same layout Subzero's FloeOutputWriter used (<field>/<tstep>), but split
# into floes_part1.jld2, floes_part2.jld2, ... one per sim day; merge_parts.jl joins them at the end.
# [ only the fields the plotting scripts use, to keep each write small ]
const floe_outputs = (:poly, :centroid, :u, :v, :height, :area)
function writeFloes(tstep)
    t0 = time()
    part = floor(Int, tstep * Δtᵢ / 1day) + 1
    # [ Subzero's writer saved the floes after adding the "ghost" copies of floes that cross the
    #   periodic east/west boundary, so videos draw both sides of a wrapped floe. Do the same, on a
    #   copy, so the model's own floe list is left exactly as Subzero expects it ]
    floes = deepcopy(iceSimulation.model.floes)
    Subzero.add_ghosts!(floes, iceSimulation.model.domain)
    jldopen(joinpath(data_dir, "floes_part$(part).jld2"), "a+") do file
        for name in floe_outputs
            file["$(name)/$(tstep)"] = getproperty(floes, name)
        end
    end
    floe_write_seconds[] += time() - t0
    return nothing
end
function runIceModel(sim)
    t0 = time()
    # Update sea ice forcing from ocean currents
    # [ uncoupled: the ice never sees the ocean currents; its ocean velocities stay at zero ]
    if coupled
        compute!(uᶜᶜˢ)
        compute!(vᶜᶜˢ)
        iceSimulation.model.ocean.u .= Array( uᶜᶜˢ[0:Nx, 0:Ny, Nz] ) # indexing from 0 adds a halo-point [this needs more discussion, later]
        iceSimulation.model.ocean.v .= Array( vᶜᶜˢ[0:Nx, 0:Ny, Nz] )
    end
    # Loop through the number of timesteps in the subcycle, running the model forward
    for _ in 1:subcyclenᵢ
        global tstepnᵢ
        # [ same timing as Subzero's writer: the state at the start of every outputnᵢ-th step ]
        tstepnᵢ % outputnᵢ == 0 && writeFloes(tstepnᵢ)
        Subzero.timestep_sim!( iceSimulation, tstepnᵢ )
        tstepnᵢ += 1
    end
    updateIceShading()
    ice_seconds[] += time() - t0
    return nothing
end

# Progress report, per interval rather than cumulative, so a slowdown shows up as a trend.
# [ println + flush, since @info lines from callbacks weren't reaching the Slurm log ]
const last_report = Ref((wall = time(), ice = 0.0, floe = 0.0, simtime = 0.0))
function reportProgress(sim)
    now = time()
    Δwall = now - last_report[].wall
    Δice = ice_seconds[] - last_report[].ice
    Δfloe = floe_write_seconds[] - last_report[].floe
    Δsim = time(sim) - last_report[].simtime
    floes = iceSimulation.model.floes
    nverts = sum(p -> Subzero.GI.npoint(Subzero.GI.getexterior(p)), floes.poly; init = 0)
    # [ total per output, adding up the daily _partN files ]
    totals = Dict{String, Float64}()
    for f in filter(f -> endswith(f, ".jld2"), readdir(data_dir))
        key = replace(f, r"_part\d+\.jld2$" => ".jld2")
        totals[key] = get(totals, key, 0.0) + filesize(joinpath(data_dir, f)) / 1e9
    end
    sizes = join(("$(k) $(round(v, digits = 2)) GB" for (k, v) in sort(collect(totals))), ", ")
    # [ Subzero and Oceananigans both export `prettytime`, so it has to be qualified ]
    @printf("[progress] sim %s | %.1f wall min per sim day | ice %.0f%% (floe writes %.0f%%) | floes %d, vertices %d | %s\n",
            Oceananigans.Utils.prettytime(sim), (Δwall / 60) / (Δsim / 1days), 100 * Δice / Δwall, 100 * Δfloe / Δwall,
            length(floes), nverts, sizes)
    flush(stdout)
    last_report[] = (wall = now, ice = ice_seconds[], floe = floe_write_seconds[], simtime = time(sim))
    return nothing
end

function checkNaN(sim)
    if any(isnan, interior(ocnSimulation.model.tracers.N))
        println("early stopping triggered")
        exit()
    end
end
# Add callbacks to ocean model
# [ Every ΔtCpl time interval, the ocean model will call the functions
#   `updateSurfaceFluxes` and `runIceModel`, which will update the variables being 
#   passed back and forth, then run SubZero. 
#   I have these set up as two seperate functions only due to some other 
#   modelling/coupling choices I was making in the research simulations I've 
#   been running---but they could be combined into a single function ]

if coupled
    add_callback!(ocnSimulation, updateSurfaceFluxes, TimeInterval(ΔtCpl))
end
add_callback!(ocnSimulation, runIceModel, TimeInterval(ΔtCpl))
add_callback!(ocnSimulation, checkNaN, TimeInterval(1hours))
add_callback!(ocnSimulation, reportProgress, TimeInterval(6hours))

################################################################################
## RUN
################################################################################

Oceananigans.run!(ocnSimulation)

# Join the daily output files back into surface.jld2 and profile.jld2 for the plotting scripts
include("merge_parts.jl")
merge_parts(data_dir, "surface")
merge_parts(data_dir, "profile")
merge_floe_parts(data_dir)