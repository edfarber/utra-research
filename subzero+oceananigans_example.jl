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
## LOAD PACKAGES
################################################################################

using Oceananigans, OceanBioME
using Oceananigans.Units
using Subzero
using CairoMakie, GeoInterfaceMakie
using Printf
using JLD2
using CUDA

################################################################################
## SETUP DOMAIN AND TIME CONSTANTS
################################################################################

const FT = Float64

# Grid
const Δx = const Δy = 50meter
const Δz = 7meter
const Nx = 100 
const Ny = 100
const Nz = 10
const Lx = Nx*Δx 
const Ly = Ny*Δy
const Lz = Nz*Δz # 70 meters deep

# Time
const simTime = 7days
const Δtᵢ = 5seconds                # timestep for ice
const Δtₒ = 60seconds               # timestep for ice
const nΔtₒ = Int(simTime/Δtₒ)       # number of ocean timesteps in the simulation
const nΔtᵢ = Int(simTime/Δtᵢ)       # number of ice timesteps in the simulation
const ΔtCpl = 5minutes              # coupling frequency
const nΔtCpl = Int(simTime/ΔtCpl)   # number of coupling timesteps 
const subcyclenᵢ = Int(ΔtCpl/Δtᵢ)   # number of ice timesteps per coupling step
const subcyclenₒ = Int(ΔtCpl/Δtₒ)   # number of ocean timesteps per coupling step
const outputΔt = 10minutes          # output frequency timestep
const outputnᵢ =  Int(outputΔt/Δtᵢ) # output frequency number for ice

################################################################################
## DEFINE PHYSICAL PROPERTIES AND CONSTANTS
################################################################################

const f = 0       # Coriolis parameter (=0, no Coriolis)  
const E = 1e3     # Young's modulus  
const hmean = 0.5 # mean sea ice thickness
const Δh = 0.1    # sea ice thickness variability
const Cio = 3e-3  # ice-ocean drag coefficient
const ρₒ = 1030   # ocean density


################################################################################
## SETUP OCEANANIGANS
################################################################################

# Setup grid
ocnGrid = RectilinearGrid(
    GPU(),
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
u_bcs = FieldBoundaryConditions(top = FluxBoundaryCondition(Qu), ) 
v_bcs = FieldBoundaryConditions(top = FluxBoundaryCondition(Qv), )

# NPZD
#negativity_protection = ScaleNegativeTracers((:P, :Z, :N)) # to prevent numerical error, conserves mass
npzd = NPZD(; grid = ocnGrid)

# Create model
ocnModel = NonhydrostaticModel(;
    grid = ocnGrid,
    biogeochemistry = npzd,
    coriolis = FPlane(f=f),
    boundary_conditions = (; u=u_bcs, v=v_bcs ),
)

# Setup simulation
ocnSimulation = Oceananigans.Simulation(ocnModel, Δt=Δtₒ, stop_time=simTime )  

# Add initial conditions

ϵᵘ(x,y,z) = 1e-3 * randn() # initial random guassian noise seed
U = 0.1
δ = 0.5kilometer
uₒ(x,y,z) = U * tanh( (y-Ly/2)/δ) + ϵᵘ(x,y,z)
nₒ(x,y,z) = 0.01 + abs(ϵᵘ(x,y,z)) # so we don't have negative phyto / nutrient values 

set!(ocnModel; u=uₒ, v=ϵᵘ, N = nₒ, P = nₒ, Z = nₒ, T =-1.8)


# Setup output diagnostics
u,v,w = ocnModel.velocities
surfaceOutputs = (; u, v, ocnModel.tracers... ) 
ocnSimulation.output_writers[:top] = JLD2Writer(  ocnModel, surfaceOutputs;
                                                        filename = "surface",
                                                        schedule = TimeInterval(outputΔt),
                                                        overwrite_existing = true,
                                                        indices = (:, :, ocnGrid.Nz) )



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
atmos = Atmos(; grid=iceGrid, u = 0, v = 0, temp = -1.8 )
ocean = Ocean(; grid=iceGrid, u = 0, v = 0, temp = -1.8 )

# Model options and parameters
my_consts = Constants(E=E, turnθ=0, f=f, Cd_io=Cio, ρo=ρₒ )
my_floe_settings = FloeSettings(
    subfloe_point_generator = SubGridPointsGenerator(FT; grid=iceGrid, npoint_per_cell=1), # 1 internal point per gridpoint
    min_floe_area = 1e4,
    maximum_ξ = 1
)
my_coupling_settings = CouplingSettings( two_way_coupling_on = true, ) # This tells Subzero to calculate ice-ocean stresses
my_simp_settings = SimplificationSettings( smooth_vertices_on = false, )
my_coll_settings = CollisionSettings( collisions_on = true, floe_floe_max_overlap = 0.25, )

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
floewriter = FloeOutputWriter(outputnᵢ, dir = "./", overwrite = true)
writers = OutputWriters(floewriter)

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

    temp_x = CUDA.CuArray(-iceSimulation.model.ocean.τx./ρₒ)
    temp_y = CUDA.CuArray(-iceSimulation.model.ocean.τy./ρₒ)

    Qu[0:Nx,0:Ny] .= temp_x # m² s⁻²
    Qv[0:Nx,0:Ny] .= temp_y  # m² s⁻²
    return nothing
end

tstepnᵢ = 0 # current timestep number for sea ice
function runIceModel(sim)
    # Update ocean velocities
    compute!(uᶜᶜˢ)
    compute!(vᶜᶜˢ)
    # Update sea ice forcing from ocean currents
    iceSimulation.model.ocean.u .= Array( uᶜᶜˢ[0:Nx, 0:Ny, Nz] ) # indexing from 0 adds a halo-point [this needs more discussion, later]
    iceSimulation.model.ocean.v .= Array( vᶜᶜˢ[0:Nx, 0:Ny, Nz] )
    # Loop through the number of timesteps in the subcycle, running the model forward
    for _ in 1:subcyclenᵢ
        global tstepnᵢ
        Subzero.timestep_sim!( iceSimulation, tstepnᵢ )
        tstepnᵢ += 1
    end    
    return nothing    
end

# Add callbacks to ocean model
# [ Every ΔtCpl time interval, the ocean model will call the functions
#   `updateSurfaceFluxes` and `runIceModel`, which will update the variables being 
#   passed back and forth, then run SubZero. 
#   I have these set up as two seperate functions only due to some other 
#   modelling/coupling choices I was making in the research simulations I've 
#   been running---but they could be combined into a single function ]
add_callback!(ocnSimulation, updateSurfaceFluxes, TimeInterval(ΔtCpl))
add_callback!(ocnSimulation, runIceModel, TimeInterval(ΔtCpl))

################################################################################
## RUN
################################################################################

Oceananigans.run!(ocnSimulation)    

################################################################################
## EXAMPLE PLOTS
################################################################################


# plot final state
# u,v,w = ocnModel.velocities
# fh,ax,hm = heatmap( interior(u)[:,:,end], colorrange=U.*(-1,1), colormap=Reverse(:RdBu) )
# Colorbar(fh[1,2],hm)
# display(fh)


# Load and plot time variability
# Load ocean buoyancy
uₛ = FieldTimeSeries(  "./surface.jld2" , "u" )
# Load ice
floePolys = jldopen("./floes.jld2", "r")["poly"]
floeKeys = keys(floePolys)

# load NPZD
T = FieldTimeSeries("surface.jld2", "T")
N = FieldTimeSeries("surface.jld2", "N")
P = FieldTimeSeries("surface.jld2", "P")
xc, yc, zc = nodes(T)

# get the limits for labels
N_lims = extrema(N)
P_lims = extrema(P)

# Create observables [for animation]
n = Observable( length(uₛ.times) )
uₛₙ = @lift uₛ[$n]
floesₙ = @lift floePolys[ floeKeys[$n] ]
tLabel = @lift @sprintf( "t = %.2f days",(uₛ.times[$n]/day))
Nₙ = @lift interior(N[$n], :, 1, :)
Pₙ = @lift interior(P[$n], :, 1, :)

# Plot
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
# Create animation
frames = 1:length(uₛ.times)
CairoMakie.record(fh, "surface_u_with_npzd_random_init.mp4", frames, framerate=24) do i
    n[] = i
end