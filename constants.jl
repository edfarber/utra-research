using Oceananigans, OceanBioME
using Oceananigans.Units
using Subzero
using CairoMakie, GeoInterfaceMakie
using Printf
using JLD2
using CUDA
using Random
using Statistics
using SeawaterPolynomials.TEOS10
using ArgParse


function parse_commandline()
    s = ArgParseSettings()
    @add_arg_table! s begin
        "--length"
            help = "The number of days to run the sim."
            arg_type = Int
            default = 7
        "--ice-dt"
            help = "Ice model timestep in seconds; must divide 300 (the coupling interval) and 600 (the output interval)"
            arg_type = Int
            default = 5
        "--wind-x"
            help = "Wind speed in the X direction"
            arg_type = Float64
            default = 0.0
        "--wind-y"
            help = "Wind speed in the Y direction"
            arg_type = Float64
            default = 0.0
        "--data-dir", "-d"
            help = "The directory to save/load data"
            arg_type = String
            default = "./data/"
        "--output-name"
            help = "The name of the video file."
            arg_type = String
            default = "test.mp4"
        "--cpu", "-c"
            help = "switches architecture to cpu, from gpu"
            action = :store_true
        "--no-shading"
            help = "Disable ice shading of phytoplankton growth"
            dest_name = "shading"
            action = :store_false
        "--uncoupled"
            help = "Fully uncouple ice and ocean: no ice or wind stress on the ocean, and the ice does not feel ocean currents (ice shading still applies unless --no-shading)"
            dest_name = "coupled"
            action = :store_false
        "--still"
            help = "Disable ocean currents"
            action = :store_true
        "--blobs"
            help = "Start phytoplankton in blobs instead of a uniform layer"
            action = :store_true
        "--vortex"
            help = "Start with the strong vortex in v, U sinh((x - Lx/2)/δ) (~1.85 m/s at the domain edges), instead of small noise"
            action = :store_true
        "--baseline"
            help = "compare_runs.jl: the run included in every comparison plot and used as the reference"
            arg_type = String
            default = "baseline"
        "--from-cache"
            help = "compare_runs.jl: replot from videos/fingerprint_series.jld2 instead of reading every run's data"
            action = :store_true
    end
    return parse_args(s)
end

args = parse_commandline()

Random.seed!(42)
const FT = Float64
const architecture = args["cpu"] ? CPU() : GPU()
@info "Running on $(architecture) with $(Threads.nthreads()) Julia thread(s)"
const data_dir = joinpath(args["data-dir"], "") # always ends in a separator
const output_dir = "./videos/"
const output_name = args["output-name"]

# Grid
const Δx = const Δy = 50meter
const Δz = 5meter
const Nx = 100 
const Ny = 100
const Nz = 14
const Lx = Nx*Δx 
const Ly = Ny*Δy
const Lz = Nz*Δz # 70 meters deep

# Time
const simTime = args["length"] * 1days
const Δtᵢ = args["ice-dt"] * seconds  # timestep for ice
const Δtₒ = 30seconds               # timestep for ocean
const ΔtCpl = 5minutes              # coupling frequency
const outputΔt = 10minutes          # output frequency timestep
(ΔtCpl % Δtᵢ == 0 && outputΔt % Δtᵢ == 0) ||
    error("--ice-dt must divide the coupling interval ($(ΔtCpl)s) and the output interval ($(outputΔt)s)")
const nΔtₒ = Int(simTime/Δtₒ)       # number of ocean timesteps in the simulation
const nΔtᵢ = Int(simTime/Δtᵢ)       # number of ice timesteps in the simulation
const nΔtCpl = Int(simTime/ΔtCpl)   # number of coupling timesteps 
const subcyclenᵢ = Int(ΔtCpl/Δtᵢ)   # number of ice timesteps per coupling step
const subcyclenₒ = Int(ΔtCpl/Δtₒ)   # number of ocean timesteps per coupling step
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
const Cdb = 3e-3  # ocean bottom drag coefficient (momentum sink for the wind input)
const νᵥ = 5e-2   # vertical eddy viscosity (m² s⁻¹), carries surface stress down to the bottom

## Initial conditions
const U = 0.025
const δ = 0.5kilometer
const smoothing = 5
const N_intercept = 16.78804544
const N_smooth = 15.54498879
const N_scale = 306.01457723
const S_intercept = -7707.06562688
const S_smooth = 7738.34867635
const S_scale = 296101.05942289
const T_intercept = 2.06617731e-04
const T_smooth = 5.16924495e+01
const T_scale = 1.55432913
const P_max = 0.5
const P_bg = 0.01
const z_P = -30   
const w_P = 10
const windSpeedX = args["wind-x"]
const windSpeedY = args["wind-y"]

const coupled = args["coupled"]

# Light
const shading = args["shading"]            # ice shades the ocean below it (false: full light everywhere)
const ice_transmission = 0.1    # fraction of surface PAR passing through a floe
const PAR₀ = 100                # peak open-water surface PAR (W m⁻²), as OceanBioME's default
const n_blobs = 6
const r_blob = 400meter   # e-folding radius of each blob

# Wind stress
const u_x = args["wind-x"] # wind speed above ocean
const u_y = args["wind-y"] # wind speed above ocean
const cᴰ = 2e-3 # dimensionless drag coefficient
const ρₐ = 1.2 # atmospheric density
τx = - ρₐ / ρₒ * cᴰ * u_x * sqrt(u_x^2 + u_y^2)
τy = - ρₐ / ρₒ * cᴰ * u_y * sqrt(u_x^2 + u_y^2)

const still = args["still"]
const use_blobs = args["blobs"]
const use_vortex = args["vortex"]
const R = 1.0