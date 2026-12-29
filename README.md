# Subzero, Oceananigans, and OceanBioME

We use these scripts to study how drifting sea ice affects phytoplankton growth and patchiness. Subzero tracks the ice floes, Oceananigans models the currents, and OceanBioME tracks nutrients, phytoplankton, zooplankton and detritus (NPZD).

## Where to make changes

Start in [constants.jl](constants.jl) for the grid, time steps, ice thickness and initial conditions. For example, `ice_transmission` sets how much light passes through a floe (10%), and `z_P` sets where phytoplankton peak (30 m below the surface).

[subzero+oceananigans_example.jl](subzero+oceananigans_example.jl) sets up and runs both models. Search for `initialize_floe_field` to change the floe count or ice cover, `NPZD` for the biology, and `updateIceShading` for how ice cover affects light.

[profiles.ipynb](profiles.ipynb) fits temperature, salinity and nitrate profiles to World Ocean Atlas data for the Wandel Sea. To try another region, change the latitude and longitude bounds, rerun the notebook and copy the fitted values into `constants.jl`.

## Comparing two runs

The baseline starts with a shear current, no wind and a uniform layer of phytoplankton. The second run (`shading_moving`) turns off shading while keeping the ice and ocean coupled. Use `--uncoupled` on its own to stop the exchange of momentum and keep the shade.

Run these two-day simulations from the repo root with the Julia packages listed in `constants.jl` installed. **Give each run a fresh folder.** The simulation clears old daily files and floe data at startup. The comparison replaces previous plots and `fingerprint.csv` in `videos/`.

```sh
julia subzero+oceananigans_example.jl --cpu --length 2 --data-dir data/light/baseline
julia subzero+oceananigans_example.jl --cpu --length 2 --data-dir data/light/shading_moving --no-shading
julia compare_runs.jl --cpu --data-dir data/light
```

Omit `--cpu` to use a GPU for the ocean. Try `--blobs` to start with patches of phytoplankton or `--wind-x 2.5` for a 2.5 m/s wind. See `--help` for all options.

## Looking at the results

[merge_parts.jl](merge_parts.jl) automatically joins each run's daily files into `surface.jld2` (surface fields), `profile.jld2` (all depths) and `floes.jld2` (ice).

[compare_runs.jl](compare_runs.jl) reads every `profile.jld2` under the folder you give it. Open `videos/fingerprint.png` to compare growth, nutrient use, patchiness and kinetic energy. Edit `groups` and `descriptions` to add a run to a specific plot and label it.

[videos.jl](videos.jl) animates floes, surface currents, nutrients and phytoplankton. Give it one run's folder with `--data-dir` and a movie filename with `--output-name`.

Two plotting scripts have a run folder written into the code. Point `dir` at your run's `profile.jld2` in either one.

- [plot_stats.jl](plot_stats.jl) plots the mean and variance of nutrients, phytoplankton and temperature by depth and time.
- [3d_plots.jl](3d_plots.jl) lets you scroll through 3D views of nutrients and phytoplankton.

## Running on Slurm

Submit these scripts with `sbatch` from the repo root.

- [run_sim.sh](scripts/run_sim.sh) runs one simulation with the options you pass it.
- [run_experiments.sh](scripts/run_experiments.sh) runs a batch. To add a case, append matching entries to `NAMES` and `FLAGS` and extend the `#SBATCH --array` range.
- [ice_dt_sweep.sh](scripts/ice_dt_sweep.sh) repeats the baseline at several ice time steps to check speed and stability.
- [make_videos.sh](scripts/make_videos.sh) runs `videos.jl` on the cluster. Edit the input folder and movie name on the last line.
