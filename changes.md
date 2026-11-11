# Record Keeping

## 1.

- The Julia script was made for a different version of the libraries we are using, as such some of the naming conventions/function signatures had changed. 
- Moved all imports to the top

## 2. 

- Changed Nx,Ny to be 100, to make a 5km by 5km grid
- Changed Nz to 10, delta z to 7, to make a 70m deep grid
- Also changed exported video dimensions to support the new grid size

## 3

- Changed Advection scheme to WENO, with the hope that this will reduce numerical errors
- Also added adaptive time stepping

## 4

- Restructured the codebase, separated simulating and plotting scripts
- There is an issue though, if i change the dimension variables in the simulation I have to remember to do that in the plotting. Would be better if there was like a constants script that we imported from

## 5

- Created a "constants.jl" file, basically acts like a header file in C, contains all the constants/imports that any of the scripts use. This way, we have a unified place to adjust variables.

## 6 
- Created "3d_plots.jl", which is an interactive 3d plot of Nutrients and Phytoplankton. There is a slide at the bottom which allows us to step through each timestep and observe dynamics.

## Experiment Log

1. 
- Changed initial water velocity such that we have a nonzero average (removed the tanh)
- Averaged resulting time series over y axis
- Goal is to be able to more easily see the dynamics.
- Video: nonzero_avg_velocity.mp4
- Initial conditions: N = 4, P = Z = 0.1, T = -1.8
- Grid resolution: delta_z = 5m, 14 slices, total z = 70m
- Advection: WENO, order 5

2. 
- Keeping the direction of velocity uniform, we change initial conditions of nutrients to be variable rather than uniform. 
Using a sigmoid function centered around z = -35, the idea is that nutrients will be concentrated below 35m. We use sigmoid rather than a simple jump discontinuity in order to avoid numerical errors which may arise. 
- Hypothesis: If nutrients are concentrated below a certain depth threshold, then phytoplankton growth will be severly limited above that depth, and will flourish below it, because phytoplankton growth is tied to nutrient availability.
- Initial conditions: N = N_i, P = Z = 0.1, T = -1.8
- Grid resolution: delta_z = 2m, 35 slices, total z = 70m
- - Advection: WENO, order 7

3. 
- So that we can better compare results from experiment 1, we added the tanh back into initial water velocity calculation. All other conditions are kept the same.
- Initial conditions: N = 4, P = Z = 0.1, T = -1.8
- Grid resolution: delta_z = 5m, 14 slices, total z = 70m
- Advection: WENO, order 5


## Notes

Found the observed current strength in the AO to be ~2.5 cm/s, according to this paper: https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2009JC005965


## Runs

- Run 3
    - ocean velocity changed to 2.5 cm/s + noise
    - with shearing, nutrients depth conentrated
