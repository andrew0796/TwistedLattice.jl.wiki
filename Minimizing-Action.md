# General Minimization
The action is minimized using the function
```
minimizeyangmills!(L::Lattice, params::MCParameters, schedule::Function, stoppingCondition::Function; quiet::Bool=false, progressBar::Bool=true, progressBarFrequency::Int64=1, snapshotFrequency::Int64=0, snapshotFile::Union{HDF5.File,Nothing}=nothing, overwriteSnapshots::Bool=false, printOutput::IO=stdout)::Dict{String,<:Any}
```
where the arguments are
* `L`: `Lattice` object to be minimized
* `params`: `MCParameters` object, likely created by calling `ReadMCParameters`
* schedule: simulated annealing schedule, which is a function of time (number of iterations completed), the lattice itself (as a `Lattice`), and `params`. Typically will be `T0*(1-ε)^time` where `ε=params.temperatureUpdateCoef` and `T0=params.initialTemperature`
* `stoppingCondition::(Lattice, actions, temperature, params) -> Bool`: when to stop the algorithm. An example would be `f(L, actions, T, params) = !(T > params.finalTemperature && (actions[end] > stoppingAction  || length(actions) == 1 || (length(actions) > 1 && (actions[end-1] - actions[end]) > minimumConvergence)))`
* `quiet`: whether or not to print information
* `progressBar`: whether or not to display a progress bar
* `progressBarFrequency`: how often to update the progress bar
* `snapshotFrequency`: how often to save snapshots
* `snapshotFile`: file to save snapshots, or nothing
* `overwriteSnapshots`: whether to overwrite the previous snapshot or not
* `printOutput`: `IO` to print output to

The main argument controlling how the minimization works is `params::MCParameters`, which is has type `MCParameters` with fields:
* `nSweeps::Int64`: number of sweeps per minimization
* `heatBathRate::Int64`: number of heat bath sweeps to do per algorithm sweep
* `overrelaxationRate::Int64`: number of overrelaxation sweeps to do per algorithm sweep
* `coolingRate::Int64`: number of cooling sweeps to do per algorithm sweep
* `restartRate::Int64`: restart rate for simulated annealing
* `parallelCooling::Bool`: whether or not to use parallelization for cooling
* `coolingMethod::Symbol`: cooling method to use, either `:default` (which is $SU(2)$), `:SU2`, or `:polar`
* `improvedAction::Float64`: ϵ for improved action, 0=improved, 1=Wilson action
* `heatBathMinTemp::Float64`: minimum temperature to use heat bath
* `heatBathMaxTemp::Float64`: maximum temperature to use heat bath
* `overrelaxationMinTemp::Float64`: minimum temperature to use overrelaxation
* `overrelaxationMaxTemp::Float64`: maximum temperature to use overrelaxation
* `coolingMinTemp::Float64`: minimum temperature to use cooling
* `coolingMaxTemp::Float64`: maximum temperature to use cooling
* `initialTemperature::Float64`: initial simulated annealing temperature
* `finalTemperature::Float64`: final simulated annealing temperature
* `temperatureUpdateCoef::Float64`: coefficient for updating `T -> T*(1-temperatureUpdateCoef)`

An `MCParameters` object may be created with the function
```readMCparameters(params::Dict{String,Any})::MCParameters```
which takes in a dictionary of the parameters. There is no need to enter all of the fields, as there are default values, given below in `key => value` format
* `"nSweeps" => 2`
* `"heatBathRate" => 1`
* `"overrelaxationRate" => 0`
* `"coolingRate" => 3`
* `"restartRate" => 0`
* `"parallelCooling" => true`
* `"coolingMethod" => :default`
* `"improvedAction" => 1.0`
* `"heatBathMinTemp" => 0.0`
* `"heatBathMaxTemp" => Inf`
* `"overrelaxationMinTemp" => 0.0`
* `"overrelaxationMaxTemp" => Inf`
* `"coolingMinTemp" => 0.0`
* `"coolingMaxTemp" => Inf`
* `"initialTemperature" => 1.0`
* `"finalTemperature" => 1.0e-7`
* `"temperatureUpdateCoef" => 0.01`

See the [examples](https://github.com/andrew0796/TwistedLattice.jl/tree/main/examples) for a reference of how these might be used.

## Parallelization
Note that parallelization is more natural when the size of the lattice in every direction is an even number, especially when using the improved action.

## Stopping Conditions
The minimization procedure is stopped when a user specified stopping condition is met. The stopping condition is a function with signature `stoppingCondition(L::Lattice, actions::Array{Float64}, temperature::Float64, params::MCParameters)::Bool`, where actions is the list of actions after each iteration in the algorithm, and temperature is the current heat-bath temperature. At the beginning of every iteration, `stoppingCondition` is called to determine whether or not to continue minimizing; if the result is `true` then the minimization procedure stops, otherwise it keeps going. A default stopping condition is provided using the function
```
defaultstoppingcondition(stoppingAction::Float64, minimumConvergence::Float64)::Function
```
which returns a stopping condition function which stops minimization when the action is less than `stoppingAction` and the convergence of the action (the difference between the last two actions achieved) is less than minimumConvergence, in addition to the heat-bath temperature being less than `params.finalTemperature`. Other examples are given in the [examples](https://github.com/andrew0796/TwistedLattice.jl/blob/main/examples) folder.

## Heat Bath Schedule
In order to use simulated annealing a schedule must be given to specify how the heat bath temperature should change as a function of the number of iterations, the lattice, and the `params`. This is a function with signature `schedule(iterations::Int, L::Lattice, params::MCParameters)::Float64`. If you're not using heat-bath minimization, you can simply set this to return a number less than or equal to `params.finalTemperature` (if using `defaultstoppingcondition`), ie `schedule = t::Int, L::Lattice, p::MCParameters -> params.finalTemperature`.

## IO and Displaying Progress
### Printing Updates
#### Progress Bar
If `progressBar` is set to `true` when calling `minimizeyangmills!`, then a progress bar will be displayed. The exact format of the progress bar depends on the type of minimization done. For **cooling** the format is
```
{n} iterations, action/(8π²/{N}) = {SE} + {SM} = {S}, log(convergence) = ({sign}){log_convergence}
```
where `n` is the number of sweeps done, `N` is the number of colours in $SU(N)$, `SE` and `SM` are the electric and magnetic parts of the action respectively, `S` is the total action, and the log convergence is defined by taking the log of the absolute value of the difference between the action at the current step and the action at the previous step, with `sign` displaying the sign of the change in action (this is negative when the action is decreasing). The frequency by which the progress bar is updated is specified by `progressBarFrequency`.

#### Printing Information
If `quiet` is set to `false`, the initial and final actions before and after minimization are printed, along with their decomposition into electric and magnetic parts.

#### Output
By default, everything gets printed to the terminal window, ie `stdout`. However, one may want to dump the print output to a file instead by specifying `printOutput::IO` in `minimizeyangmills!`. An example can be seen [here](https://github.com/andrew0796/TwistedLattice.jl/blob/main/examples/cooling/general_cooling.jl).

### Snapshot files
To periodically save the lattice during minimization (with a period set by `snapshotFrequency`), one can pass an `HDF5` file object to `minimizeyangmills!` by setting `snapshotFile`. This will save the progress of the minimization every `snapshotFrequency` iterations to the file supplied. If `overwriteSnapshots` is set to `true`, then only the most recent snapshot will be saved, otherwise all snapshots will be saved (**warning** this can lead to very big files). An example can be seen [here](https://github.com/andrew0796/TwistedLattice.jl/blob/main/examples/cooling/general_cooling.jl), where the output file is set up with [SWMR](https://support.hdfgroup.org/documentation/hdf5-docs/advanced_topics/intro_SWMR.html) to ensure safety in the event of a sudden interrupt to the program. Note that the example contains all of the code necessary to ensure that no data is lost during an interruption, though if that does happen, you might have to use the HDF5 command line tool `h5clear` with `-s` to reset the status flag of the file.