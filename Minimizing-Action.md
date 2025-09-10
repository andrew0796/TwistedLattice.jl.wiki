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