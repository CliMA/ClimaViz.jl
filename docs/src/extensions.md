# Extensions

ClimaViz provides several extensions for specialized visualization tasks.

## ParamViz Extension

ParamViz allows you to visualize climate parameterizations. This extension is loaded when you have both `Unitful` and `UnitfulMoles` packages available.

### Usage

```julia
using ClimaViz, Bonito
using Unitful, UnitfulMoles

dashboard_paramviz()   # then open http://127.0.0.1:9384
```

The dashboard has 31 built-in parameterisations, 15 from ClimaLand and 16 from
ClimaAtmos. Menus choose the domain, the parameterisation, which inputs go on
the x and y axes, which output is the response (z), and the display units.
Sliders set the remaining inputs. See [`dashboard_paramviz`](@ref) for the
model keys and options.

The models are pure-Julia transcriptions of the package source, so ClimaViz
does not depend on ClimaLand or ClimaAtmos. `test/paramviz_reference/` holds a
separate check, run weekly in CI, that compares every model against the
functions in the packages themselves.

![ParamViz: Farquhar C3 photosynthesis, its equations, sliders for every input and the response surface with two cross-sections](assets/readme_paramviz.webp)

Try it live at [dashboard.cupoftea.earth/paramviz](https://dashboard.cupoftea.earth/paramviz/).

## CliCal Extension

CliCal generates dashboards for calibration EKI objects from ClimaCalibrate.jl. This extension is loaded when you have both `EnsembleKalmanProcesses` and `JLD2` packages available.

### Usage

CliCal provides visualization of calibration results including:
- Parameter evolution
- Loss function tracking
- Ensemble distributions
- Convergence diagnostics

![CliCal Screenshot](https://github.com/user-attachments/assets/156df308-ea98-460b-9044-92e2a00603ab)

## Extension Activation

Extensions are automatically activated when their weak dependencies are loaded:

```julia
# For ParamViz
using Unitful, UnitfulMoles

# For CliCal
using EnsembleKalmanProcesses, JLD2
```
