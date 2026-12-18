<div align="center">

<img width="300" height="300" alt="ChatGPT Image Nov 14, 2025, 11_28_41 AM" src="https://github.com/user-attachments/assets/be30dd34-29d4-4156-9ff9-362a6246d505" />

| | |
|---------------------:|:----------------------------------------------|
| **Documentation**    | [![dev][docs-stable-img]][docs-stable-url]          |
| **Downloads**        | [![downloads][downloads-img]][downloads-url]  |

</div>

Generate interactive web dashboards of CliMA simulation outputs (ClimaAtmos,
ClimaLand, ClimaCoupler) directly from HPC or locally, benchmark them against
observations, and explore the parameterisations behind them.

**Live dashboards:** [AMIP simulation](https://dashboard.cupoftea.earth/amip/) ·
[ParamViz](https://dashboard.cupoftea.earth/paramviz/) ·
[documentation](https://clima.github.io/ClimaViz.jl/dev/)

[![The AMIP dashboard: simulated precipitation, its bias against GPCP, benchmark metrics and a local time series](docs/src/assets/readme_amip.webp)](https://dashboard.cupoftea.earth/amip/)

## Instructions

Locally, simply do:

```julia
using ClimaViz
dashboard(path)
```

Where `path` is the path to your diagnostics folder. For a ClimaCoupler run,
pass `coupled = true` to browse the atmos, land, ocean and sea-ice components
from one dashboard.

From HPC, you need to ssh with port forwarding:

```shell
ssh -L 8080:localhost:8080 user@ssh.example.com
```

you will also need an additional keyword argument:

```julia
dashboard(path; HPC = true)
```

And then open this URL on your local browser: http://localhost:8080/

## ParamViz

ParamViz is an interactive browser for 31 ClimaLand and ClimaAtmos
parameterisations: soil respiration (DAMM), canopy radiation, photosynthesis
(Farquhar, P-model), stomatal conductance, soil hydraulics and thermal
conductivity, runoff, snow, moist thermodynamics, surface fluxes
(Monin–Obukhov, bulk, COARE), rain microphysics, turbulence closures, and more.
Each one shows its equations and links the source file it comes from. Try it
live at https://dashboard.cupoftea.earth/paramviz/.

[![ParamViz: Farquhar C3 photosynthesis, its equations, sliders for every input and the response surface with two cross-sections](docs/src/assets/readme_paramviz.webp)](https://dashboard.cupoftea.earth/paramviz/)

To launch it locally:

```julia
using ClimaViz
using Bonito
using Unitful, UnitfulMoles

dashboard_paramviz()

wait() # keep the server alive when running as a script
```

Then open http://127.0.0.1:9384 in your browser. Choose a domain (Land or
Atmosphere) and a parameterisation, pick which inputs go on the x and y axes,
which output is the response (z), and the display units (temperature,
pressure, length, mass, time, amount, energy). Pass a model key to choose the
one shown first, e.g. `dashboard_paramviz("leaf_an_ci")`; `?dashboard_paramviz`
in the REPL lists them all.

## CliCal

CliCal generates a dashboard of calibration EKI objects (from
ClimaCalibrate.jl). It is a package extension, loaded with
`using EnsembleKalmanProcesses, JLD2`.

![image](https://github.com/user-attachments/assets/156df308-ea98-460b-9044-92e2a00603ab)

## Clouds animations

In [examples/animations/clouds](examples/animations/clouds), you will find code to generate an animation of clouds from ClimaAtmos outputs.

<p align="center">
  <img src="https://github.com/user-attachments/assets/778b0c14-a5d7-4907-82db-6d1f8a0c5b07" alt="animation (1)">
</p>

[docs-stable-img]: https://img.shields.io/badge/docs-stable-blue.svg
[docs-stable-url]: https://CliMA.github.io/ClimaViz.jl/dev/

[downloads-img]: https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Ftotal_downloads%2FClimaViz&query=total_requests&suffix=%2Ftotal&label=Downloads
[downloads-url]: http://juliapkgstats.com/pkg/ClimaViz
