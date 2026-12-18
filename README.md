<div align="center">

<img width="300" height="300" alt="ChatGPT Image Nov 14, 2025, 11_28_41 AM" src="https://github.com/user-attachments/assets/be30dd34-29d4-4156-9ff9-362a6246d505" />

| | |
|---------------------:|:----------------------------------------------|
| **Documentation**    | [![dev][docs-stable-img]][docs-stable-url]          |
| **Downloads**        | [![downloads][downloads-img]][downloads-url]  |

</div>

Generate a [web dashboard](https://clima.westus3.cloudapp.azure.com/jsserve/atmos) of your simulation outputs directly from HPC or locally.
Currently supports ClimaAtmos and ClimaLand.

<img width="2687" height="1427" alt="image" src="https://github.com/user-attachments/assets/89a5ede3-1ff3-4058-8793-2ad6777738e0" />

## Instructions:

Locally, simply do:

```julia
using ClimaViz
dashboard(path)
```

Where `path` is the path to your diagnostics folder.

From HPC, you need to ssh with port forwarding:

```shell
ssh -L 8080:localhost:8080 user@ssh.example.com
```

you will also need an additional keyword argument:

```julia
dashboard(path; HPC = true)
```

And then open this URL on your local browser: http://localhost:8080/

## ParamViz.jl

ParamViz.jl is located in dashboard/ParamViz.jl and allows to visualize parameterisations.

![chrome_a0AHoCQMHV](https://github.com/CliMA/ParamViz.jl/assets/22160257/832adffe-5a5b-4d46-9d15-a088bcb4b460)

## CliCal.jl

CliCal.jl is located in dashboard/CliCal.jl and generate a dashboard of calibration eki objects
(from ClimaCalibrate.jl).

![image](https://github.com/user-attachments/assets/156df308-ea98-460b-9044-92e2a00603ab)

## Clouds animations

In animations/clouds, you will find code to generate an animation of clouds from ClimaAtmos outputs.

<p align="center">
  <img src="https://github.com/user-attachments/assets/778b0c14-a5d7-4907-82db-6d1f8a0c5b07" alt="animation (1)">
</p>

## Launching a ParamViz dashboard

To launch the built-in parameterisation dashboard locally:

```julia
using ClimaViz
using Bonito
using Unitful, UnitfulMoles

dashboard_paramviz()

wait() # keep the server alive when running as a script
```

Then open http://127.0.0.1:9384 in your browser. Choose a domain (Land or
Atmosphere) and one of 31 parameterisations taken from ClimaLand and
ClimaAtmos: soil respiration (DAMM), canopy radiation, photosynthesis
(Farquhar, P-model), stomatal conductance, soil hydraulics and thermal
conductivity, runoff, snow, moist thermodynamics, surface fluxes
(Monin–Obukhov, bulk, COARE), rain microphysics, turbulence closures, and more.
Pick which inputs go on the x and y axes, which output is the response (z),
and the display units (temperature, pressure, length, mass, time, amount,
energy). Pass a model key to choose the one shown first, e.g.
`dashboard_paramviz("leaf_an_ci")`; `?dashboard_paramviz` in the REPL lists
them all.

[docs-stable-img]: https://img.shields.io/badge/docs-stable-blue.svg
[docs-stable-url]: https://CliMA.github.io/ClimaViz.jl/dev/

[downloads-img]: https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Ftotal_downloads%2FClimaViz&query=total_requests&suffix=%2Ftotal&label=Downloads
[downloads-url]: http://juliapkgstats.com/pkg/ClimaViz
