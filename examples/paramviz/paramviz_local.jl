# Launch the ParamViz dashboard on localhost: menus pick the domain (Land /
# Atmosphere), one of the built-in parameterisations, the x/y/z variables and
# the display units.
# Run with: julia --project=examples examples/paramviz/paramviz_local.jl

using ClimaViz
using Bonito
using Unitful, UnitfulMoles

dashboard_paramviz()

wait()
