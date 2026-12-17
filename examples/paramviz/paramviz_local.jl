# Launch the ParamViz dashboard on localhost, with a dropdown to switch between
# the built-in parameterisations (DAMM Rh, Beer-Lambert APAR, leaf An vs ci).
# Run with: julia --project=examples examples/paramviz/paramviz_local.jl

using ClimaViz
using Bonito
using Unitful, UnitfulMoles

dashboard_paramviz()

wait()
