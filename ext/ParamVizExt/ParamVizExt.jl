module ParamVizExt

import ClimaViz
using ClimaViz: Drivers, Parameters, Constants, Inputs, Output
import ClimaViz: parameterisation, webapp, param_dashboard, dashboard_paramviz

using WGLMakie
using Bonito
using SparseArrays
using Statistics
using Unitful: R, L, mol, K, kJ, °C, m, g, cm, hr, mg, s, μmol
using UnitfulMoles: molC
using Unitful, UnitfulMoles
@compound CO₂

# Legacy single-model API: `webapp(parameterisation, inputs, output)`
include("struct_and_functions.jl")
include("generate_fig.jl")

# Selector app: schema, built-in models, page
include("schema.jl")
include("models_land.jl")
include("models_atmos.jl")
const PARAM_MODELS = vcat(LAND_MODELS, ATMOS_MODELS)
include("selector.jl")

function __init__()
    Unitful.register(ParamVizExt)
end

end
