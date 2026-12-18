"""
  Drivers(names, ranges, units)

A struct to store drivers names, ranges and units
"""
struct Drivers
  names
  ranges
  units
end

"""
  Parameters(names, ranges, units)

A struct to store parameters names, ranges and units
"""
struct Parameters
  names
  ranges
  units
end

"""
  Constants(names, values)

A struct to store constants names and values
"""
struct Constants
  names
  values
end

"""
  Inputs(drivers, parameters, constants)

A struct to store drivers, parameters and constants.
"""
struct Inputs
  drivers::Drivers
  parameters::Parameters
  constants::Constants
end

"""
  Output(name, range, unit)

A struct to store output name, range and unit.
"""
struct Output
  name
  range
  unit
end

# Function stubs — methods are added by ParamVizExt
function parameterisation end
function webapp end
function param_dashboard end

"""
    dashboard_paramviz(model_name::String = "damm_model";
                       ip = "127.0.0.1", port = 9384, proxy_url = "", warmup = true)

Launch a web dashboard for the built-in parameterisations of ClimaLand and
ClimaAtmos. `model_name` picks the one shown first. In the page:

- a *Domain* menu (Land / Atmosphere) and a *Parameterisation* menu pick the model;
- *x axis* and *y axis* menus pick which two inputs (drivers or parameters)
  span the surface, and *Response (z)* picks which output is plotted;
- *Units* menus (temperature, pressure, length, mass, time, amount, energy)
  change the display units of every input, axis and output that uses that
  dimension; computations stay in SI;
- sliders set the remaining inputs. The figure shows the response surface and
  two cross-sections through the current point.

Each page has a `?model=<key>` URL, so a link opens that model. The keys are:

Land: `"damm_model"`, `"beer"`, `"env_beer_lambert"`, `"leaf_an_ci"`,
`"pmodel"`, `"medlyn"`, `"soil_moisture_stress"`, `"van_genuchten"`,
`"balland_arp"`, `"plant_hydraulics"`, `"topmodel_runoff"`, `"snow_albedo"`,
`"snow_cover_fraction"`, `"snow_thermal"`, `"soil_gas_diffusivity"`.

Atmosphere: `"atmos_moist_thermo"`, `"atmos_liquid_fraction"`,
`"atmos_held_suarez"`, `"atmos_insolation"`, `"atmos_mo_transfer"`,
`"atmos_bulk_fluxes"`, `"atmos_coare_roughness"`,
`"atmos_rain_autoconversion"`, `"atmos_rain_accretion"`,
`"atmos_rain_evaporation"`, `"atmos_rain_velocity"`,
`"atmos_0m_precipitation"`, `"atmos_0m_evaporation"`,
`"atmos_smagorinsky_les"`, `"atmos_edmf_mixing_length"`,
`"atmos_prandtl_smagorinsky"`.

The models are self-contained Julia transcriptions of the ClimaLand /
ClimaAtmos source (each page links the file it comes from);
`test/paramviz_reference/` checks them against the packages themselves.

Starts a Bonito server, routes the app at `"/"`, prints the URL, and returns
the server. In a script, call `wait()` after to keep the process alive. With
`warmup = true` (the default) every model is rendered once before the server
starts, so the first visitor does not wait for compilation (about a minute);
pass `warmup = false` to start immediately.

To serve it from a remote machine behind a reverse proxy, bind to all
interfaces and pass the public URL, e.g.
`dashboard_paramviz(; ip = "0.0.0.0", proxy_url = "https://example.org/paramviz/")`.

Implemented by the `ParamVizExt` extension — load `Unitful` and `UnitfulMoles`
in the session for this to resolve.
"""
function dashboard_paramviz end
