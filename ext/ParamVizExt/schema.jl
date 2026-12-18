# Model schema and unit handling for the ParamViz selector app.
#
# A parameterisation is a plain Julia function of keyword arguments (one per
# input, all in SI units) returning a NamedTuple of outputs (SI units), plus
# metadata describing each input and output. Any two inputs can be put on the
# x and y axes; the others become sliders. Units are converted for display only:
# the model function always sees SI values.

"""
    PVar

An input of a parameterisation (a driver or a parameter). `unit` is the unit
the model function expects; `default` and `range` are in that unit. `display`
is the unit shown by default in the app.
"""
struct PVar
    key::Symbol
    symbol::String
    name::String
    unit::Unitful.Units
    display::Unitful.Units
    default::Float64
    range::Tuple{Float64, Float64}
    kind::Symbol       # :driver or :parameter
    log::Bool          # log-spaced slider, log10 axis
    fixed_unit::Bool   # never re-unit (e.g. a temperature difference in K)
end

"""
    inp(key, symbol, name, unit, default, (lo, hi); display = unit,
        kind = :parameter, log = false, fixed_unit = false)

Define an input of a [`ParamModel`](@ref). `default` and the range are in `unit`.
"""
function inp(
    key::Symbol, symbol, name, unit, default, range;
    display = unit, kind = :parameter, log = false, fixed_unit = false,
)
    lo, hi = Float64.(range)
    lo < hi || error("input $key: empty range $range")
    lo <= default <= hi || error("input $key: default $default outside $range")
    log && lo <= 0 && error("input $key: log range must be positive")
    unit, display = _as_units(unit), _as_units(display)
    kind in (:driver, :parameter) || error("input $key: kind must be :driver or :parameter")
    _check_convertible(unit, display, key)
    return PVar(key, symbol, name, unit, display, default, (lo, hi), kind, log, fixed_unit)
end

"""
    POut

An output (response) of a parameterisation, in `unit`; shown in `display`.
"""
struct POut
    key::Symbol
    symbol::String
    name::String
    unit::Unitful.Units
    display::Unitful.Units
    fixed_unit::Bool
end

"""
    out(key, symbol, name, unit; display = unit, fixed_unit = false)

Define an output of a [`ParamModel`](@ref).
"""
function out(key::Symbol, symbol, name, unit; display = unit, fixed_unit = false)
    unit, display = _as_units(unit), _as_units(display)
    _check_convertible(unit, display, key)
    return POut(key, symbol, name, unit, display, fixed_unit)
end

# Accept `u"1/s"` (a Quantity equal to 1 s⁻¹) as well as `u"s^-1"`.
_as_units(u::Unitful.Units) = u
function _as_units(q::Unitful.Quantity)
    Unitful.ustrip(q) == 1 || error("unit $q has a numeric factor")
    return Unitful.unit(q)
end

_check_convertible(unit, display, key) =
    Unitful.dimension(unit) == Unitful.dimension(display) ||
    error("$key: display unit $display is not convertible to $unit")

"""
    ParamModel(; key, domain, label, description, source, inputs, outputs, f)

A built-in parameterisation shown in the ParamViz selector app.

- `domain`: `:land` or `:atmos` (the top menu).
- `inputs::Vector{PVar}` (see [`inp`](@ref)).
- `axes`: keys of the inputs on the x and y axes when the model is opened;
  `nothing` (default) means the first two with `kind = :driver`.
- `outputs::Vector{POut}` (see [`out`](@ref)): the first is the default z.
- `f`: called as `f(; key₁ = v₁, key₂ = v₂, ...)` with every input in SI;
  returns a `NamedTuple` with every output key, in SI.
- `source`: where the formula comes from (shown under the description).
- `provenance`: how the formula was obtained and checked (shown under the
  source), e.g. "Transcribed from ClimaLand main (7fb7b06) and checked
  against it at random points".
"""
Base.@kwdef struct ParamModel
    key::String
    domain::Symbol
    label::String
    description::String
    equations::Vector{String} = String[]
    source::String = ""
    provenance::String = ""
    inputs::Vector{PVar}
    outputs::Vector{POut}
    f::Function
    axes::Union{Nothing, Tuple{Symbol, Symbol}} = nothing
end

const DOMAINS = (:land => "Land (ClimaLand)", :atmos => "Atmosphere (ClimaAtmos)")

"""
    default_axes(model) -> (ix, iy)

Indices of the inputs shown on the x and y axes when the model is opened:
`model.axes` if set, else the first two drivers, padded with the first
parameters.
"""
function default_axes(model::ParamModel)
    if !isnothing(model.axes)
        ix = findfirst(v -> v.key == model.axes[1], model.inputs)
        iy = findfirst(v -> v.key == model.axes[2], model.inputs)
        (isnothing(ix) || isnothing(iy) || ix == iy) &&
            error("$(model.key): axes $(model.axes) must name two different inputs")
        return ix, iy
    end
    drivers = findall(v -> v.kind == :driver, model.inputs)
    others = findall(v -> v.kind != :driver, model.inputs)
    order = vcat(drivers, others)
    return order[1], order[2]
end

"""
    evaluate(model, values::NamedTuple) -> NamedTuple

Call the model on SI input values. Returns NaN for every output if the model
throws or returns something that is not a NamedTuple with every output key.
"""
function evaluate(model::ParamModel, values::NamedTuple)
    try
        r = model.f(; values...)
        return NamedTuple{_out_keys(model)}(Tuple(Float64(r[o.key]) for o in model.outputs))
    catch err
        err isa InterruptException && rethrow()
        return NamedTuple{_out_keys(model)}(Tuple(NaN for _ in model.outputs))
    end
end

_out_keys(model::ParamModel) = Tuple(o.key for o in model.outputs)

"""
    evaluate_output(model, values::NamedTuple, key::Symbol) -> Float64

One output of the model, NaN if the model throws or the value is not finite.
"""
function evaluate_output(model::ParamModel, values::NamedTuple, key::Symbol)
    z = try
        Float64(model.f(; values...)[key])
    catch err
        err isa InterruptException && rethrow()
        NaN
    end
    return isfinite(z) ? z : NaN
end

defaults(model::ParamModel) =
    NamedTuple{Tuple(v.key for v in model.inputs)}(Tuple(v.default for v in model.inputs))

# ---------------------------------------------------------------------------
# Units
# ---------------------------------------------------------------------------

"""
Unit menus shown in the app. Each menu swaps every factor of a display unit
whose dimension matches the menu (e.g. the `s` in `μmol m⁻² s⁻¹` for "Time").
The temperature menu only applies to bare absolute temperatures; dimensionless
units (ppm, g kg⁻¹, %, m³ m⁻³) are never changed.
"""
const UNIT_MENUS = [
    (title = "Temperature", choices = [u"K", u"°C", u"°F"]),
    (title = "Pressure", choices = [u"Pa", u"hPa", u"kPa", u"bar", u"atm"]),
    (title = "Length", choices = [u"mm", u"cm", u"m", u"km"]),
    (title = "Mass", choices = [u"mg", u"g", u"kg"]),
    (title = "Time", choices = [u"s", u"minute", u"hr", u"d", u"yr"]),
    (title = "Amount", choices = [u"nmol", u"μmol", u"mmol", u"mol"]),
    (title = "Energy", choices = [u"J", u"kJ", u"MJ"]),
]

_menu_dim(menu) = Unitful.dimension(first(menu.choices))

const _TEMPERATURE_DIM = Unitful.dimension(u"K")

# Split a unit into its factors, e.g. μmol m⁻² s⁻¹ -> [(μmol, 1), (m, -2), (s, -1)].
function _factors(u::Unitful.Units)
    N = typeof(u).parameters[1]
    return [
        (Unitful.FreeUnits{(typeof(x)(x.tens, 1 // 1),), Unitful.dimension(typeof(x)(x.tens, 1 // 1)), nothing}(), x.power)
        for x in N
    ]
end

_is_bare_temperature(u) =
    Unitful.dimension(u) == _TEMPERATURE_DIM &&
    (u isa Unitful.ContextUnits || length(typeof(u).parameters[1]) == 1)

"""
    display_unit(v, choices) -> Unitful.Units

The unit to show `v` (a `PVar` or `POut`) in, given the user's menu choices:
`choices[title]` is the chosen unit, or absent for "model default".
"""
function display_unit(v::Union{PVar, POut}, choices::AbstractDict)
    d = v.display
    v.fixed_unit && return d
    isempty(choices) && return d
    dim = Unitful.dimension(d)
    dim == Unitful.NoDims && return d
    if dim == _TEMPERATURE_DIM
        return _is_bare_temperature(d) ? get(choices, "Temperature", d) : d
    end
    # Any other unit that involves a temperature (J mol⁻¹ K⁻¹, K m⁻¹): only
    # swap the non-temperature factors, so affine units never enter a product.
    new = Unitful.NoUnits
    changed = false
    for (f, p) in _factors(d)
        fdim = Unitful.dimension(f)
        idx = findfirst(m -> _menu_dim(m) == fdim && m.title != "Temperature", UNIT_MENUS)
        if !isnothing(idx) && haskey(choices, UNIT_MENUS[idx].title)
            new *= choices[UNIT_MENUS[idx].title]^p
            changed = true
        else
            new *= f^p
        end
    end
    changed || return d
    # A product can cancel to something dimensionless or odd; fall back if so.
    Unitful.dimension(new) == dim || return d
    return new
end

"""
    menus_for(model) -> Vector{String}

Titles of the unit menus that affect at least one input or output of `model`.
"""
function menus_for(model::ParamModel)
    vars = vcat(model.inputs, model.outputs)
    titles = String[]
    for m in UNIT_MENUS
        any(v -> _menu_applies(m, v), vars) && push!(titles, m.title)
    end
    return titles
end

function _menu_applies(menu, v)
    v.fixed_unit && return false
    d = v.display
    dim = Unitful.dimension(d)
    dim == Unitful.NoDims && return false
    if menu.title == "Temperature"
        return dim == _TEMPERATURE_DIM && _is_bare_temperature(d)
    end
    dim == _TEMPERATURE_DIM && return false
    return any(((f, _),) -> Unitful.dimension(f) == _menu_dim(menu), _factors(d))
end

"""
    converter(from, to) -> (a, b)

Coefficients of the affine map `x_to = a * x_from + b` between two units of
the same dimension (all Unitful conversions are affine).
"""
function converter(from::Unitful.Units, to::Unitful.Units)
    c0 = Float64(Unitful.ustrip(to, 0.0 * from))
    c1 = Float64(Unitful.ustrip(to, 1.0 * from))
    return (c1 - c0, c0)
end

const _UNIT_LABELS = Dict{Any, String}(
    Unitful.NoUnits => "–",
    u"μmol/mol" => "ppm",
    u"nmol/mol" => "ppb",
    u"percent" => "%",
    u"°" => "°",
)

# Order of factors in a unit label: "amount/mass/energy per area per time".
const _LABEL_ORDER = [
    Unitful.dimension(u"kg"), Unitful.dimension(u"mol"), Unitful.dimension(u"J"),
    Unitful.dimension(u"W"), Unitful.dimension(u"Pa"), Unitful.dimension(u"m"),
    Unitful.dimension(u"s"), _TEMPERATURE_DIM,
]

"""
    unit_label(u) -> String

Unit as text with superscript exponents, positive powers first, e.g.
`"μmol m⁻² s⁻¹"` or `"μmol m⁻² d⁻¹"`.
"""
function unit_label(u::Unitful.Units)
    haskey(_UNIT_LABELS, u) && return _UNIT_LABELS[u]
    (Unitful.dimension(u) == _TEMPERATURE_DIM || typeof(u).parameters[3] !== nothing) &&
        return sprint(show, u; context = :fancy_exponent => true)
    fs = _factors(u)
    rank(f) = something(findfirst(==(Unitful.dimension(f)), _LABEL_ORDER), length(_LABEL_ORDER) + 1)
    sort!(fs; by = ((f, p),) -> (p < 0, rank(f)))
    parts = map(fs) do (f, p)
        s = sprint(show, f)
        p == 1 ? s : p == 1 // 2 ? "√$s" : string(s, _power(p))
    end
    return join(parts, " ")
end

"""
    fmt(x) -> String

Short human-readable number (3–4 significant digits).
"""
function fmt(x::Real)
    isfinite(x) || return "NaN"
    x == 0 && return "0"
    a = abs(x)
    if 1e-3 <= a < 1e5
        s = string(round(x; sigdigits = 3))
        endswith(s, ".0") && (s = s[1:(end - 2)])
        return s
    end
    e = floor(Int, log10(a))
    m = round(x / 10.0^e; sigdigits = 3)
    if abs(m) >= 10
        m /= 10
        e += 1
    end
    ms = string(m)
    endswith(ms, ".0") && (ms = ms[1:(end - 2)])
    return string(ms, "×10", _superscript(e))
end

const _SUP = Dict(zip("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
_superscript(n::Integer) = map(c -> _SUP[c], string(n))

# Exponent of a unit factor: ², ⁻¹, ½ (for Pa^(1/2)), ⁻½, or ^(p/q).
function _power(p::Real)
    isinteger(p) && return _superscript(Int(p))
    abs(p) == 1 // 2 && return p < 0 ? "⁻½" : "½"
    return "^($(numerator(p))/$(denominator(p)))"
end
