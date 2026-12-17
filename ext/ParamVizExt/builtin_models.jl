using Unitful: K, °C, mol, μmol, m, s, kg, mg, J, NoUnits

const _FT = Float64
const _R_GAS = _FT(8.31446261815324)
# (from, to) unit pair for dimensionless quantities: no conversion
const _NO_UNITS = (NoUnits, NoUnits)

"""
    ParamModel(label, description, f, setup)

A built-in parameterisation shown in the ParamViz selector app.

- `label`: name shown in the dropdown.
- `description`: one-line summary shown under the dropdown.
- `f`: the model, called as `f(drivers..., parameters..., constants...)`
  with every argument in its "from" (SI) unit; returns the output in its
  "from" unit.
- `setup`: zero-argument function returning `(inputs::Inputs, output::Output)`.
"""
struct ParamModel
    label::String
    description::String
    f::Function
    setup::Function
end

# `param_dashboard` evaluates `f(drivers, parameters, constants)` on tuples.
_splatted(f) = (d, p, c) -> f(d..., p..., c...)

# ---------------------------------------------------------------------------
# Heterotrophic respiration — DAMM (Dual Arrhenius Michaelis-Menten)
# ---------------------------------------------------------------------------

function damm_rh(
    Tₛ, θ,                                            # drivers
    ν, V_ref_sx, Ea_sx, kM_sx, kM_O₂, O₂_a, p_sx, Csom, # parameters
    D_liq, D_oa, T_ref_sx, R_gas,                      # constants
)
    FT = typeof(Tₛ)
    θ = min(θ, ν) # θ cannot exceed porosity
    # O₂ availability (Millington-Quirk tortuosity)
    θ_a = max(ν - θ, FT(0))
    O2_avail = D_oa * O₂_a * θ_a^(FT(4 / 3))
    # centered Arrhenius
    Vmax = V_ref_sx * exp(-Ea_sx / R_gas * (FT(1) / Tₛ - FT(1) / T_ref_sx))
    Sx = p_sx * Csom * D_liq * max(θ, FT(0))^3
    MM_sx = Sx / (kM_sx + Sx)
    MM_o2 = O2_avail / (kM_O₂ + O2_avail)
    return Vmax * MM_sx * MM_o2
end

function _damm_setup()
    FT = _FT
    drivers = Drivers(
        ("Tₛ (°C)", "θ (m³ m⁻³)"),
        (FT.([273, 323]), FT.([0.0, 1.0])),
        ((K, °C), (m^3 * m^-3, m^3 * m^-3)),
    )
    parameters = Parameters(
        (
            "Soil porosity, ν (m³ m⁻³)",
            "Reference respiration rate at T_ref_sx, V_ref_sx (kg C m⁻³ s⁻¹)",
            "Activation energy, Ea_sx (J mol⁻¹)",
            "Michaelis constant for soil, kM_sx (kg C m⁻³)",
            "Michaelis constant for O₂, kM_O₂ (m³ m⁻³)",
            "Volumetric fraction of O₂ in the soil air, O₂_a (dimensionless)",
            "Fraction of soil carbon that is considered soluble, p_sx (dimensionless)",
            "Soil organic C, Csom (kg C m⁻³)",
        ),
        (# ranges centered around ClimaLand defaults
            FT.([0.0, 1.0]),    # ν (site-specific)
            FT.([1e-8, 1e-6]),  # V_ref_sx (default 2.526e-7)
            FT.([20e3, 80e3]),  # Ea_sx (default 40000)
            FT.([0.05, 0.6]),   # kM_sx (default 0.3)
            FT.([4e-4, 0.04]),  # kM_O₂ (default 0.004)
            FT.([0.05, 0.4]),   # O₂_a (default 0.2095)
            FT.([0.002, 0.25]), # p_sx (default 0.024)
            FT.([1.0, 10.0]),   # Csom (site-specific)
        ),
        (
            (m^3 * m^-3, m^3 * m^-3),
            (kg * m^-3 * s^-1, kg * m^-3 * s^-1),
            (J * mol^-1, J * mol^-1),
            (kg * m^-3, kg * m^-3),
            (m^3 * m^-3, m^3 * m^-3),
            _NO_UNITS,
            _NO_UNITS,
            (kg * m^-3, kg * m^-3),
        ),
    )
    constants = Constants(
        (
            "Diffusivity of soil C substrate in liquid (unitless)",
            "Diffusion coefficient of oxygen in air (unitless)",
            "Reference temperature for centered Arrhenius, T_ref_sx (K)",
            "Universal gas constant (J mol⁻¹ K⁻¹)",
        ),
        (FT(3.17), FT(1.67), FT(288.15), _R_GAS),
    )
    output = Output(
        "Rh (mg C m⁻³ s⁻¹)",
        [0, 1e-6],
        (kg * m^-3 * s^-1, mg * m^-3 * s^-1),
    )
    return Inputs(drivers, parameters, constants), output
end

# ---------------------------------------------------------------------------
# Canopy absorbed PAR — Beer-Lambert
# ---------------------------------------------------------------------------

beer_apar(PAR, LAI, ρ_leaf, k_ext, Ω) =
    PAR * (1 - ρ_leaf) * (1 - exp(-k_ext * LAI * Ω))

function _beer_setup()
    FT = _FT
    drivers = Drivers(
        ("PAR (μmol m⁻² s⁻¹)", "LAI (m² m⁻²)"),
        (FT.([0, 1500e-6]), FT.([0, 10])),
        ((mol * m^-2 * s^-1, μmol * m^-2 * s^-1), (m^2 * m^-2, m^2 * m^-2)),
    )
    parameters = Parameters(
        (
            "Canopy reflectance, ρ_leaf",
            "Extinction coefficient, K",
            "Clumping index, Ω",
        ),
        (FT.([0, 1]), FT.([0, 1]), FT.([0, 1])),
        (_NO_UNITS, _NO_UNITS, _NO_UNITS),
    )
    constants = Constants((), ())
    output = Output(
        "APAR (μmol m⁻² s⁻¹)",
        [0, 1500e-6],
        (mol * m^-2 * s^-1, μmol * m^-2 * s^-1),
    )
    return Inputs(drivers, parameters, constants), output
end

# ---------------------------------------------------------------------------
# Leaf net photosynthesis vs intercellular CO₂ — Farquhar (C3)
# Formulas follow ClimaLand's `*_farquhar` functions (Bonan 2019, Table 11.5).
# ---------------------------------------------------------------------------

function leaf_an_ci(
    ci, T,                                       # drivers
    β, LAI, PAR, Vcmax25,                        # parameters
    θs, ld, ρ_leaf, Ω, Γstar25, ΔHΓstar, To, R,  # constants...
    ΔHJmax, θj, ϕ, ΔHVcmax, Kc25, ΔHkc, Ko25, ΔHko, oi, fC3, ΔHRd,
)
    arrhenius(ΔH) = exp(ΔH * (T - To) / (To * R * T))
    # Beer-Lambert canopy absorbed PAR, constant G = ld
    k_ext = ld / max(cos(θs), eps(typeof(θs)))
    APAR = PAR * (1 - ρ_leaf) * (1 - exp(-k_ext * LAI * Ω))
    # electron transport
    Jmax = Vcmax25 * exp(1) * arrhenius(ΔHJmax)
    IPSII = ϕ * APAR / 2
    J = (IPSII + Jmax - sqrt((IPSII + Jmax)^2 - 4 * θj * IPSII * Jmax)) / (2 * θj)
    # temperature-dependent coefficients
    Vcmax = Vcmax25 * arrhenius(ΔHVcmax)
    Γstar = Γstar25 * arrhenius(ΔHΓstar)
    Kmm = Kc25 * arrhenius(ΔHkc) * (1 + oi / (Ko25 * arrhenius(ΔHko)))
    # Rubisco- and light-limited assimilation, dark respiration
    Ac = Vcmax * (ci - Γstar) / (ci + Kmm)
    Aj = J * (ci - Γstar) / (4 * (ci + 2 * Γstar))
    Rd = fC3 * Vcmax25 * β * arrhenius(ΔHRd)
    return max(0, β * min(Ac, Aj) - Rd)
end

function _leaf_an_ci_setup()
    FT = _FT
    drivers = Drivers(
        ("cᵢ (ppm)", "T (°C)"),
        (FT.([1e-4, 1e-3]), FT.([273, 323])),
        ((mol / mol, μmol / mol), (K, °C)),
    )
    parameters = Parameters(
        (
            "Moisture stress, β",
            "Leaf area index, LAI (m² m⁻²)",
            "Photosynthetic radiation, PAR (μmol m⁻² s⁻¹)",
            "Vcmax25 (μmol m⁻² s⁻¹)",
        ),
        (FT.([0, 1]), FT.([1, 10]), FT.([0, 1500e-6]), FT.([1e-5, 1e-4])),
        (
            _NO_UNITS,
            (m^2 * m^-2, m^2 * m^-2),
            (mol * m^-2 * s^-1, μmol * m^-2 * s^-1),
            (mol * m^-2 * s^-1, μmol * m^-2 * s^-1),
        ),
    )
    constants = Constants(
        (
            "Sun zenith angle, θs (rad)",
            "Leaf angle distribution, ld",
            "PAR canopy reflectance, ρ_leaf",
            "Clumping index, Ω",
            "CO₂ compensation point at 25 °C, Γstar25 (mol mol⁻¹)",
            "Activation energy of Γstar, ΔHΓstar (J mol⁻¹)",
            "Reference temperature, To (K)",
            "Universal gas constant, R (J mol⁻¹ K⁻¹)",
            "Activation energy of Jmax, ΔHJmax (J mol⁻¹)",
            "Curvature parameter, θj",
            "Quantum yield of photosystem II, ϕ",
            "Activation energy of Vcmax, ΔHVcmax (J mol⁻¹)",
            "Michaelis-Menten constant for CO₂ at 25 °C, Kc25 (mol mol⁻¹)",
            "Activation energy of Kc, ΔHkc (J mol⁻¹)",
            "Michaelis-Menten constant for O₂ at 25 °C, Ko25 (mol mol⁻¹)",
            "Activation energy of Ko, ΔHko (J mol⁻¹)",
            "Intercellular O₂ mixing ratio, oi (mol mol⁻¹)",
            "Dark respiration factor, fC3",
            "Activation energy of Rd, ΔHRd (J mol⁻¹)",
        ),
        (# Ozark site values
            FT(0.6), FT(0.5), FT(0.1), FT(0.69), FT(4.275e-5), FT(37830),
            FT(298.15), _R_GAS, FT(43540), FT(0.9), FT(0.6), FT(58520),
            FT(4.049e-4), FT(79430), FT(0.2874), FT(36380), FT(0.209),
            FT(0.015), FT(43390),
        ),
    )
    output = Output(
        "An (μmol m⁻² s⁻¹)",
        [0, 20e-6],
        (mol * m^-2 * s^-1, μmol * m^-2 * s^-1),
    )
    return Inputs(drivers, parameters, constants), output
end

# ---------------------------------------------------------------------------
# Registry and selector app
# ---------------------------------------------------------------------------

const BUILTIN_MODELS = [
    "damm_model" => ParamModel(
        "Heterotrophic respiration (DAMM)",
        "Soil microbial respiration from the Dual Arrhenius and Michaelis-Menten model (Davidson et al. 2012), as in ClimaLand.",
        damm_rh,
        _damm_setup,
    ),
    "beer" => ParamModel(
        "Canopy absorbed PAR (Beer-Lambert)",
        "APAR = PAR (1 − ρ_leaf) (1 − exp(−K LAI Ω)).",
        beer_apar,
        _beer_setup,
    ),
    "leaf_an_ci" => ParamModel(
        "Leaf net photosynthesis vs cᵢ (Farquhar C3)",
        "Net assimilation An = max(0, β min(Ac, Aj) − Rd) as a function of intercellular CO₂ and temperature (Bonan 2019, Table 11.5), as in ClimaLand.",
        leaf_an_ci,
        _leaf_an_ci_setup,
    ),
]

const _DROPDOWN_STYLE = Bonito.Styles(
    "font-size" => "1rem", "padding" => "6px 8px",
    "border-radius" => "4px", "cursor" => "pointer",
)

"""
    paramviz_app(initial::Int = 1)

A Bonito `App` with a dropdown listing every model in `BUILTIN_MODELS`; picking
one rebuilds the sliders and figure for that model. `initial` is the index of
the model shown first.
"""
function paramviz_app(initial::Int = 1)
    return App() do
        labels = [model.label for (_, model) in BUILTIN_MODELS]
        menu = Bonito.Dropdown(labels; index = initial, style = _DROPDOWN_STYLE)
        panel = map(menu.option_index) do i
            model = last(BUILTIN_MODELS[i])
            inputs, output = model.setup()
            DOM.div(
                DOM.p(model.description; style = "margin: 4px 0 8px 0; color: #555"),
                _param_panel(_splatted(model.f), inputs, output),
            )
        end
        header = DOM.div(
            DOM.span("Parameterisation:"; style = "font-size: 16px; font-weight: bold; margin-right: 8px"),
            menu;
            style = "display: flex; align-items: center; padding: 8px 0",
        )
        return DOM.div(header, panel; style = "padding: 8px 16px")
    end
end

function ClimaViz.dashboard_paramviz(
    model_name::String = first(first(BUILTIN_MODELS));
    ip::String = "127.0.0.1",
    port::Int = 9384,
    proxy_url::String = "",
)
    names = first.(BUILTIN_MODELS)
    initial = findfirst(==(model_name), names)
    isnothing(initial) &&
        error("Unknown model: $(repr(model_name)). Available: $(names)")
    server = Bonito.Server(ip, port; proxy_url)
    Bonito.route!(server, "/" => paramviz_app(initial))
    println("ParamViz dashboard running at http://$ip:$port")
    return server
end
