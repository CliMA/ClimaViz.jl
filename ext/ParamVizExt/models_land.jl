# TEMPORARY: the three original models in the new schema, for UI testing.
function _damm(; T, θ, ν, V_ref, Ea, kM_sx, kM_O2, O2_a, p_sx, Csom)
    D_liq, D_oa, T_ref, R = 3.17, 1.67, 288.15, 8.31446261815324
    θ = min(θ, ν)
    θ_a = max(ν - θ, 0.0)
    O2 = D_oa * O2_a * θ_a^(4 / 3)
    Vmax = V_ref * exp(-Ea / R * (1 / T - 1 / T_ref))
    Sx = p_sx * Csom * D_liq * max(θ, 0.0)^3
    return (Rh = Vmax * Sx / (kM_sx + Sx) * O2 / (kM_O2 + O2),)
end
_beer(; PAR, LAI, ρ, k, Ω) = (APAR = PAR * (1 - ρ) * (1 - exp(-k * LAI * Ω)), fAPAR = (1 - ρ) * (1 - exp(-k * LAI * Ω)))

# Farquhar C3 (ported from the previous registry; to be replaced by the validated version)
function _leaf_an_ci(; ci, T, β, LAI, PAR, Vcmax25)
    θs, ld, ρ_leaf, Ω, Γstar25, ΔHΓstar, To, R = 0.6, 0.5, 0.1, 0.69, 4.275e-5, 37830.0, 298.15, 8.31446261815324
    ΔHJmax, θj, ϕ, ΔHVcmax, Kc25, ΔHkc, Ko25, ΔHko, oi, fC3, ΔHRd = 43540.0, 0.9, 0.6, 58520.0, 4.049e-4, 79430.0, 0.2874, 36380.0, 0.209, 0.015, 43390.0
    arr(ΔH) = exp(ΔH * (T - To) / (To * R * T))
    k_ext = ld / max(cos(θs), eps())
    APAR = PAR * (1 - ρ_leaf) * (1 - exp(-k_ext * LAI * Ω))
    Jmax = Vcmax25 * exp(1) * arr(ΔHJmax)
    IPSII = ϕ * APAR / 2
    J = (IPSII + Jmax - sqrt((IPSII + Jmax)^2 - 4 * θj * IPSII * Jmax)) / (2 * θj)
    Vcmax = Vcmax25 * arr(ΔHVcmax)
    Γstar = Γstar25 * arr(ΔHΓstar)
    Kmm = Kc25 * arr(ΔHkc) * (1 + oi / (Ko25 * arr(ΔHko)))
    Ac = Vcmax * (ci - Γstar) / (ci + Kmm)
    Aj = J * (ci - Γstar) / (4 * (ci + 2 * Γstar))
    Rd = fC3 * Vcmax25 * β * arr(ΔHRd)
    return (An = max(0, β * min(Ac, Aj) - Rd), Ac = Ac, Aj = Aj, Rd = Rd)
end

const LAND_MODELS = [
    ParamModel(
        key = "damm_model", domain = :land, label = "Heterotrophic respiration (DAMM)",
        description = "Soil microbial respiration.", source = "ClimaLand.jl",
        inputs = [
            inp(:T, "Tₛ", "Soil temperature", u"K", 293.15, (273.15, 323.15); display = u"°C", kind = :driver),
            inp(:θ, "θ", "Soil moisture", NoUnits, 0.25, (0.0, 0.6); kind = :driver),
            inp(:ν, "ν", "Porosity", NoUnits, 0.5, (0.3, 0.7)),
            inp(:V_ref, "V_ref", "Reference rate", u"kg/m^3/s", 2.5e-7, (1e-8, 1e-6); log = true),
            inp(:Ea, "Eₐ", "Activation energy", u"J/mol", 40e3, (20e3, 80e3); display = u"kJ/mol"),
            inp(:kM_sx, "kM_sx", "Michaelis constant (soil C)", u"kg/m^3", 0.3, (0.05, 0.6)),
            inp(:kM_O2, "kM_O₂", "Michaelis constant (O₂)", NoUnits, 0.004, (4e-4, 0.04); log = true),
            inp(:O2_a, "O₂_a", "O₂ fraction in soil air", NoUnits, 0.2095, (0.05, 0.4)),
            inp(:p_sx, "p_sx", "Soluble fraction", NoUnits, 0.024, (0.002, 0.25); log = true),
            inp(:Csom, "C_som", "Soil organic carbon", u"kg/m^3", 5.0, (1.0, 10.0)),
        ],
        outputs = [out(:Rh, "Rₕ", "Heterotrophic respiration", u"kg/m^3/s"; display = u"mg/m^3/s")],
        f = _damm,
    ),
    ParamModel(
        key = "beer", domain = :land, label = "Canopy absorbed PAR (Beer–Lambert)",
        description = "APAR.", source = "ClimaLand.jl",
        inputs = [
            inp(:PAR, "PAR", "Incident PAR", u"mol/m^2/s", 1000e-6, (0, 2000e-6); display = u"μmol/m^2/s", kind = :driver),
            inp(:LAI, "LAI", "Leaf area index", NoUnits, 3.0, (0, 10); kind = :driver),
            inp(:ρ, "ρ", "Canopy reflectance", NoUnits, 0.1, (0, 1)),
            inp(:k, "K", "Extinction coefficient", NoUnits, 0.5, (0, 1)),
            inp(:Ω, "Ω", "Clumping index", NoUnits, 0.7, (0, 1)),
        ],
        outputs = [out(:APAR, "APAR", "Absorbed PAR", u"mol/m^2/s"; display = u"μmol/m^2/s"), out(:fAPAR, "fAPAR", "Absorbed fraction", NoUnits; display = u"percent")],
        f = _beer,
    ),
    ParamModel(
        key = "leaf_an_ci", domain = :land, label = "Leaf net photosynthesis vs cᵢ (Farquhar C3)",
        description = "Net assimilation An = max(0, β min(Ac, Aj) − Rd).", source = "ClimaLand.jl",
        inputs = [
            inp(:ci, "cᵢ", "Intercellular CO₂", NoUnits, 400e-6, (100e-6, 1000e-6); display = u"μmol/mol", kind = :driver),
            inp(:T, "T", "Leaf temperature", u"K", 298.15, (273.15, 323.15); display = u"°C", kind = :driver),
            inp(:β, "β", "Moisture stress", NoUnits, 1.0, (0, 1)),
            inp(:LAI, "LAI", "Leaf area index", NoUnits, 3.0, (0.5, 10)),
            inp(:PAR, "PAR", "Incident PAR", u"mol/m^2/s", 1000e-6, (0, 2000e-6); display = u"μmol/m^2/s"),
            inp(:Vcmax25, "Vcmax25", "Vcmax at 25 °C", u"mol/m^2/s", 5e-5, (1e-5, 1.5e-4); display = u"μmol/m^2/s"),
        ],
        outputs = [
            out(:An, "Aₙ", "Net assimilation", u"mol/m^2/s"; display = u"μmol/m^2/s"),
            out(:Ac, "A_c", "Rubisco-limited rate", u"mol/m^2/s"; display = u"μmol/m^2/s"),
            out(:Aj, "A_j", "Light-limited rate", u"mol/m^2/s"; display = u"μmol/m^2/s"),
            out(:Rd, "R_d", "Leaf dark respiration", u"mol/m^2/s"; display = u"μmol/m^2/s"),
        ],
        f = _leaf_an_ci,
    ),
]
