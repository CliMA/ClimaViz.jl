# TEMPORARY placeholder for UI testing.
function _esat(; T, p, q)
    es = 611.2 * exp(17.67 * (T - 273.15) / (T - 29.65))
    ε = 0.622
    qs = ε * es / (p - (1 - ε) * es)
    return (es = es, qs = qs, RH = q / qs, θ = T * (1e5 / p)^0.2857)
end
const ATMOS_MODELS = [
    ParamModel(
        key = "tmp_esat", domain = :atmos, label = "Saturation (placeholder)",
        description = "Placeholder (Bolton-type formula) until the Thermodynamics.jl version lands.", source = "placeholder",
        inputs = [
            inp(:T, "T", "Air temperature", u"K", 290, (230, 320); display = u"°C", kind = :driver),
            inp(:p, "p", "Pressure", u"Pa", 9e4, (2e4, 1.05e5); display = u"hPa", kind = :driver),
            inp(:q, "q", "Specific humidity", NoUnits, 0.008, (0, 0.03); display = u"g/kg"),
        ],
        outputs = [out(:qs, "q_sat", "Saturation specific humidity", NoUnits; display = u"g/kg"), out(:es, "e_s", "Saturation vapour pressure", u"Pa"; display = u"hPa"), out(:RH, "RH", "Relative humidity", NoUnits; display = u"percent"), out(:θ, "θ", "Potential temperature", u"K")],
        f = _esat,
    ),
]
