# Reference check of the ParamViz land models (ext/ParamVizExt/models_land.jl)
# against ClimaLand main.
#
#     julia --project=test/paramviz_reference/land -e 'using Pkg; Pkg.instantiate()'
#     julia --project=test/paramviz_reference/land test/paramviz_reference/land/runtests.jl
#
# Each reference below rebuilds a model's outputs by calling the ClimaLand
# functions the model transcribes, with parameters from ClimaLand's parameter
# structs and its TOML dictionary (ClimaParams overridden by ClimaLand's
# toml/default_parameters.toml). Slider parameters are passed to ClimaLand as
# struct fields or keyword arguments, so they are randomised on both sides.
# Outputs that ClimaLand does not expose (DAMM's Michaelis-Menten factors MM_sx
# and MM_o2, the van Genuchten pF, the TOPMODEL f_sat) are not returned, so
# they are not compared.

include(joinpath(@__DIR__, "..", "harness.jl"))

using ClimaLand, ClimaParams
import ClimaLand.Parameters as LP
import ClimaLand.Canopy as Cn
import ClimaLand.Soil as Sl
import ClimaLand.Soil.Biogeochemistry as BGC
import ClimaLand.Snow as Sn
import ClimaLand.Soil.Runoff as Ro

const FT = Float64
const td = LP.create_toml_dict(FT)
const earth_param_set = LP.LandParameters(td)
const R = LP.gas_constant(earth_param_set)
const ρg = LP.ρ_cloud_liq(earth_param_set) * LP.grav(earth_param_set)

@info "ClimaLand $(pkgversion(ClimaLand)), ClimaParams $(pkgversion(ClimaParams))"

"Copy of the immutable struct `obj` with the fields in `kw` replaced."
function with(obj; kw...)
    T = typeof(obj)
    return T((haskey(kw, f) ? kw[f] : getfield(obj, f) for f in fieldnames(T))...)
end

blend(x1, x2, w) = w * x1 + (1 - w) * x2

# ---------------------------------------------------------------------------
# Soil biogeochemistry
# ---------------------------------------------------------------------------

const soilco2_params = BGC.SoilCO2ModelParameters(td)

# DAMM. The model takes the pore-air O₂ fraction as an input (prognostic in
# ClimaLand) and clamps θ to the porosity, so the same is done here.
function ref_damm(; T_soil, θ_l, Csom, ν, V_ref_sx, Ea_sx, kM_sx, kM_o2, p_sx, O2_f)
    p = with(soilco2_params; V_ref_sx, Ea_sx, kM_sx, kM_o2, p_sx)
    θ = min(θ_l, ν)
    O2_avail = BGC.o2_availability(O2_f, BGC.volumetric_air_content(θ, ν), p.D_oa)
    return (; Rh = BGC.microbe_source(T_soil, θ, Csom, O2_avail, p))
end

# Soil CO₂/O₂ diffusivity, with θ_a100 and b from the van Genuchten closure as
# in the SoilCO2 model's drivers.
function ref_soil_gas(; T_soil, θ_w, P_sfc, ν, θ_r, α, n)
    vg = Sl.vanGenuchten{FT}(; α, n)
    θ_a100 = BGC.air_filled_porosity_100cm(vg, ν, θ_r)
    b = Sl.approximate_ψ_S_slope(vg)
    return (;
        D_co2 = BGC.co2_diffusivity(T_soil, θ_w, P_sfc, θ_a100, b, ν, soilco2_params),
        D_o2 = BGC.o2_diffusivity(T_soil, θ_w, P_sfc, θ_a100, b, ν, soilco2_params),
        θ_a = BGC.volumetric_air_content(θ_w, ν),
    )
end

# ---------------------------------------------------------------------------
# Canopy radiative transfer
# ---------------------------------------------------------------------------

const α_stem_PAR = td["stem_PAR_reflectance"]

function ref_beer(; PAR, LAI, θs, α_leaf, Ω, χl, α_g, SAI)
    α = Cn.plant_area_weighted(α_leaf, α_stem_PAR, LAI, SAI)
    fr = Cn.canopy_sw_rt_beer_lambert(Cn.CLMGFunction(χl), cos(θs), Ω, α, LAI + SAI, α_g)
    fAPAR = fr.abs * Cn.leaf_absorption_fraction(LAI, SAI)
    return (; APAR = PAR * fAPAR, fAPAR, albedo = fr.refl, trans = fr.trans)
end

function ref_env_beer(; PAR, LAI, θs, f_diff, α_leaf, α_g, K_diff, f_h, sum_fvh)
    G = Cn.EnvGFunction{FT}(f_h, sum_fvh)
    fr = Cn.canopy_sw_rt_env_beer_lambert(G, K_diff, f_diff, cos(θs), α_leaf, LAI, α_g)
    return (; APAR = PAR * fr.abs, fAPAR = fr.abs, albedo = fr.refl, trans = fr.trans)
end

# ---------------------------------------------------------------------------
# Photosynthesis and stomatal conductance
# ---------------------------------------------------------------------------

# Farquhar C3 at a prescribed cᵢ. Ac, Aj and Rd come from the component
# functions. An comes from ClimaLand's composite
# `gross_leaf_photosynthesis_at_a_point_Farquhar`, which diagnoses cᵢ from cₐ
# and the Medlyn term m as max(cₐ(1 − 1/m), Γ*): with m = 2 and cₐ = 2cᵢ it
# uses the prescribed cᵢ whenever cᵢ > Γ* (below Γ*, the component chain).
function ref_leaf_an_ci(; ci, T, APAR, Vcmax25, β)
    p = Cn.FarquharParameters(td; fractional_c3 = 1.0, Vcmax25)
    (; Γstar25, ΔHJmax, ΔHVcmax, ΔHΓstar, fC3, fC4, ΔHRd, To, θj, ϕ, oi, Kc25, Ko25, ΔHkc,
        ΔHko, Q10, s1, s2, s3, s4, s5, s6, E, is_c3) = p
    Jmax = Cn.max_electron_transport_farquhar(Vcmax25, ΔHJmax, T, To, R)
    J = Cn.electron_transport_farquhar(APAR, Jmax, θj, ϕ)
    Vcmax = Cn.compute_Vcmax_farquhar(is_c3, Vcmax25, T, R, To, ΔHVcmax, Q10, s1, s2, s3, s4)
    Γstar = Cn.co2_compensation_farquhar(Γstar25, ΔHΓstar, T, To, R)
    Aj = Cn.light_assimilation_farquhar(is_c3, J, ci, Γstar, APAR, E)
    Kmm = Cn.MM_Kc(Kc25, ΔHkc, T, To, R) * (1 + oi / Cn.MM_Ko(Ko25, ΔHko, T, To, R))
    Ac = Cn.rubisco_assimilation_farquhar(is_c3, Vcmax, ci, Γstar, Kmm)
    Rd = Cn.dark_respiration_farquhar(is_c3, Vcmax25, β, T, R, To, fC3, ΔHRd, Q10, s5, s6, fC4)
    A = if ci > Γstar
        Cn.gross_leaf_photosynthesis_at_a_point_Farquhar(T, APAR, 2ci, 2.0, R, Vcmax25, is_c3,
            Γstar25, ΔHJmax, ΔHVcmax, ΔHΓstar, fC3, fC4, To, θj, ϕ, oi, Kc25, Ko25, ΔHkc, ΔHko,
            Q10, s1, s2, s3, s4, s5, s6, E)
    else
        Cn.gross_photosynthesis(Ac, Aj)
    end
    return (; An = Cn.net_photosynthesis(A * β, Rd), Ac, Aj, Rd)
end

# P-model as in `update_photosynthesis!`: optimal capacities at βm = 1, taken
# as fully acclimated, then the instantaneous rates with βm; growth
# temperature = canopy temperature. χ is checked against
# `compute_full_pmodel_outputs`. The default PModel uses the temperature-
# dependent quantum yield.
const pmodel_constants = Cn.PModelConstants(td)
pmodel_parameters(β_c3) = Cn.PModelParameters(;
    cstar = td["pmodel_cstar"], β_c3, β_c4 = td["pmodel_β_c4"],
    temperature_dep_yield = true,
    ϕ0_c3 = td["pmodel_ϕ0_c3"], ϕ0_c4 = td["pmodel_ϕ0_c4"],
    ϕa0_c3 = td["pmodel_ϕa0_c3"], ϕa1_c3 = td["pmodel_ϕa1_c3"], ϕa2_c3 = td["pmodel_ϕa2_c3"],
    ϕa0_c4 = td["pmodel_ϕa0_c4"], ϕa1_c4 = td["pmodel_ϕa1_c4"], ϕa2_c4 = td["pmodel_ϕa2_c4"],
    α = td["pmodel_α"],
)
function ref_pmodel(; T, VPD, APAR, ca, P_air, βm, fractional_c3, β_c3)
    params = pmodel_parameters(β_c3)
    c = pmodel_constants
    opt = Cn.compute_optimal_capacities(params, c, T, P_air, VPD, ca, 1.0, APAR, T)
    inst = Cn.compute_blended_pmodel_photosynthesis(opt, fractional_c3, P_air, VPD, ca, T,
        APAR, βm, params, c, T)
    full = Cn.compute_full_pmodel_outputs(params, c, T, P_air, VPD, ca, βm, APAR; fractional_c3)
    return (;
        GPP = inst.GPP, An = inst.An, Rd = inst.Rd, gs_co2 = inst.gs_co2,
        χ = full.ci / full.ca,
        Vcmax25 = blend(opt.Vcmax25_c3, opt.Vcmax25_c4, fractional_c3),
        Jmax25 = blend(opt.Jmax25_c3, opt.Jmax25_c4, fractional_c3),
    )
end

# Medlyn. ClimaLand computes the VPD from (T, P, q) with Thermodynamics.jl, so
# `medlyn_case` draws q (up to 120% of saturation, which exercises the VPD
# clipping), computes that VPD, and gives it to the model.
const thermo_params = LP.thermodynamic_parameters(earth_param_set)
const TD = Cn.Thermodynamics
const farquhar_params = Cn.FarquharParameters(td; fractional_c3 = 1.0, Vcmax25 = 5e-5)
function medlyn_case(rng, x)
    ρ = x.P_air / (TD.Parameters.R_d(thermo_params) * x.T_air)
    q = rand(rng) * 1.2 * TD.q_vap_saturation(thermo_params, x.T_air, ρ, TD.Liquid())
    VPD = TD.vapor_pressure_deficit(thermo_params, x.T_air, x.P_air, q)
    return merge(x, (; VPD = max(VPD, 0.0))), q
end
function ref_medlyn(q; VPD, An, g1, g0, ca, LAI, T_air, P_air)
    p = Cn.MedlynConductanceParameters(td; g1, g0)
    m = Cn.medlyn_term(g1, T_air, P_air, q, thermo_params)
    gs = Cn.medlyn_conductance(g0, p.Drel, m, An, ca)
    g_ms = Cn.conductance_molar_flux_to_m_per_s(gs, T_air, R, P_air)
    (; Γstar25, ΔHΓstar, To) = farquhar_params
    Γstar = Cn.co2_compensation_farquhar(Γstar25, ΔHΓstar, T_air, To, R)
    return (;
        gs,
        r_canopy = 1 / (g_ms * max(LAI, sqrt(eps(FT)))),
        ci = Cn.intercellular_co2_farquhar(ca, Γstar, m),
    )
end

# ---------------------------------------------------------------------------
# Moisture stress and plant hydraulics
# ---------------------------------------------------------------------------

# Tuzet at a leaf water potential equal to the soil matric potential (the
# SteadyStateModel with prescribed ground), and the piecewise model with its
# thresholds from the van Genuchten curve.
function ref_soil_moisture_stress(; θ, n, α, ν, θ_r, pc, sc, c, ψ_wilt)
    vg = Sl.vanGenuchten{FT}(; α, n)
    S = max(min(Sl.effective_saturation(ν, θ, θ_r), 1), eps(FT))
    ψ = Sl.matric_potential(vg, S)
    tuzet = Cn.TuzetMoistureStressModel{FT}(td; sc, pc)
    θ_high, θ_low = Cn.piecewise_moisture_stress_thresholds(ν, θ_r, vg, ψ_wilt)
    return (;
        β_tuzet = Cn.compute_tuzet_moisture_stress(ψ * ρg, tuzet.pc, tuzet.sc),
        β_piecewise = Cn.compute_piecewise_moisture_stress(θ_high, θ_low, c, θ),
    )
end

# The model takes potentials in Pa; ClimaLand's Weibull curve and water flux use
# water head in m (ψ / ρg), and the Tuzet factor ψ·ρ·g.
function ref_plant_hydraulics(; ψ_leaf, ψ_stem, K_sat, ψ63, c, Δz, pc, sc)
    w = Cn.Weibull(td; K_sat_plant = K_sat, ψ63 = ψ63 / ρg, c)
    K_leaf = Cn.hydraulic_conductivity(w, ψ_leaf / ρg)
    K_stem = Cn.hydraulic_conductivity(w, ψ_stem / ρg)
    return (;
        flux = Cn.water_flux(0.0, Δz, ψ_stem / ρg, ψ_leaf / ρg, K_stem, K_leaf),
        K_leaf,
        PLC = 1 - K_leaf / K_sat,
        βm = Cn.compute_tuzet_moisture_stress(ψ_leaf / ρg * ρg, pc, sc),
    )
end

# ---------------------------------------------------------------------------
# Soil hydrology and heat
# ---------------------------------------------------------------------------

soil_parameters(; ν, ν_ss_om = 0.0, ν_ss_quartz = 0.0, ν_ss_gravel = 0.0,
    hydrology_cm = Sl.vanGenuchten{FT}(; α = 3.6, n = 1.56), K_sat = 1e-6, θ_r = 0.05) =
    Sl.EnergyHydrologyParameters(td; ν, ν_ss_om, ν_ss_quartz, ν_ss_gravel, hydrology_cm,
        K_sat, S_s = 1e-3, θ_r)

# ψ and K as in the EnergyHydrology `update_aux!`, with θ_l as ϑ_l.
function ref_van_genuchten(; θ_l, T, θ_i, ν, θ_r, α, n, K_sat)
    vg = Sl.vanGenuchten{FT}(; α, n)
    p = soil_parameters(; ν, hydrology_cm = vg, K_sat, θ_r)
    θ_liq = Sl.volumetric_liquid_fraction(θ_l, ν - θ_i, θ_r)
    K = Sl.impedance_factor(θ_i / (θ_liq + θ_i - θ_r), p.Ω) *
        Sl.viscosity_factor(T, p.γ, p.γT_ref) *
        Sl.hydraulic_conductivity(vg, K_sat, Sl.effective_saturation(ν, θ_l, θ_r))
    return (; ψ = Sl.pressure_head(vg, θ_r, θ_l, ν - θ_i, p.S_s), K)
end

# Balland & Arp, at the same physical clamps as the model applies.
function ref_balland_arp(; θ_l, θ_i, ν, ν_ss_om, ν_ss_quartz, ν_ss_gravel)
    θ_l = min(θ_l, ν)
    θ_i = min(θ_i, ν - θ_l)
    ν_ss_quartz = min(ν_ss_quartz, 1 - ν_ss_om)
    ν_ss_gravel = min(ν_ss_gravel, 1 - ν_ss_om - ν_ss_quartz)
    p = soil_parameters(; ν, ν_ss_om, ν_ss_quartz, ν_ss_gravel)
    S_r = Sl.relative_saturation(θ_l, θ_i, ν)
    K_e = Sl.kersten_number(θ_i, S_r, p.α, p.β, ν_ss_om, ν_ss_quartz, ν_ss_gravel)
    κ = Sl.thermal_conductivity(p.κ_dry, K_e, Sl.κ_sat(θ_l, θ_i, p.κ_sat_unfrozen, p.κ_sat_frozen))
    ρc = Sl.volumetric_heat_capacity(θ_l, θ_i, p.ρc_ds, p.earth_param_set)
    return (; κ, K_e, ρc, D_T = κ / ρc)
end

# TOPMODEL (RichardsModel variant: infiltration capacity −K_sat, no frozen
# layers). The model reports fluxes as positive magnitudes. f_sat itself is a
# lazy-field getter in ClimaLand; it is checked through `infiltration`.
function ref_topmodel_runoff(; z∇, P, f_max, f_over, R_sb, K_sat, depth)
    infiltration = Ro.topmodel_surface_infiltration(f_max, f_over, z∇, -K_sat, -P)
    R_ss = Ro.topmodel_ss_flux(R_sb, f_over, max(depth - z∇, 0.0), z∇, max(depth, sqrt(eps(FT))))
    return (; R_s = abs(-P - infiltration), infiltration = -infiltration, R_ss)
end

# ---------------------------------------------------------------------------
# Snow (the in-place updaters are driven with 1-element arrays)
# ---------------------------------------------------------------------------

function ref_snow_albedo(; θs, ρ_snow, α_0, Δα, k, β, x0)
    model = Sn.ZenithAngleAlbedoModel(α_0, Δα, k; β, x0)
    α = [0.0]
    p = (; snow = (; ρ_snow = [ρ_snow]), drivers = (; cosθs = [cos(θs)]))
    Sn.update_snow_albedo!(α, model, nothing, p, 0.0, earth_param_set)
    return (; α_snow = α[1])
end

function ref_snow_cover_fraction(; z_snow, horz_degree_res, β0, γ, β_min, z0)
    model = Sn.WuWuSnowCoverFractionModel(γ, β0, β_min, horz_degree_res; z0)
    p = (; snow = (; snow_cover_fraction = [0.0], z_snow = [z_snow]))
    Sn.update_snow_cover_fraction!(p, model, nothing, 0.0, earth_param_set, (:snow,))
    return (; scf = p.snow.snow_cover_fraction[1], β_scf = model.β_scf)
end

const sturm = Sn.SturmSnowConductivityModel(td)
const jordan = Sn.JordanSnowConductivityModel(td)
function ref_snow_thermal(; ρ_snow, z_snow)
    κ = Sn.snow_thermal_conductivity(sturm, ρ_snow, earth_param_set)
    return (;
        κ_snow = κ,
        κ_jordan = Sn.snow_thermal_conductivity(jordan, ρ_snow, earth_param_set),
        d0 = Sn.diurnal_damping_depth(κ, ρ_snow, earth_param_set),
        d_sfc = Sn.surface_temp_scaling_length(κ, ρ_snow, z_snow, earth_param_set),
    )
end

# ---------------------------------------------------------------------------

const REFERENCES = Dict(
    "damm_model" => ref_damm,
    "beer" => ref_beer,
    "env_beer_lambert" => ref_env_beer,
    "leaf_an_ci" => ref_leaf_an_ci,
    "pmodel" => ref_pmodel,
    "medlyn" => Reference(ref_medlyn; prepare = medlyn_case),
    "soil_moisture_stress" => ref_soil_moisture_stress,
    "van_genuchten" => ref_van_genuchten,
    "balland_arp" => ref_balland_arp,
    "plant_hydraulics" => ref_plant_hydraulics,
    "topmodel_runoff" => ref_topmodel_runoff,
    "snow_albedo" => ref_snow_albedo,
    "snow_cover_fraction" => ref_snow_cover_fraction,
    "snow_thermal" => ref_snow_thermal,
    "soil_gas_diffusivity" => ref_soil_gas,
)

# Model defaults that are ClimaLand parameters (the others are representative
# driver values or site-specific parameters read from maps in ClimaLand).
const TOML_DEFAULTS = [
    ("damm_model", :V_ref_sx) => td["soilCO2_reference_rate"],
    ("damm_model", :Ea_sx) => td["soilCO2_activation_energy"],
    ("damm_model", :kM_sx) => td["michaelis_constant"],
    ("damm_model", :kM_o2) => td["O2_michaelis_constant"],
    ("damm_model", :p_sx) => td["soluble_soil_carbon_fraction"],
    ("damm_model", :O2_f) => td["O2_volume_fraction"],
    ("beer", :α_g) => Sl.ConstantTwoBandSoilAlbedo{FT}().PAR_albedo,
    ("env_beer_lambert", :α_g) => Sl.ConstantTwoBandSoilAlbedo{FT}().PAR_albedo,
    ("env_beer_lambert", :K_diff) => td["K_diff"],
    ("env_beer_lambert", :f_h) => td["f_h"],
    ("env_beer_lambert", :sum_fvh) => td["sum_fvh"],
    ("pmodel", :β_c3) => td["pmodel_β_c3"],
    ("medlyn", :g0) => td["min_stomatal_conductance"],
    ("soil_moisture_stress", :pc) => td["moisture_stress_pc"],
    ("soil_moisture_stress", :sc) => td["moisture_stress_sc"],
    ("soil_moisture_stress", :c) => td["moisture_stress_c"],
    ("soil_moisture_stress", :ψ_wilt) => td["wilting_potential"],
    ("plant_hydraulics", :K_sat) => td["K_sat_plant"],
    ("plant_hydraulics", :ψ63) => td["psi_63"] * ρg,
    ("plant_hydraulics", :c) => td["Weibull_c"],
    ("plant_hydraulics", :pc) => td["moisture_stress_pc"],
    ("plant_hydraulics", :sc) => td["moisture_stress_sc"],
    ("topmodel_runoff", :f_over) => td["f_over"],
    ("topmodel_runoff", :R_sb) => td["R_sb"],
    ("snow_albedo", :α_0) => td["alpha_0"],
    ("snow_albedo", :Δα) => td["delta_alpha"],
    ("snow_albedo", :k) => td["k"],
    ("snow_albedo", :β) => td["beta"],
    ("snow_albedo", :x0) => td["x0"],
    ("snow_cover_fraction", :β0) => td["beta_0"],
    ("snow_cover_fraction", :γ) => td["gamma"],
    ("snow_cover_fraction", :β_min) => td["beta_min"],
    ("snow_cover_fraction", :z0) => td["z0"],
]

@testset "Land model defaults equal ClimaLand parameters" begin
    models = Dict(m.key => m for m in PV.LAND_MODELS)
    for ((key, input), value) in TOML_DEFAULTS
        default = getproperty(PV.defaults(models[key]), input)
        ok = isapprox(default, value; rtol = 1e-12)
        ok || @error "$key.$input: default $default, ClimaLand $value"
        @test ok
    end
end

run_reference_checks(PV.LAND_MODELS, REFERENCES)
