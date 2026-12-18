# ParamViz LAND parameterisations, transcribed from ClimaLand.jl (origin/main,
# v1.17.2, commit 7fb7b06) with default parameter values from ClimaLand's
# parameter dictionary `ClimaLand.Parameters.create_toml_dict(Float64)`, i.e.
# ClimaParams v1.3.15 `parameters.toml` overridden by ClimaLand's
# `toml/default_parameters.toml`. Constant names in comments are toml keys.
#
# Every `f` takes SI Float64 keyword arguments and returns a NamedTuple of SI
# Float64 (see `schema.jl`). Each function names the ClimaLand function(s) it
# mirrors; each was checked against them at random points across its input box.

using Unitful: NoUnits

# Shared physical constants (ClimaParams / ClimaLand.Parameters)
const _LAND_R = 8.3144598        # universal_gas_constant (J mol⁻¹ K⁻¹)
const _LAND_To = 298.15          # kelvin_25C (K)
const _LAND_ρ_liq = 1000.0       # density_liquid_water (kg m⁻³), LP.ρ_cloud_liq
const _LAND_ρ_ice = 916.7        # density_ice_water (kg m⁻³), LP.ρ_cloud_ice
const _LAND_grav = 9.81          # gravitational_acceleration (m s⁻²)
const _LAND_ρg = _LAND_ρ_liq * _LAND_grav   # converts water head (m) <-> pressure (Pa)
const _LAND_eps = eps(Float64)

# ClimaLand `arrhenius_function` (photosynthesis.jl)
_land_arrhenius(T, To, R, ΔH) = exp(ΔH * (T - To) / (To * R * T))

# ClimaLand `canopy_ground_sw_fractions` (radiation.jl): canopy + ground multiple reflections
function _land_sw_fractions(T, α_leaf, α_g)
    α_c = α_leaf * (1 - T)
    gs_sum = T / (1 - α_c * α_g)
    R = α_c + T * α_g * gs_sum
    C_abs = (1 - α_c - T) * (α_g * gs_sum + 1)
    return (; abs = C_abs, refl = R, trans = gs_sum)
end

# ClimaLand van Genuchten closure (retention_models.jl, soil_hydrology_parameterizations.jl)
_land_vg_m(n) = 1 - 1 / n
# `vanGenuchten{FT}(; α, n)` derived field S_c (field capacity saturation)
_land_vg_Sc(n) = (m = _land_vg_m(n); (1 + m^(1 - 2 * n))^(-m))
# `matric_potential(cm::vanGenuchten, S)` (m)
_land_vg_ψ(α, n, S) = (m = _land_vg_m(n); -((S^(-1 / m) - 1) * α^(-n))^(1 / n))
# `inverse_matric_potential(cm::vanGenuchten, ψ)` (ψ ≤ 0)
_land_vg_S(α, n, ψ) = (1 + (α * abs(ψ))^n)^(-_land_vg_m(n))
# `effective_saturation(ν_eff, ϑ_l, θr)`
function _land_eff_sat(ν_eff, ϑ_l, θr)
    ϑ_l_safe = max(ϑ_l, θr + sqrt(_LAND_eps))
    ν_eff_safe = max(ν_eff, θr + sqrt(_LAND_eps))
    return (ϑ_l_safe - θr) / (ν_eff_safe - θr)
end

# =============================================================================
# 1. Heterotrophic respiration — DAMM
# ClimaLand src/standalone/Soil/Biogeochemistry/co2_parameterizations.jl:
#   `microbe_source`, `o2_availability`, `volumetric_air_content`
# The pore-air O₂ fraction (prognostic in ClimaLand) is an input here; no ice;
# depth factor `decomposition_depth_factor` = 1 (surface).
# =============================================================================
function damm_model(; T_soil, θ_l, Csom, ν, V_ref_sx, Ea_sx, kM_sx, kM_o2, p_sx, O2_f)
    D_liq = 3.17          # soil_C_substrate_diffusivity (unitless)
    D_oa = 1.67           # oxygen_diffusion_coefficient (unitless)
    T_ref_sx = 288.15     # soilCO2_reference_temperature (K)
    R = _LAND_R
    θ_l = min(θ_l, ν)     # liquid water cannot exceed porosity (always true in ClimaLand)
    θ_a = max(ν - θ_l, 0.0)                         # volumetric_air_content(θ_l + θ_i, ν), θ_i = 0
    O2_avail = D_oa * O2_f * θ_a^(4 / 3)            # o2_availability
    Vmax = V_ref_sx * exp(-Ea_sx / R * (1 / T_soil - 1 / T_ref_sx))
    Sx = p_sx * Csom * D_liq * max(θ_l, 0.0)^3
    MM_sx = Sx / (kM_sx + Sx)
    MM_o2 = O2_avail / (kM_o2 + O2_avail)
    return (; Rh = Vmax * MM_sx * MM_o2, MM_sx, MM_o2)
end

# =============================================================================
# 2. Canopy absorbed PAR — Beer–Lambert (BeerLambertModel, CLM G-function)
# ClimaLand src/standalone/Vegetation/radiation.jl: `compute_G(::CLMGFunction)`,
#   `extinction_coeff`, `canopy_sw_rt_beer_lambert`, `canopy_ground_sw_fractions`,
#   `plant_area_weighted`, `leaf_absorption_fraction` (leaf_fAPAR)
# =============================================================================
function beer_lambert(; PAR, LAI, θs, α_leaf, Ω, χl, α_g, SAI)
    α_stem = 0.32                                   # stem_PAR_reflectance
    cosθs = cos(θs)
    ϕ1 = 0.5 - 0.633 * χl - 0.33 * χl^2             # compute_G(::CLMGFunction, cosθs)
    ϕ2 = 0.877 * (1 - 2 * ϕ1)
    G = ϕ1 + ϕ2 * max(cosθs, 0.0)
    K = min(G / max(cosθs, _LAND_eps), 1e6)         # extinction_coeff
    PAI = LAI + SAI
    α_eff = α_leaf + (α_stem - α_leaf) * (SAI / max(PAI, _LAND_eps))  # plant_area_weighted
    Tr = exp(-K * PAI * Ω)                          # canopy_sw_rt_beer_lambert
    fr = _land_sw_fractions(Tr, α_eff, α_g)
    leaf_frac = PAI > 0 ? LAI / max(PAI, _LAND_eps) : 1.0   # leaf_absorption_fraction
    fAPAR = fr.abs * leaf_frac
    return (; APAR = PAR * fAPAR, fAPAR, albedo = fr.refl, trans = fr.trans)
end

# =============================================================================
# 2b. Canopy absorbed PAR — EnvBeerLambertModel (ClimaLand's default canopy
# radiative transfer in global runs): direct + diffuse Beer–Lambert, EnvGFunction.
# ClimaLand src/standalone/Vegetation/radiation.jl: `compute_G(::EnvGFunction)`,
#   `canopy_sw_rt_env_beer_lambert`, `canopy_ground_sw_fractions`, `leaf_fAPAR(::EnvBeerLambertModel)`
# =============================================================================
function env_beer_lambert(; PAR, LAI, θs, f_diff, α_leaf, α_g, K_diff, f_h, sum_fvh)
    μ = max(cos(θs), _LAND_eps)
    G = f_h * μ + (1 - sum_fvh) * 1 / 2 + (sum_fvh - f_h) * 2 / π * sin(acos(μ))
    K_dir = min(G / μ, 100.0)
    Tr = exp(-K_dir * LAI) * (1 - f_diff) + f_diff * exp(-K_diff * LAI)
    fr = _land_sw_fractions(Tr, α_leaf, α_g)
    return (; APAR = PAR * fr.abs, fAPAR = fr.abs, albedo = fr.refl, trans = fr.trans)
end

# =============================================================================
# 3. Leaf net photosynthesis vs cᵢ — Farquhar C3
# ClimaLand src/standalone/Vegetation/photosynthesis_farquhar.jl:
#   `max_electron_transport_farquhar`, `electron_transport_farquhar`,
#   `c3_compute_Vcmax_farquhar`, `co2_compensation_farquhar`,
#   `c3_rubisco_assimilation_farquhar`, `c3_light_assimilation_farquhar`,
#   `c3_dark_respiration_farquhar`, `update_photosynthesis!` (An = max(0, β·min(Ac,Aj) − Rd));
# photosynthesis.jl: `MM_Kc`, `MM_Ko`, `arrhenius_function`, `net_photosynthesis`.
# Inputs are per unit leaf area for the canopy-mean leaf: cᵢ is prescribed
# (ClimaLand diagnoses it from cₐ and the Medlyn term), APAR is the PAR absorbed
# per leaf area and Vcmax25 already includes `canopy_nitrogen_scaling`.
# Ac and Aj are unstressed (as ClimaLand computes them); Rd and An carry β.
# =============================================================================
function leaf_an_ci(; ci, T, APAR, Vcmax25, β)
    R = _LAND_R
    To = _LAND_To
    Γstar25 = 4.275e-5    # CO2_compensation_point_25c (mol/mol)
    ΔHΓstar = 37830.0     # Γstar_activation_energy (J/mol)
    ΔHJmax = 43540.0      # Jmax_activation_energy (J/mol)
    ΔHVcmax = 65330.0     # Vcmax_activation_energy (J/mol)
    ΔHRd = 46390.0        # Rd_activation_energy (J/mol)
    Kc25 = 4.049e-4       # CO2_michaelis_menten (mol/mol)
    ΔHkc = 79430.0        # CO2_activation_energy (J/mol)
    Ko25 = 0.2784         # O2_michaelis_menten (mol/mol)
    ΔHko = 36380.0        # O2_activation_energy (J/mol)
    oi = 0.209            # intercellular_O2_concentration (mol/mol)
    θj = 0.9              # Farquhar_curvature_parameter
    ϕ = 0.7               # photosystem_II_quantum_yield
    fC3 = 0.015           # dark_respiration_factor
    Jmax = Vcmax25 * exp(1) * _land_arrhenius(T, To, R, ΔHJmax)
    IPSII = ϕ * APAR / 2
    J = (IPSII + Jmax - sqrt((IPSII + Jmax)^2 - 4 * θj * IPSII * Jmax)) / (2 * θj)
    Vcmax = Vcmax25 * _land_arrhenius(T, To, R, ΔHVcmax)
    Γstar = Γstar25 * _land_arrhenius(T, To, R, ΔHΓstar)
    Kc = Kc25 * _land_arrhenius(T, To, R, ΔHkc)
    Ko = Ko25 * _land_arrhenius(T, To, R, ΔHko)
    Kmm = Kc * (1 + oi / Ko)
    Ac = Vcmax * (ci - Γstar) / (ci + Kmm)
    Aj = J * (ci - Γstar) / (4 * (ci + 2 * Γstar))
    Rd = fC3 * Vcmax25 * β * _land_arrhenius(T, To, R, ΔHRd)
    An = max(0.0, min(Ac, Aj) * β - Rd)
    return (; An, Ac, Aj, Rd)
end

# =============================================================================
# 4. P-model (Stocker et al. 2020; ClimaLand's default photosynthesis)
# ClimaLand src/standalone/Vegetation/pmodel.jl: `compute_optimal_capacities`
# (evaluated at βm = 1, as in `update_photosynthesis!`) followed by
# `compute_blended_pmodel_photosynthesis` with βm, i.e. the canopy fully
# acclimated to the current conditions (acclimated = optimal) and growth
# temperature T_growth = T. Helpers: `co2_compensation_pmodel`,
# `compute_viscosity_ratio`, `compute_Kmm`, `optimal_xi`,
# `intercellular_co2_pmodel`, `quadratic_intrinsic_quantum_yield`,
# `c3_compute_mj`, `c3_compute_mc`, `inst_temp_scaling`, `inst_temp_scaling_rd`,
# `electron_transport_pmodel`, `gs_co2_pmodel`, `blend`.
# Canopy temperature = air temperature; VPD is an input.
# =============================================================================
function _pmodel_viscosity(T)              # patek_dimensionless_viscosity
    x = T / 300.0
    return 280.68 * x^(-1.9) + 511.45 * x^(-7.7) + 61.131 * x^(-19.6) + 0.45903 * x^(-40.0)
end
function _pmodel_ϕ0(T, a0, a1, a2)         # quadratic_intrinsic_quantum_yield
    Tc = T - 273.15
    return Tc < 0 ? 0.0 : min(max(a0 + a1 * Tc + a2 * Tc^2, 0.0), 1.0)
end
function _pmodel_inst_temp_scaling(T, T_acclim, To, Ha, Hd, aS, bS, R)
    ΔS = aS - bS * (T_acclim - 273.15)
    f_act = _land_arrhenius(T, To, R, Ha)
    f_deact = (1 + exp((To * ΔS - Hd) / (R * To))) / (1 + exp((T * ΔS - Hd) / (R * T)))
    return f_act * f_deact
end

function pmodel(; T, VPD, APAR, ca, P_air, βm, fractional_c3, β_c3)
    R = _LAND_R
    To = _LAND_To
    cstar = 0.41          # pmodel_cstar
    β_c4 = 16.222         # pmodel_β_c4
    ϕa0_c3, ϕa1_c3, ϕa2_c3 = 0.044, 0.00275, -4.25e-5     # pmodel_ϕa{0,1,2}_c3 (temperature_dep_yield = true)
    ϕa0_c4, ϕa1_c4, ϕa2_c4 = -0.008, 0.00375, -5.8e-5     # pmodel_ϕa{0,1,2}_c4
    Kc25 = 39.97          # pmodel_Kc25 (Pa)
    Ko25 = 27480.0        # pmodel_Ko25 (Pa)
    ΔHkc = 79430.0        # pmodel_ΔHkc
    ΔHko = 36380.0        # pmodel_ΔHko
    ΔHΓstar = 37830.0     # pmodel_ΔHΓstar
    Γstar25 = 4.332       # pmodel_Γstar25 (Pa)
    Ha_V, Hd_V, aS_V, bS_V = 71513.0, 200000.0, 668.39, 1.07   # pmodel_{Ha,Hd,aS,bS}_Vcmax
    Ha_J, Hd_J, aS_J, bS_J = 49884.0, 200000.0, 659.7, 0.75    # pmodel_{Ha,Hd,aS,bS}_Jmax
    oi = 0.2095           # pmodel_oi
    aRd, bRd = 0.1012, -0.0005   # pmodel_aRd, pmodel_bRd
    fC3 = 0.015           # pmodel_fC3
    Drel = 1.6            # hard-coded in PModelConstants
    vpd_ratio_min = 0.05  # pmodel_vpd_ratio
    Γ_ratio_max = 0.99    # pmodel_gamma_ratio
    blend(x1, x2, w) = w * x1 + (1 - w) * x2

    ca_pp = ca * P_air
    Γstar = Γstar25 * P_air / 101325.0 * _land_arrhenius(T, To, R, ΔHΓstar)
    ηstar = _pmodel_viscosity(max(min(T, 383.15), 253.15)) / _pmodel_viscosity(To)
    Kc = Kc25 * _land_arrhenius(T, To, R, ΔHkc)
    Ko = Ko25 * _land_arrhenius(T, To, R, ΔHko)
    Kmm = Kc * (1 + oi * P_air / Ko)
    ξ(β) = sqrt(β * (Kmm + Γstar) / (Drel * ηstar))                 # optimal_xi
    function ci_of(ξv)                                              # intercellular_co2_pmodel
        x = max(sqrt(VPD) / max(ξv, _LAND_eps), vpd_ratio_min)
        y = min(Γstar / ca_pp, Γ_ratio_max)
        return ca_pp * (1 + y * x) / (1 + x)
    end
    ci_c3 = ci_of(ξ(β_c3))
    ci_c4 = ci_of(ξ(β_c4))
    ϕ0_c3 = _pmodel_ϕ0(T, ϕa0_c3, ϕa1_c3, ϕa2_c3)
    ϕ0_c4 = _pmodel_ϕ0(T, ϕa0_c4, ϕa1_c4, ϕa2_c4)
    mj_c3 = max((ci_c3 - Γstar) / (ci_c3 + 2 * Γstar), 0.0)        # c3_compute_mj
    mj_c4 = 1.0
    mc_c3 = max((ci_c3 - Γstar) / (ci_c3 + Kmm), 0.0)              # c3_compute_mc
    mc_c4 = 1.0

    # compute_optimal_capacities(…, βm = 1, APAR, T_growth = T)
    L_c3 = sqrt(1 - min(cstar / max(mj_c3, _LAND_eps), 1)^(2 / 3))
    L_c4 = sqrt(1 - min(cstar / max(mj_c4, _LAND_eps), 1)^(2 / 3))
    fV = _pmodel_inst_temp_scaling(T, T, To, Ha_V, Hd_V, aS_V, bS_V, R)
    fJ = _pmodel_inst_temp_scaling(T, T, To, Ha_J, Hd_J, aS_J, bS_J, R)
    Vcmax25_c3 = ϕ0_c3 * APAR * (ci_c3 + Kmm) / (ci_c3 + 2 * Γstar) * L_c3 / fV
    Vcmax25_c4 = ϕ0_c4 * APAR * 1 * L_c4 / fV
    Jmax25_c3 = 4 * ϕ0_c3 * APAR * L_c3 / sqrt(1 - L_c3^2) / fJ
    Jmax25_c4 = 4 * ϕ0_c4 * APAR * L_c4 / sqrt(1 - L_c4^2) / fJ

    # compute_blended_pmodel_photosynthesis(optimal, …, βm, T_growth = T)
    J(ϕ0, Jmax) = 4 * ϕ0 * APAR / sqrt(1 + (4 * ϕ0 * APAR / max(Jmax, _LAND_eps))^2)
    J_c3 = J(ϕ0_c3, Jmax25_c3 * fJ)
    J_c4 = J(ϕ0_c4, Jmax25_c4 * fJ)
    Ac_c3 = βm * Vcmax25_c3 * fV * mc_c3
    Ac_c4 = βm * Vcmax25_c4 * fV * mc_c4
    Aj_c3 = βm * J_c3 * 0.25 * mj_c3
    Aj_c4 = βm * J_c4 * 0.25 * mj_c4
    fRd = exp(aRd * (T - To) + bRd * ((T - 273.15)^2 - (To - 273.15)^2))
    Rd = blend(βm * fC3 * Vcmax25_c3 * fRd, βm * fC3 * Vcmax25_c4 * fRd, fractional_c3)
    A_c3 = min(Ac_c3, Aj_c3)
    A_c4 = min(Ac_c4, Aj_c4)
    GPP = blend(A_c3, A_c4, fractional_c3)
    χ_c3 = clamp(ci_c3 / ca_pp, 0.0, 1.0)
    χ_c4 = clamp(ci_c4 / ca_pp, 0.0, 1.0)
    gs(χv, A) = max(A, 0.0) / (ca * (1 - χv) + _LAND_eps)          # gs_co2_pmodel
    gs_co2 = blend(gs(χ_c3, A_c3), gs(χ_c4, A_c4), fractional_c3)
    return (;
        GPP,
        An = max(0.0, GPP - Rd),
        Rd,
        χ = blend(ci_c3, ci_c4, fractional_c3) / ca_pp,
        Vcmax25 = blend(Vcmax25_c3, Vcmax25_c4, fractional_c3),
        Jmax25 = blend(Jmax25_c3, Jmax25_c4, fractional_c3),
        gs_co2,
    )
end

# =============================================================================
# 5. Medlyn stomatal conductance
# ClimaLand src/standalone/Vegetation/canopy_parameterizations.jl: `medlyn_term`,
#   `medlyn_conductance`, `conductance_molar_flux_to_m_per_s`;
# stomatalconductance.jl: `update_canopy_conductance!(…, ::MedlynConductanceModel, …)`;
# photosynthesis_farquhar.jl: `intercellular_co2_farquhar`, `co2_compensation_farquhar`.
# VPD is an input (ClimaLand computes it from T, P, q with Thermodynamics.jl).
# =============================================================================
function medlyn(; VPD, An, g1, g0, ca, LAI, T_air, P_air)
    Drel = 1.6            # relative_diffusivity_of_water_vapor
    Γstar25 = 4.275e-5    # CO2_compensation_point_25c (mol/mol)
    ΔHΓstar = 37830.0     # Γstar_activation_energy (J/mol)
    R = _LAND_R
    m = 1 + g1 / sqrt(max(VPD, 0.0) + sqrt(_LAND_eps))      # medlyn_term
    gs = g0 + Drel * m * (An / ca)                             # medlyn_conductance
    r_canopy = 1 / (gs * (R * T_air) / P_air * max(LAI, sqrt(_LAND_eps)))
    Γstar = Γstar25 * _land_arrhenius(T_air, _LAND_To, R, ΔHΓstar)
    ci = max(ca * (1 - 1 / m), Γstar)                         # intercellular_co2_farquhar
    return (; gs, r_canopy, ci)
end

# =============================================================================
# 6. Soil moisture stress factor βm vs soil water content: the two ClimaLand
# options side by side.
# - Tuzet (default `TuzetMoistureStressModel`, soil_moisture_stress.jl
#   `compute_tuzet_moisture_stress`) evaluated at a leaf water potential equal
#   to the soil matric potential, as `update_steady_state_leaf_water_potential!`
#   (plant_hydraulics.jl, SteadyStateModel with prescribed ground) does.
# - Piecewise (`PiecewiseMoistureStressModel`, Egea et al. 2011,
#   `compute_piecewise_moisture_stress`) with thresholds from
#   `piecewise_moisture_stress_thresholds`: θ_high = field capacity
#   (`field_capacity_saturation`, S_c of the van Genuchten closure), θ_low = θ at
#   the wilting potential (`wilting_saturation`).
# =============================================================================
function soil_moisture_stress(; θ, n, α, ν, θ_r, pc, sc, c, ψ_wilt)
    S = max(min(_land_eff_sat(ν, θ, θ_r), 1.0), _LAND_eps)
    ψ = _land_vg_ψ(α, n, S)                                   # soil matric potential (m)
    p_leaf = ψ * _LAND_ρ_liq * _LAND_grav                     # Pa
    β_tuzet = min(1.0, (1 + exp(sc * pc)) / (1 + exp(sc * (pc - p_leaf))))
    θ_high = θ_r + _land_vg_Sc(n) * (ν - θ_r)
    θ_low = θ_r + _land_vg_S(α, n, ψ_wilt) * (ν - θ_r)
    arg = max((θ - θ_low) / (θ_high - θ_low), 0.0)
    β_piecewise = min(1.0, arg^c)
    return (; β_tuzet, β_piecewise)
end

# =============================================================================
# 7. Soil water retention & hydraulic conductivity — van Genuchten–Mualem
# ClimaLand src/standalone/Soil/soil_hydrology_parameterizations.jl:
#   `pressure_head`, `matric_potential`, `effective_saturation`,
#   `hydraulic_conductivity(::vanGenuchten)`, `impedance_factor`,
#   `viscosity_factor`, `volumetric_liquid_fraction`; assembled as in
#   energy_hydrology.jl `update_aux!` (p.soil.K, p.soil.ψ). θ_l plays the
#   role of the prognostic augmented liquid fraction ϑ_l.
# =============================================================================
function van_genuchten_mualem(; θ_l, T, θ_i, ν, θ_r, α, n, K_sat)
    S_s = 1e-3            # specific storativity (1/m), ClimaLand soil default
    Ω = 3.0               # ice_impedance_omega
    γ = 0.0264            # temperature_factor_soil_hydraulic_conductivity (1/K)
    γT_ref = 288.0        # temperature_reference_soil_hydraulic_conductivity (K)
    ν_eff = ν - θ_i
    # pressure_head(cm, θ_r, ϑ_l, ν_eff, S_s)
    S_l_eff = _land_eff_sat(ν_eff, θ_l, θ_r)
    ψ = if S_l_eff <= 1
        _land_vg_ψ(α, n, S_l_eff)
    else
        (max(θ_l, θ_r + sqrt(_LAND_eps)) - max(ν_eff, θ_r + sqrt(_LAND_eps))) / S_s
    end
    # p.soil.θ_l = volumetric_liquid_fraction(ϑ_l, ν - θ_i, θ_r)
    ϑ_safe = max(θ_l, θ_r + sqrt(_LAND_eps))
    νe_safe = max(ν_eff, θ_r + sqrt(_LAND_eps))
    θ_liq = ϑ_safe < νe_safe ? ϑ_safe : νe_safe
    impedance = 10.0^(-Ω * (θ_i / (θ_liq + θ_i - θ_r)))
    viscosity = exp(γ * (T - γT_ref))
    S = _land_eff_sat(ν, θ_l, θ_r)
    m = _land_vg_m(n)
    K_rel = S < 1 ? sqrt(S) * (1 - (1 - S^(1 / m))^m)^2 : 1.0
    # pF = log10(|ψ| in cm), floored at 0 (|ψ| ≤ 1 cm, incl. positive pressure): display aid only
    pF = log10(max(-ψ, 0.01) * 100)
    return (; ψ, pF, K = impedance * viscosity * K_rel * K_sat)
end

# =============================================================================
# 8. Soil thermal conductivity (Balland & Arp 2005) and heat capacity
# ClimaLand src/standalone/Soil/soil_heat_parameterizations.jl: `κ_solid`,
#   `κ_dry`, `κ_sat_frozen`, `κ_sat_unfrozen`, `κ_sat`, `relative_saturation`,
#   `kersten_number`, `thermal_conductivity`, `volumetric_heat_capacity`;
#   energy_hydrology.jl `EnergyHydrologyParameters` (ρp, ρc_ds) and `update_aux!`.
# Inputs are clamped to a physical soil: θ_l ≤ ν, θ_i ≤ ν − θ_l, and the solid
# fractions ν_ss_quartz ≤ 1 − ν_ss_om, ν_ss_gravel ≤ 1 − ν_ss_om − ν_ss_quartz.
# =============================================================================
function balland_arp(; θ_l, θ_i, ν, ν_ss_om, ν_ss_quartz, ν_ss_gravel)
    κ_quartz = 8.0        # thermal_conductivity_of_quartz (W/m/K)
    κ_minerals = 2.5      # thermal_conductivity_of_soil_minerals
    κ_ice = 2.21          # thermal_conductivity_of_water_ice
    κ_liq = 0.57          # thermal_conductivity_of_liquid_water
    κ_om = 0.25           # thermal_conductivity_of_organic_matter
    κ_air = 0.024         # thermal_conductivity_of_air (LP.K_therm)
    ρp_quartz, ρp_minerals, ρp_om = 2660.0, 2650.0, 1300.0   # particle_density_{quartz,minerals,organic_matter}
    ρc_quartz, ρc_om, ρc_minerals = 2.01e6, 2.51e6, 2.01e6   # vol_heat_capacity_{quartz,organic_matter,minerals}
    α_K = 0.24            # kersten_number_alpha
    β_K = 18.3            # kersten_number_beta
    cp_i, cp_l = 2070.0, 4181.0   # isobaric_specific_heat_{ice,liquid}
    θ_l = min(θ_l, ν)
    θ_i = min(θ_i, ν - θ_l)
    ν_ss_quartz = min(ν_ss_quartz, 1 - ν_ss_om)
    ν_ss_gravel = min(ν_ss_gravel, 1 - ν_ss_om - ν_ss_quartz)
    rest = 1 - ν_ss_om - ν_ss_quartz - ν_ss_gravel
    ρp = ν_ss_om * ρp_om + ν_ss_quartz * ρp_quartz + ν_ss_gravel * ρp_minerals + rest * ρp_minerals
    ρc_ss = ν_ss_om * ρc_om + ν_ss_quartz * ρc_quartz + ν_ss_gravel * ρc_minerals + rest * ρc_minerals
    ρc_ds = (1 - ν) * ρc_ss
    κ_solid = κ_om^ν_ss_om * κ_quartz^ν_ss_quartz * κ_minerals^(1 - ν_ss_om - ν_ss_quartz)
    ρb_dry = (1 - ν) * ρp                                     # κ_dry, a = 0.053
    κ_dry = ((0.053 * κ_solid - κ_air) * ρb_dry + κ_air * ρp) / (ρp - (1 - 0.053) * ρb_dry)
    κ_sat_frozen = κ_solid^(1 - ν) * κ_ice^ν
    κ_sat_unfrozen = κ_solid^(1 - ν) * κ_liq^ν
    θ_w = θ_l + θ_i
    κ_sat = θ_w < _LAND_eps ? (κ_sat_unfrozen + κ_sat_frozen) / 2 :
            κ_sat_unfrozen^(θ_l / θ_w) * κ_sat_frozen^(θ_i / θ_w)
    S_r = θ_w / ν
    K_e = if θ_i < _LAND_eps
        S_r^((1 + ν_ss_om - α_K * ν_ss_quartz - ν_ss_gravel) / 2) *
        ((1 + exp(-β_K * S_r))^(-3) - ((1 - S_r) / 2)^3)^(1 - ν_ss_om)
    else
        S_r^(1 + ν_ss_om)
    end
    κ = K_e * κ_sat + (1 - K_e) * κ_dry
    ρc = ρc_ds + θ_l * cp_l * _LAND_ρ_liq + θ_i * cp_i * _LAND_ρ_ice
    return (; κ, K_e, ρc, D_T = κ / ρc)
end

# =============================================================================
# 9. Plant hydraulics — Weibull xylem conductivity and stem→leaf water flux
# ClimaLand src/standalone/Vegetation/plant_hydraulics.jl:
#   `hydraulic_conductivity(::Weibull, ψ)`, `water_flux`, `harmonic_mean`;
# soil_moisture_stress.jl: `compute_tuzet_moisture_stress` (βm of the default
# TuzetMoistureStressModel, driven by the leaf water potential).
# Potentials are inputs in Pa (ClimaLand uses water head ψ in m; ψ_m = ψ_Pa/(ρ_l g)).
# =============================================================================
function plant_hydraulics(; ψ_leaf, ψ_stem, K_sat, ψ63, c, Δz, pc, sc)
    weibull(ψ) = ψ <= 0 ? exp(-(ψ / ψ63)^c) : 1.0            # ψ/ψ63 ratio is unit-free
    K_leaf = weibull(ψ_leaf) * K_sat
    K_stem = weibull(ψ_stem) * K_sat
    K_eff = K_stem * K_leaf / max(K_stem + K_leaf, _LAND_eps)   # harmonic_mean
    # water_flux(z1 = 0, z2 = Δz, ψ1 = ψ_stem, ψ2 = ψ_leaf, K1, K2) with heads in m
    flux = -K_eff * (((ψ_leaf - ψ_stem) / _LAND_ρg) / Δz + 1)
    βm = min(1.0, (1 + exp(sc * pc)) / (1 + exp(sc * (pc - ψ_leaf))))
    return (; flux, K_leaf, PLC = 1 - K_leaf / K_sat, βm)
end

# =============================================================================
# 10. TOPMODEL runoff (SIMTOP, Niu et al. 2005)
# ClimaLand src/standalone/Soil/Runoff/Runoff.jl: `topmodel_surface_infiltration`,
#   `topmodel_ss_flux`, `update_infiltration_water_flux!(…, ::TOPMODELRunoff, …,
#   ::RichardsModel)` and `soil_infiltration_capacity(::RichardsModel)` (f_ic = −K_sat,
#   no ice/viscosity factors, no frozen layers). Fluxes are reported as positive
#   magnitudes (ClimaLand's `input` and infiltration are negative, downward).
# =============================================================================
function topmodel_runoff(; z∇, P, f_max, f_over, R_sb, K_sat, depth)
    input = -P
    f_ic = -K_sat
    f_sat = min(f_max * exp(-f_over / 2 * z∇), 1)
    infiltration = (1 - f_sat) * max(f_ic, input)
    R_s = abs(input - infiltration)
    h∇ = max(depth - z∇, 0.0)
    R_ss = R_sb * exp(-f_over * max(z∇, 0.0)) * h∇ / max(depth, sqrt(_LAND_eps))
    return (; f_sat, R_s, infiltration = -infiltration, R_ss)
end

# =============================================================================
# 11. Snow albedo — ZenithAngleAlbedoModel
# ClimaLand src/standalone/Snow/snow_parameterizations.jl:
#   `update_snow_albedo!(α, ::ZenithAngleAlbedoModel, …)`; Snow.jl `ZenithAngleAlbedoModel`.
# =============================================================================
function snow_albedo(; θs, ρ_snow, α_0, Δα, k, β, x0)
    α = min(1 - β * (ρ_snow / _LAND_ρ_liq - x0), 1) * (α_0 + Δα * exp(-k * max(cos(θs), _LAND_eps)))
    return (; α_snow = max(min(α, 1.0), 0.0))
end

# =============================================================================
# 12. Snow cover fraction — Wu & Wu (2004)
# ClimaLand src/standalone/Snow/snow_parameterizations.jl `update_snow_cover_fraction!`;
# Snow.jl `WuWuSnowCoverFractionModel` (β_scf = max(β0 − γ(res − 1.5), β_min)).
# =============================================================================
function snow_cover_fraction(; z_snow, horz_degree_res, β0, γ, β_min, z0)
    β_scf = max(β0 - γ * (horz_degree_res - 1.5), β_min)
    return (; scf = min(β_scf * (z_snow / z0) / (z_snow / z0 + 1), 1), β_scf)
end

# =============================================================================
# 13. Snow thermal conductivity & damping depth
# ClimaLand src/standalone/Snow/snow_parameterizations.jl:
#   `snow_thermal_conductivity(::SturmSnowConductivityModel, …)` (default),
#   `snow_thermal_conductivity(::JordanSnowConductivityModel, …)`,
#   `diurnal_damping_depth`, `surface_temp_scaling_length`.
# =============================================================================
function snow_thermal(; ρ_snow, z_snow)
    κ_air = 0.024         # thermal_conductivity_of_air
    κ_ice = 2.21          # thermal_conductivity_of_water_ice
    cp_i = 2070.0         # isobaric_specific_heat_ice
    day = 86400.0         # insolation parameters: day (s)
    # Sturm et al. (1997): sturm_*_snow_thermal_conductivity
    thr, ρmax, m1, b1, m2, b2, q2 = 0.17, 600.0, 0.2, 0.023, -0.93, 0.138, 2.72
    x = min(ρ_snow / _LAND_ρ_ice, ρmax / _LAND_ρ_ice)
    κ_sturm = x < thr ? b1 + m1 * x : b2 + m2 * x + q2 * x^2
    # Jordan (1991): jordan_{linear,quadratic}_snow_thermal_conductivity
    xj = ρ_snow / _LAND_ρ_ice
    κ_jordan = κ_air + (0.07 * xj + 0.93 * xj^2) * (κ_ice - κ_air)
    d0 = sqrt(κ_sturm * day / (π * cp_i * ρ_snow))
    return (; κ_snow = κ_sturm, κ_jordan, d0, d_sfc = d0 * (1 - exp(-z_snow / d0)))
end

# =============================================================================
# 14. Soil gas diffusivity (CO₂ and O₂), Ryan et al. (2018) / Moldrup
# ClimaLand src/standalone/Soil/Biogeochemistry/co2_parameterizations.jl:
#   `gas_diffusivity_in_soil` (`co2_diffusivity`, `o2_diffusivity`),
#   `volumetric_air_content`, `air_filled_porosity_100cm`;
# θ_a100 and b from the van Genuchten closure as in Biogeochemistry.jl
# (`air_filled_porosity_100cm`, `approximate_ψ_S_slope`).
# =============================================================================
function soil_gas_diffusivity(; T_soil, θ_w, P_sfc, ν, θ_r, α, n)
    D_ref_co2 = 1.39e-5   # CO2_diffusion_coefficient (m²/s)
    D_ref_o2 = 1.67e-5    # O2_diffusion_coefficient_air (m²/s)
    T_exp = 1.75          # gas_diffusivity_temperature_exponent
    T_ref = 273.16        # LP.T_0 = thermodynamics_temperature_reference (K)
    P_ref = 101325.0      # LP.P_ref = mean_sea_level_pressure (Pa)
    m = _land_vg_m(n)
    θ_a100 = max((1 - _land_vg_S(α, n, -1.0)) * (ν - θ_r), _LAND_eps)
    b = (1 + m) / (n * m * m)
    θ_a = max(ν - θ_w, 0.0)
    shape = (2 * θ_a100^3 + 0.04 * θ_a100) * min(θ_a / θ_a100, 5.0)^(2 + 3 / b)
    D0_fac = (T_soil / T_ref)^T_exp * (P_ref / P_sfc)
    return (; D_co2 = D_ref_co2 * D0_fac * shape, D_o2 = D_ref_o2 * D0_fac * shape, θ_a)
end

# =============================================================================
# Registry
# =============================================================================
const _LAND_μmol_flux = u"μmol/m^2/s"
const _LAND_flux_mol = u"mol/m^2/s"

const _LAND_PROVENANCE = "Transcribed from ClimaLand.jl main (7fb7b06, v1.17.2 + 6 commits) with its default parameters; matches the ClimaLand functions to within 2×10⁻¹³ at 400 random points."

const LAND_MODELS = [
    ParamModel(
        key = "damm_model",
        domain = :land,
        label = "Heterotrophic respiration (DAMM)",
        description = raw"Soil microbial respiration from the Dual Arrhenius and Michaelis–Menten model (Davidson et al. 2012): an Arrhenius temperature response, limited by soluble carbon $S_x$ (diffusing through soil water) and by oxygen (diffusing through pore air), with $T_{\mathrm{ref}} = 288.15$ K, $D_{\mathrm{liq}} = 3.17$ and $D_{oa} = 1.67$. The water content $\theta$ (liquid, no ice) is capped at the porosity $\nu$.",
        equations = [
            raw"R_h = V_{\mathrm{ref}} \exp\!\left[-\frac{E_a}{R}\left(\frac{1}{T_s} - \frac{1}{T_{\mathrm{ref}}}\right)\right] \frac{S_x}{k_{M,sx} + S_x}\, \frac{O_2}{k_{M,O_2} + O_2}",
            raw"S_x = p_{sx}\, C_{som}\, D_{\mathrm{liq}}\, \theta^3, \qquad O_2 = D_{oa}\, O_{2,f}\, (\nu - \theta)^{4/3}",
        ],
        source = "ClimaLand.jl src/standalone/Soil/Biogeochemistry/co2_parameterizations.jl (`microbe_source`, `o2_availability`, `volumetric_air_content`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:T_soil, "Tₛ", "Soil temperature", u"K", 293.15, (263.15, 318.15); display = u"°C", kind = :driver),
            inp(:θ_l, "θ", "Soil liquid water content", NoUnits, 0.25, (0.0, 0.6); kind = :driver),
            inp(:Csom, "C_som", "Soil organic carbon", u"kg/m^3", 5.0, (0.5, 50.0); log = true),
            inp(:ν, "ν", "Soil porosity", NoUnits, 0.45, (0.3, 0.7)),
            inp(:V_ref_sx, "V_ref", "Max respiration rate at T_ref", u"kg/m^3/s", 1.273e-6, (1e-7, 1e-5); display = u"g/m^3/d", log = true),
            inp(:Ea_sx, "Eₐ", "Activation energy", u"J/mol", 19800.0, (10e3, 80e3); display = u"kJ/mol"),
            inp(:kM_sx, "kM_sx", "Michaelis constant, substrate", u"kg/m^3", 0.7, (0.05, 5.0); log = true),
            inp(:kM_o2, "kM_O₂", "Michaelis constant, O₂", NoUnits, 0.00298, (1e-4, 0.05); log = true),
            inp(:p_sx, "p_sx", "Soluble fraction of soil C", NoUnits, 0.024, (0.005, 0.2); log = true),
            inp(:O2_f, "O₂_f", "O₂ volume fraction in pore air", NoUnits, 0.2095, (0.02, 0.25); display = u"percent"),
        ],
        outputs = [
            out(:Rh, "R_h", "Heterotrophic respiration (per soil volume)", u"kg/m^3/s"; display = u"g/m^3/d"),
            out(:MM_sx, "MM_sx", "Substrate limitation factor", NoUnits),
            out(:MM_o2, "MM_O₂", "O₂ limitation factor", NoUnits),
        ],
        f = damm_model,
    ),
    ParamModel(
        key = "beer",
        domain = :land,
        label = "Canopy absorbed PAR (Beer–Lambert)",
        description = raw"Beer–Lambert canopy radiative transfer (ClimaLand's BeerLambertModel) with the CLM leaf-angle function $G$ (leaf orientation $\chi_l$, 0 = spherical) and clumping index $\Omega$; $T$ is the canopy transmittance, and leaf and stem ($\alpha_{\mathrm{stem}} = 0.32$) reflectances are weighted by area. Absorbed, reflected and transmitted fractions include multiple canopy–ground reflections, and only the leaf share of the absorbed PAR counts toward APAR.",
        equations = [
            raw"\mathrm{APAR} = \mathrm{PAR} \cdot \mathrm{fAPAR}, \qquad \mathrm{fAPAR} = (1 - \alpha_c - T)(1 + \alpha_g \tau)\, \frac{\mathrm{LAI}}{\mathrm{LAI} + \mathrm{SAI}}",
            raw"T = \exp\!\left[-\frac{G}{\cos\theta_s}\, \Omega\, (\mathrm{LAI} + \mathrm{SAI})\right], \qquad G = \varphi_1 + \varphi_2 \cos\theta_s",
            raw"\varphi_1 = 0.5 - 0.633\, \chi_l - 0.33\, \chi_l^2, \qquad \varphi_2 = 0.877\, (1 - 2 \varphi_1)",
            raw"\tau = \frac{T}{1 - \alpha_c\, \alpha_g}, \qquad \alpha_{\mathrm{PAR}} = \alpha_c + T \alpha_g \tau, \qquad \alpha_c = (1 - T)\, \frac{\alpha_{\mathrm{leaf}}\, \mathrm{LAI} + \alpha_{\mathrm{stem}}\, \mathrm{SAI}}{\mathrm{LAI} + \mathrm{SAI}}",
        ],
        source = "ClimaLand.jl src/standalone/Vegetation/radiation.jl (`canopy_sw_rt_beer_lambert`, `compute_G(::CLMGFunction)`, `extinction_coeff`, `canopy_ground_sw_fractions`, `leaf_fAPAR`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:PAR, "PAR", "Incident photosynthetic photon flux", _LAND_flux_mol, 1000e-6, (0.0, 2500e-6); display = _LAND_μmol_flux, kind = :driver),
            inp(:LAI, "LAI", "Leaf area index", NoUnits, 3.0, (0.0, 8.0); kind = :driver),
            inp(:θs, "θs", "Solar zenith angle", u"rad", deg2rad(30.0), (0.0, deg2rad(85.0)); display = u"°", kind = :driver),
            inp(:α_leaf, "α_leaf", "Leaf PAR reflectance", NoUnits, 0.1, (0.0, 0.3)),
            inp(:Ω, "Ω", "Clumping index", NoUnits, 0.69, (0.3, 1.0)),
            inp(:χl, "χl", "Leaf orientation index (0 = spherical)", NoUnits, 0.0, (-0.4, 0.6)),
            inp(:α_g, "α_g", "Ground PAR albedo", NoUnits, 0.2, (0.0, 0.9)),
            inp(:SAI, "SAI", "Stem area index", NoUnits, 0.0, (0.0, 3.0)),
        ],
        outputs = [
            out(:APAR, "APAR", "PAR absorbed by leaves", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:fAPAR, "fAPAR", "Fraction of PAR absorbed by leaves", NoUnits),
            out(:albedo, "α_PAR", "Land-surface PAR albedo", NoUnits),
            out(:trans, "τ", "PAR reaching the ground (incl. multiple reflections)", NoUnits),
        ],
        f = beer_lambert,
    ),
    ParamModel(
        key = "env_beer_lambert",
        domain = :land,
        label = "Canopy absorbed PAR (direct + diffuse Beer–Lambert, default)",
        description = raw"ClimaLand's default canopy shortwave scheme for global runs (EnvBeerLambertModel): direct and diffuse beams are extinguished separately, with $G$ a mix of horizontal ($f_h$), vertical ($f_v$) and spherically distributed leaves. $T$ is the canopy transmittance; absorbed, reflected and transmitted fractions include multiple canopy–ground reflections; no stems or clumping.",
        equations = [
            raw"T = (1 - f_{\mathrm{diff}})\, e^{-K\, \mathrm{LAI}} + f_{\mathrm{diff}}\, e^{-K_{\mathrm{diff}}\, \mathrm{LAI}}, \qquad K = \frac{G}{\cos\theta_s}",
            raw"G = f_h \cos\theta_s + \frac{2}{\pi}\, f_v \sin\theta_s + \frac{1 - f_h - f_v}{2}",
            raw"\mathrm{APAR} = \mathrm{PAR} \cdot \mathrm{fAPAR}, \qquad \mathrm{fAPAR} = (1 - \alpha_c - T)(1 + \alpha_g \tau), \qquad \alpha_c = \alpha_{\mathrm{leaf}}\, (1 - T)",
            raw"\tau = \frac{T}{1 - \alpha_c\, \alpha_g}, \qquad \alpha_{\mathrm{PAR}} = \alpha_c + T \alpha_g \tau",
        ],
        source = "ClimaLand.jl src/standalone/Vegetation/radiation.jl (`canopy_sw_rt_env_beer_lambert`, `compute_G(::EnvGFunction)`, `canopy_ground_sw_fractions`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:PAR, "PAR", "Incident photosynthetic photon flux", _LAND_flux_mol, 1000e-6, (0.0, 2500e-6); display = _LAND_μmol_flux, kind = :driver),
            inp(:LAI, "LAI", "Leaf area index", NoUnits, 3.0, (0.0, 8.0); kind = :driver),
            inp(:θs, "θs", "Solar zenith angle", u"rad", deg2rad(30.0), (0.0, deg2rad(85.0)); display = u"°", kind = :driver),
            inp(:f_diff, "f_diff", "Diffuse fraction of incident PAR", NoUnits, 0.3, (0.0, 1.0); kind = :driver),
            inp(:α_leaf, "α_leaf", "Leaf PAR albedo", NoUnits, 0.1, (0.0, 0.3)),
            inp(:α_g, "α_g", "Ground PAR albedo", NoUnits, 0.2, (0.0, 0.9)),
            inp(:K_diff, "K_diff", "Diffuse extinction coefficient", NoUnits, 0.226, (0.05, 1.5)),
            inp(:f_h, "f_h", "Fraction of horizontal leaves", NoUnits, 0.012, (0.0, 0.5)),
            inp(:sum_fvh, "f_h + f_v", "Fraction of horizontal + vertical leaves", NoUnits, 0.645, (0.5, 1.0)),
        ],
        outputs = [
            out(:APAR, "APAR", "PAR absorbed by the canopy", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:fAPAR, "fAPAR", "Fraction of PAR absorbed", NoUnits),
            out(:albedo, "α_PAR", "Land-surface PAR albedo", NoUnits),
            out(:trans, "τ", "PAR reaching the ground (incl. multiple reflections)", NoUnits),
        ],
        f = env_beer_lambert,
    ),
    ParamModel(
        key = "leaf_an_ci",
        domain = :land,
        label = "Leaf photosynthesis vs cᵢ (Farquhar C3)",
        description = raw"Farquhar–von Caemmerer–Berry C3 leaf photosynthesis (Bonan 2019, Table 11.5) as in ClimaLand's FarquharModel: $A_c$ and $A_j$ are unstressed, and the soil moisture factor $\beta$ scales both their minimum and $R_d$. Each of $V_{c\max}$, $J_{\max}$, $\Gamma^*$, $K_c$, $K_o$ and $R_d$ follows the Arrhenius response $f(T)$ with its own activation energy $\Delta H$; $T_0 = 298.15$ K, $o_i = 0.209$, $\theta_j = 0.9$, $\phi = 0.7$.",
        equations = [
            raw"A_n = \max\!\left(0,\ \beta \min(A_c, A_j) - R_d\right), \qquad R_d = 0.015\, V_{c\max,25}\, \beta\, f(T)",
            raw"A_c = V_{c\max}\, \frac{c_i - \Gamma^*}{c_i + K_c\, (1 + o_i / K_o)}, \qquad A_j = J\, \frac{c_i - \Gamma^*}{4\, (c_i + 2\Gamma^*)}",
            raw"J = \frac{I + J_{\max} - \sqrt{(I + J_{\max})^2 - 4\, \theta_j\, I\, J_{\max}}}{2\, \theta_j}, \qquad I = \frac{\phi\, \mathrm{APAR}}{2}",
            raw"V_{c\max} = V_{c\max,25}\, f(T), \qquad J_{\max} = e\, V_{c\max,25}\, f(T), \qquad f(T) = \exp\!\left[\frac{\Delta H\, (T - T_0)}{R\, T_0\, T}\right]",
        ],
        source = "ClimaLand.jl src/standalone/Vegetation/photosynthesis_farquhar.jl (`c3_rubisco_assimilation_farquhar`, `c3_light_assimilation_farquhar`, `electron_transport_farquhar`, `max_electron_transport_farquhar`, `c3_dark_respiration_farquhar`, `update_photosynthesis!`), photosynthesis.jl",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:ci, "cᵢ", "Intercellular CO₂", NoUnits, 280e-6, (50e-6, 1200e-6); display = u"μmol/mol", kind = :driver),
            inp(:T, "T", "Leaf temperature", u"K", 298.15, (273.15, 318.15); display = u"°C", kind = :driver),
            inp(:APAR, "APAR", "PAR absorbed per leaf area", _LAND_flux_mol, 500e-6, (0.0, 2000e-6); display = _LAND_μmol_flux, kind = :driver),
            inp(:Vcmax25, "Vcmax25", "Leaf Vcmax at 25 °C", _LAND_flux_mol, 50e-6, (5e-6, 150e-6); display = _LAND_μmol_flux),
            inp(:β, "β", "Soil moisture stress factor", NoUnits, 1.0, (0.0, 1.0)),
        ],
        outputs = [
            out(:An, "Aₙ", "Net assimilation", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:Ac, "A_c", "Rubisco-limited gross assimilation (unstressed)", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:Aj, "A_j", "Light-limited gross assimilation (unstressed)", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:Rd, "R_d", "Leaf dark respiration", _LAND_flux_mol; display = _LAND_μmol_flux),
        ],
        f = leaf_an_ci,
    ),
    ParamModel(
        key = "pmodel",
        domain = :land,
        label = "Canopy photosynthesis (P-model, default)",
        description = raw"Optimality-based P-model (Stocker et al. 2020), ClimaLand's default photosynthesis, here fully acclimated to the current conditions; $c_a P$, $\Gamma^*$, $K = K_c (1 + o_i P / K_o)$ and VPD are in Pa, and $\eta^*$ is the viscosity of water relative to 25 °C. $\beta$ is the cost ratio ($\beta_{\mathrm{C3}}$, or 16.222 for C4), $\phi_0(T)$ the intrinsic quantum yield, $f_V$, $f_J$, $f_{R_d}$ temperature scalings from 25 °C and $c^* = 0.41$ ($L = 0$ if $m_j \le c^*$; $\sqrt{\mathrm{VPD}} / \xi$ is floored at 0.05). C3 and C4 (with $m_j = m_c = 1$) are computed separately and blended with weight $f_{\mathrm{C3}}$, as is $g_s = A / (c_a (1 - \chi))$.",
        equations = [
            raw"\chi = \frac{c_i}{c_a P} = \gamma + (1 - \gamma)\, \frac{\xi}{\xi + \sqrt{\mathrm{VPD}}}, \qquad \gamma = \frac{\Gamma^*}{c_a P}, \qquad \xi = \sqrt{\frac{\beta\, (K + \Gamma^*)}{1.6\, \eta^*}}",
            raw"V_{c\max,25} = \frac{\phi_0\, \mathrm{APAR}}{f_V(T)}\, \frac{m_j}{m_c}\, L, \qquad J_{\max,25} = \frac{4 \phi_0\, \mathrm{APAR}}{f_J(T)}\, \frac{L}{\sqrt{1 - L^2}}, \qquad L = \sqrt{1 - (c^* / m_j)^{2/3}}",
            raw"m_j = \frac{c_i - \Gamma^*}{c_i + 2\Gamma^*}, \qquad m_c = \frac{c_i - \Gamma^*}{c_i + K}, \qquad J = \frac{4 \phi_0\, \mathrm{APAR}}{\sqrt{1 + \left(4 \phi_0\, \mathrm{APAR} / (J_{\max,25}\, f_J)\right)^2}}",
            raw"\mathrm{GPP} = \beta_m \min\!\left(V_{c\max,25}\, f_V\, m_c,\ \tfrac{1}{4} J\, m_j\right), \qquad A_n = \max(0, \mathrm{GPP} - R_d), \qquad R_d = 0.015\, \beta_m\, V_{c\max,25}\, f_{R_d}",
        ],
        source = "ClimaLand.jl src/standalone/Vegetation/pmodel.jl (`compute_optimal_capacities`, `compute_blended_pmodel_photosynthesis`, `intercellular_co2_pmodel`, `optimal_xi`, `inst_temp_scaling`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:T, "T", "Canopy (air) temperature", u"K", 293.15, (273.15, 318.15); display = u"°C", kind = :driver),
            inp(:VPD, "VPD", "Vapour pressure deficit", u"Pa", 1000.0, (0.0, 4000.0); display = u"kPa", kind = :driver),
            inp(:APAR, "APAR", "PAR absorbed by the canopy", _LAND_flux_mol, 800e-6, (0.0, 2000e-6); display = _LAND_μmol_flux, kind = :driver),
            inp(:ca, "cₐ", "Atmospheric CO₂", NoUnits, 420e-6, (200e-6, 1000e-6); display = u"μmol/mol", kind = :driver),
            inp(:P_air, "P", "Air pressure", u"Pa", 101325.0, (60000.0, 105000.0); display = u"kPa", kind = :driver),
            inp(:βm, "βm", "Soil moisture stress factor", NoUnits, 1.0, (0.0, 1.0)),
            inp(:fractional_c3, "f_C3", "C3 fraction of the canopy", NoUnits, 1.0, (0.0, 1.0)),
            inp(:β_c3, "β_C3", "Unit cost ratio, C3", NoUnits, 146.0, (20.0, 500.0); log = true),
        ],
        outputs = [
            out(:GPP, "GPP", "Gross primary productivity", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:An, "Aₙ", "Net canopy assimilation", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:Rd, "R_d", "Canopy dark respiration", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:χ, "χ", "Optimal cᵢ/cₐ", NoUnits),
            out(:Vcmax25, "Vcmax25", "Acclimated canopy Vcmax at 25 °C", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:Jmax25, "Jmax25", "Acclimated canopy Jmax at 25 °C", _LAND_flux_mol; display = _LAND_μmol_flux),
            out(:gs_co2, "g_s", "Canopy stomatal conductance to CO₂", _LAND_flux_mol),
        ],
        f = pmodel,
    ),
    ParamModel(
        key = "medlyn",
        domain = :land,
        label = "Stomatal conductance (Medlyn)",
        description = raw"Medlyn et al. (2011) optimal stomatal conductance to water vapour per unit leaf area, where 1.6 is the ratio of H₂O to CO₂ diffusivity; it is scaled up to a canopy resistance with LAI and the molar volume of air $R T / P$. The intercellular CO₂ it implies is floored at the CO₂ compensation point $\Gamma^*(T)$ ($4.275 \times 10^{-5}$ mol/mol at 25 °C).",
        equations = [
            raw"g_s = g_0 + 1.6 \left(1 + \frac{g_1}{\sqrt{\mathrm{VPD}}}\right) \frac{A_n}{c_a}, \qquad r_s = \frac{P}{g_s\, R\, T\, \mathrm{LAI}}",
            raw"c_i = \max\!\left[c_a \left(1 - \frac{1}{1 + g_1 / \sqrt{\mathrm{VPD}}}\right),\ \Gamma^*(T)\right]",
        ],
        source = "ClimaLand.jl src/standalone/Vegetation/canopy_parameterizations.jl (`medlyn_term`, `medlyn_conductance`), stomatalconductance.jl (`update_canopy_conductance!`), photosynthesis_farquhar.jl (`intercellular_co2_farquhar`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:VPD, "VPD", "Vapour pressure deficit", u"Pa", 1000.0, (100.0, 4000.0); display = u"kPa", kind = :driver),
            inp(:An, "Aₙ", "Leaf net assimilation", _LAND_flux_mol, 10e-6, (0.0, 30e-6); display = _LAND_μmol_flux, kind = :driver),
            inp(:g1, "g₁", "Medlyn slope", u"Pa^(1/2)", 141.0, (30.0, 400.0); display = u"kPa^(1/2)"),
            inp(:g0, "g₀", "Minimum stomatal conductance", _LAND_flux_mol, 1e-4, (1e-5, 0.02); log = true),
            inp(:ca, "cₐ", "Atmospheric CO₂", NoUnits, 420e-6, (200e-6, 1000e-6); display = u"μmol/mol"),
            inp(:LAI, "LAI", "Leaf area index", NoUnits, 3.0, (0.1, 8.0)),
            inp(:T_air, "T", "Air temperature", u"K", 298.15, (263.15, 318.15); display = u"°C"),
            inp(:P_air, "P", "Air pressure", u"Pa", 101325.0, (60000.0, 105000.0); display = u"kPa"),
        ],
        outputs = [
            out(:gs, "g_s", "Leaf stomatal conductance to H₂O", _LAND_flux_mol),
            out(:r_canopy, "r_s", "Canopy stomatal resistance", u"s/m"),
            out(:ci, "cᵢ", "Intercellular CO₂", NoUnits; display = u"μmol/mol"),
        ],
        f = medlyn,
    ),
    ParamModel(
        key = "soil_moisture_stress",
        domain = :land,
        label = "Soil moisture stress factor (Tuzet vs piecewise)",
        description = raw"ClimaLand's two soil moisture stress options vs soil water content $\theta$. Tuzet (default): evaluated at a leaf water potential equal to the soil matric potential $\rho_l g \psi$ (steady state, van Genuchten closure with $m = 1 - 1/n$, $\theta$ floored at $\theta_r$). Piecewise (Egea et al. 2011): $\theta_{\mathrm{high}}$ is field capacity and $\theta_{\mathrm{low}}$ the water content at the wilting potential $\psi_{\mathrm{wilt}}$.",
        equations = [
            raw"\beta_m^{\mathrm{Tuzet}} = \min\!\left(1,\ \frac{1 + e^{s_c p_c}}{1 + e^{s_c (p_c - \rho_l g \psi)}}\right), \qquad \psi = -\frac{1}{\alpha} \left(S^{-1/m} - 1\right)^{1/n}, \qquad S = \min\!\left(\frac{\theta - \theta_r}{\nu - \theta_r},\ 1\right)",
            raw"\beta_m^{\mathrm{piecewise}} = \min\!\left[1,\ \max\!\left(\frac{\theta - \theta_{\mathrm{low}}}{\theta_{\mathrm{high}} - \theta_{\mathrm{low}}},\ 0\right)^{c}\,\right]",
            raw"\theta_{\mathrm{high}} = \theta_r + (\nu - \theta_r) \left(1 + m^{1 - 2n}\right)^{-m}, \qquad \theta_{\mathrm{low}} = \theta_r + (\nu - \theta_r) \left(1 + (\alpha\, |\psi_{\mathrm{wilt}}|)^n\right)^{-m}",
        ],
        source = "ClimaLand.jl src/standalone/Vegetation/soil_moisture_stress.jl (`compute_tuzet_moisture_stress`, `compute_piecewise_moisture_stress`, `piecewise_moisture_stress_thresholds`), plant_hydraulics.jl (`update_steady_state_leaf_water_potential!`), Soil/retention_models.jl",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:θ, "θ", "Soil water content", NoUnits, 0.15, (0.0, 0.5); kind = :driver),
            inp(:n, "n", "van Genuchten pore-size index (soil texture)", NoUnits, 1.56, (1.1, 3.0)),
            inp(:α, "α", "van Genuchten inverse air-entry potential", u"m^-1", 3.6, (0.3, 20.0); log = true),
            inp(:ν, "ν", "Soil porosity", NoUnits, 0.43, (0.3, 0.6)),
            inp(:θ_r, "θ_r", "Residual water content", NoUnits, 0.078, (0.0, 0.15)),
            inp(:pc, "p_c", "Tuzet reference water potential", u"Pa", -2.0e6, (-5.0e6, -0.3e6); display = u"MPa"),
            inp(:sc, "s_c", "Tuzet sensitivity", u"Pa^-1", 5e-6, (5e-7, 5e-5); display = u"MPa^-1", log = true),
            inp(:c, "c", "Piecewise curvature", NoUnits, 0.759, (0.2, 3.0)),
            inp(:ψ_wilt, "ψ_wilt", "Wilting potential (head)", u"m", -153.0, (-300.0, -50.0)),
        ],
        outputs = [
            out(:β_tuzet, "βm (Tuzet)", "Moisture stress factor, Tuzet", NoUnits),
            out(:β_piecewise, "βm (piecewise)", "Moisture stress factor, piecewise", NoUnits),
        ],
        f = soil_moisture_stress,
        axes = (:θ, :n),
    ),
    ParamModel(
        key = "van_genuchten",
        domain = :land,
        label = "Soil water retention & conductivity (van Genuchten–Mualem)",
        description = raw"van Genuchten (1980) water retention and Mualem conductivity as in ClimaLand's soil hydrology, with $m = 1 - 1/n$ and $\psi$ in m. Ice takes up pore space in $\psi$ (via $S_\psi$) and impedes flow ($\Omega = 3$), $\gamma = 0.0264$ K⁻¹ and $T_{\mathrm{ref}} = 288$ K set the viscosity factor, and the pressure is positive (specific storage $S_s = 10^{-3}$ m⁻¹) once $S_\psi > 1$; the Mualem factor is 1 for $S \ge 1$. Both $\theta_l$ and $\nu - \theta_i$ are floored just above $\theta_r$.",
        equations = [
            raw"\psi = -\frac{1}{\alpha} \left(S_\psi^{-1/m} - 1\right)^{1/n} \ \text{ if } S_\psi \le 1, \qquad \psi = \frac{\theta_l - (\nu - \theta_i)}{S_s} \ \text{ otherwise}",
            raw"S_\psi = \frac{\theta_l - \theta_r}{\nu - \theta_i - \theta_r}, \qquad S = \frac{\theta_l - \theta_r}{\nu - \theta_r}, \qquad \mathrm{pF} = \log_{10} \max(-100\, \psi,\ 1)",
            raw"K = K_{\mathrm{sat}}\, 10^{-\Omega f_i}\, e^{\gamma (T - T_{\mathrm{ref}})} \sqrt{S} \left[1 - \left(1 - S^{1/m}\right)^m\right]^2, \qquad f_i = \frac{\theta_i}{\min(\theta_l, \nu - \theta_i) + \theta_i - \theta_r}",
        ],
        source = "ClimaLand.jl src/standalone/Soil/soil_hydrology_parameterizations.jl (`pressure_head`, `matric_potential`, `hydraulic_conductivity(::vanGenuchten)`, `impedance_factor`, `viscosity_factor`), energy_hydrology.jl (`update_aux!`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:θ_l, "θ_l", "Soil liquid water content", NoUnits, 0.25, (0.08, 0.55); kind = :driver),
            inp(:T, "T", "Soil temperature", u"K", 288.15, (263.15, 318.15); display = u"°C", kind = :driver),
            inp(:θ_i, "θ_i", "Soil ice content", NoUnits, 0.0, (0.0, 0.3)),
            inp(:ν, "ν", "Soil porosity", NoUnits, 0.43, (0.3, 0.6)),
            inp(:θ_r, "θ_r", "Residual water content", NoUnits, 0.078, (0.0, 0.15)),
            inp(:α, "α", "Inverse air-entry potential", u"m^-1", 3.6, (0.3, 20.0); log = true),
            inp(:n, "n", "Pore-size distribution index", NoUnits, 1.56, (1.05, 3.0)),
            inp(:K_sat, "K_sat", "Saturated hydraulic conductivity", u"m/s", 2.89e-6, (1e-8, 1e-4); display = u"mm/hr", log = true),
        ],
        outputs = [
            out(:ψ, "ψ", "Pressure head (matric potential)", u"m"),
            out(:pF, "pF", "pF = log₁₀(−ψ in cm), floored at 0", NoUnits),
            out(:K, "K", "Hydraulic conductivity", u"m/s"; display = u"mm/hr"),
        ],
        f = van_genuchten_mualem,
        axes = (:θ_l, :n),
    ),
    ParamModel(
        key = "balland_arp",
        domain = :land,
        label = "Soil thermal conductivity (Balland & Arp)",
        description = raw"Balland & Arp (2005) soil thermal conductivity as in ClimaLand, interpolating between dry and saturated soil with the Kersten number $K_e$ of the degree of saturation $S_r$; in frozen soil ($\theta_i > 0$) $K_e = S_r^{1 + \nu_{\mathrm{om}}}$ instead. Solids are organic matter, quartz and other minerals (gravel counts as minerals in $\kappa_s$), $\rho_b = (1 - \nu) \rho_p$ is the dry bulk density, $\rho_p$ and $\rho c_{\mathrm{ss}}$ are the composition-weighted particle density and solid heat capacity, and $\kappa_{\mathrm{qz}} = 8$, $\kappa_{\mathrm{min}} = 2.5$, $\kappa_{\mathrm{om}} = 0.25$, $\kappa_{\mathrm{liq}} = 0.57$, $\kappa_{\mathrm{ice}} = 2.21$, $\kappa_{\mathrm{air}} = 0.024$ W m⁻¹ K⁻¹. Water contents are capped so that $\theta_l \le \nu$ and $\theta_i \le \nu - \theta_l$.",
        equations = [
            raw"\kappa = K_e\, \kappa_{\mathrm{sat}} + (1 - K_e)\, \kappa_{\mathrm{dry}}, \qquad \kappa_{\mathrm{sat}} = \left(\kappa_s^{1 - \nu} \kappa_{\mathrm{liq}}^{\nu}\right)^{\theta_l / \theta_w} \left(\kappa_s^{1 - \nu} \kappa_{\mathrm{ice}}^{\nu}\right)^{\theta_i / \theta_w}, \qquad \theta_w = \theta_l + \theta_i",
            raw"K_e = S_r^{(1 + \nu_{\mathrm{om}} - 0.24\, \nu_{\mathrm{qz}} - \nu_{\mathrm{gr}})/2} \left[\left(1 + e^{-18.3\, S_r}\right)^{-3} - \left(\frac{1 - S_r}{2}\right)^3\right]^{1 - \nu_{\mathrm{om}}}, \qquad S_r = \frac{\theta_w}{\nu}",
            raw"\kappa_s = \kappa_{\mathrm{om}}^{\nu_{\mathrm{om}}}\, \kappa_{\mathrm{qz}}^{\nu_{\mathrm{qz}}}\, \kappa_{\mathrm{min}}^{1 - \nu_{\mathrm{om}} - \nu_{\mathrm{qz}}}, \qquad \kappa_{\mathrm{dry}} = \frac{(0.053\, \kappa_s - \kappa_{\mathrm{air}})\, \rho_b + \kappa_{\mathrm{air}}\, \rho_p}{\rho_p - 0.947\, \rho_b}",
            raw"\rho c = (1 - \nu)\, \rho c_{\mathrm{ss}} + \theta_l\, \rho_l c_l + \theta_i\, \rho_i c_i, \qquad D_T = \frac{\kappa}{\rho c}",
        ],
        source = "ClimaLand.jl src/standalone/Soil/soil_heat_parameterizations.jl (`kersten_number`, `thermal_conductivity`, `κ_sat`, `κ_dry`, `κ_solid`, `volumetric_heat_capacity`), energy_hydrology.jl (`EnergyHydrologyParameters`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:θ_l, "θ_l", "Soil liquid water content", NoUnits, 0.2, (0.0, 0.6); kind = :driver),
            inp(:θ_i, "θ_i", "Soil ice content", NoUnits, 0.0, (0.0, 0.6); kind = :driver),
            inp(:ν, "ν", "Soil porosity", NoUnits, 0.45, (0.3, 0.7)),
            inp(:ν_ss_om, "ν_om", "Organic-matter fraction of solids", NoUnits, 0.05, (0.0, 1.0)),
            inp(:ν_ss_quartz, "ν_qz", "Quartz fraction of solids", NoUnits, 0.4, (0.0, 1.0)),
            inp(:ν_ss_gravel, "ν_gr", "Gravel fraction of solids", NoUnits, 0.0, (0.0, 0.5)),
        ],
        outputs = [
            out(:κ, "κ", "Thermal conductivity", u"W/m/K"),
            out(:K_e, "K_e", "Kersten number", NoUnits),
            out(:ρc, "ρc", "Volumetric heat capacity", u"J/m^3/K"; display = u"MJ/m^3/K"),
            out(:D_T, "D_T", "Thermal diffusivity", u"m^2/s"; display = u"mm^2/s"),
        ],
        f = balland_arp,
    ),
    ParamModel(
        key = "plant_hydraulics",
        domain = :land,
        label = "Plant hydraulics (Weibull xylem conductivity)",
        description = raw"Weibull xylem vulnerability curve of ClimaLand's plant hydraulics ($K = K_{\mathrm{sat}}$ for $\psi > 0$), the Darcy water flux from stem to leaf across a height $\Delta z$, and the Tuzet moisture stress factor (ClimaLand default) at the leaf water potential. Potentials are in Pa; $\rho_l g = 9810$ Pa m⁻¹ converts them to water head.",
        equations = [
            raw"K(\psi) = K_{\mathrm{sat}} \exp\!\left[-\left(\frac{\psi}{\psi_{63}}\right)^{c}\right], \qquad K_{\mathrm{leaf}} = K(\psi_{\mathrm{leaf}}), \quad K_{\mathrm{stem}} = K(\psi_{\mathrm{stem}})",
            raw"F = -\frac{K_{\mathrm{stem}}\, K_{\mathrm{leaf}}}{K_{\mathrm{stem}} + K_{\mathrm{leaf}}} \left(\frac{\psi_{\mathrm{leaf}} - \psi_{\mathrm{stem}}}{\rho_l\, g\, \Delta z} + 1\right)",
            raw"\mathrm{PLC} = 1 - \frac{K_{\mathrm{leaf}}}{K_{\mathrm{sat}}}, \qquad \beta_m = \min\!\left(1,\ \frac{1 + e^{s_c p_c}}{1 + e^{s_c (p_c - \psi_{\mathrm{leaf}})}}\right)",
        ],
        source = "ClimaLand.jl src/standalone/Vegetation/plant_hydraulics.jl (`hydraulic_conductivity(::Weibull)`, `water_flux`, `harmonic_mean`), soil_moisture_stress.jl (`compute_tuzet_moisture_stress`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:ψ_leaf, "ψ_leaf", "Leaf water potential", u"Pa", -1.5e6, (-8e6, 0.0); display = u"MPa", kind = :driver),
            inp(:ψ_stem, "ψ_stem", "Stem water potential", u"Pa", -0.5e6, (-8e6, 0.0); display = u"MPa", kind = :driver),
            inp(:K_sat, "K_sat", "Maximum xylem conductivity", u"m/s", 7e-8, (1e-9, 1e-6); log = true),
            inp(:ψ63, "ψ₆₃", "Potential at 63% conductivity loss", u"Pa", -408.16326530612247 * _LAND_ρg, (-10e6, -0.5e6); display = u"MPa"),
            inp(:c, "c", "Weibull shape parameter", NoUnits, 4.0, (1.0, 10.0)),
            inp(:Δz, "Δz", "Stem-to-leaf height difference", u"m", 5.0, (0.5, 40.0)),
            inp(:pc, "p_c", "Tuzet reference water potential", u"Pa", -2.0e6, (-5.0e6, -0.3e6); display = u"MPa"),
            inp(:sc, "s_c", "Tuzet sensitivity", u"Pa^-1", 5e-6, (5e-7, 5e-5); display = u"MPa^-1", log = true),
        ],
        outputs = [
            out(:flux, "F", "Stem-to-leaf water flux (per xylem area index)", u"m/s"; display = u"mm/d"),
            out(:K_leaf, "K_leaf", "Leaf xylem conductivity", u"m/s"),
            out(:PLC, "PLC", "Percent loss of leaf conductivity", NoUnits; display = u"percent"),
            out(:βm, "βm", "Tuzet moisture stress factor", NoUnits),
        ],
        f = plant_hydraulics,
    ),
    ParamModel(
        key = "topmodel_runoff",
        domain = :land,
        label = "Runoff (TOPMODEL / SIMTOP)",
        description = raw"TOPMODEL-based runoff (SIMTOP, Niu et al. 2005) as in ClimaLand's TOPMODELRunoff with the Richards soil model: the saturated fraction of the cell grows as the water table (depth $z_\nabla$) rises, the surface water input $P$ infiltrates the unsaturated part at most at the infiltration capacity $K_{\mathrm{sat}}$ (no ice or viscosity factors), and the rest runs off. Fluxes are shown as positive magnitudes.",
        equations = [
            raw"f_{\mathrm{sat}} = \min\!\left(f_{\max}\, e^{-f_{\mathrm{over}}\, z_\nabla / 2},\ 1\right)",
            raw"I = (1 - f_{\mathrm{sat}}) \min(K_{\mathrm{sat}}, P), \qquad R_s = P - I",
            raw"R_{\mathrm{ss}} = R_{\mathrm{sb}}\, e^{-f_{\mathrm{over}}\, z_\nabla}\, \frac{\max(d - z_\nabla,\ 0)}{d}",
        ],
        source = "ClimaLand.jl src/standalone/Soil/Runoff/Runoff.jl (`topmodel_surface_infiltration`, `topmodel_ss_flux`, `update_infiltration_water_flux!`, `soil_infiltration_capacity`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:z∇, "z∇", "Water-table depth", u"m", 2.0, (0.0, 10.0); kind = :driver),
            inp(:P, "P", "Water input at the surface (rain + melt)", u"m/s", 10.0 / 3.6e6, (0.0, 100.0 / 3.6e6); display = u"mm/hr", kind = :driver),
            inp(:f_max, "f_max", "Maximum saturated fraction", NoUnits, 0.4, (0.0, 1.0)),
            inp(:f_over, "f_over", "Water-table decay parameter", u"m^-1", 1.0, (0.1, 10.0); log = true),
            inp(:R_sb, "R_sb", "Subsurface runoff at z∇ = 0", u"m/s", 1.484e-7, (1e-9, 1e-5); display = u"mm/d", log = true),
            inp(:K_sat, "K_sat", "Surface infiltration capacity (K_sat)", u"m/s", 2.89e-6, (1e-8, 1e-4); display = u"mm/hr", log = true),
            inp(:depth, "d", "Soil column depth", u"m", 50.0, (5.0, 100.0)),
        ],
        outputs = [
            out(:R_s, "R_s", "Surface runoff", u"m/s"; display = u"mm/hr"),
            out(:f_sat, "f_sat", "Saturated fraction", NoUnits),
            out(:infiltration, "I", "Infiltration", u"m/s"; display = u"mm/hr"),
            out(:R_ss, "R_ss", "Subsurface runoff", u"m/s"; display = u"mm/d"),
        ],
        f = topmodel_runoff,
    ),
    ParamModel(
        key = "snow_albedo",
        domain = :land,
        label = "Snow albedo (zenith angle & density)",
        description = raw"ClimaLand's ZenithAngleAlbedoModel for snow: brighter at low sun (large $\theta_s$), darker for dense (wet, coarse-grained) snow once $\rho_{\mathrm{snow}} / \rho_l$ exceeds $x_0$; $\rho_l = 1000$ kg m⁻³, and the result is clipped to [0, 1].",
        equations = [
            raw"\alpha_{\mathrm{snow}} = \min\!\left[1 - \beta \left(\frac{\rho_{\mathrm{snow}}}{\rho_l} - x_0\right),\ 1\right] \left(\alpha_0 + \Delta\alpha\, e^{-k \cos\theta_s}\right)",
        ],
        source = "ClimaLand.jl src/standalone/Snow/snow_parameterizations.jl (`update_snow_albedo!(…, ::ZenithAngleAlbedoModel, …)`), Snow.jl (`ZenithAngleAlbedoModel`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:θs, "θs", "Solar zenith angle", u"rad", deg2rad(45.0), (0.0, deg2rad(89.0)); display = u"°", kind = :driver),
            inp(:ρ_snow, "ρ_snow", "Snow density", u"kg/m^3", 200.0, (50.0, 600.0); kind = :driver),
            inp(:α_0, "α₀", "Minimum (overhead-sun) albedo term", NoUnits, 0.59, (0.3, 0.9)),
            inp(:Δα, "Δα", "Zenith-angle albedo increase", NoUnits, 0.4, (0.0, 0.6)),
            inp(:k, "k", "Zenith-angle decay rate", NoUnits, 1.96, (0.1, 10.0)),
            inp(:β, "β", "Density sensitivity", NoUnits, 0.97, (0.0, 1.0)),
            inp(:x0, "x₀", "Relative density where darkening starts", NoUnits, 0.2, (0.0, 1.0)),
        ],
        outputs = [out(:α_snow, "α_snow", "Snow albedo", NoUnits)],
        f = snow_albedo,
    ),
    ParamModel(
        key = "snow_cover_fraction",
        domain = :land,
        label = "Snow cover fraction (Wu & Wu)",
        description = raw"Wu & Wu (2004) snow cover fraction (ClimaLand's WuWuSnowCoverFractionModel): cover saturates with the grid-cell mean snow depth $z_{\mathrm{snow}}$, and coarser grids (larger $\Delta x$, in degrees) get a smaller scaling $\beta_{\mathrm{scf}}$.",
        equations = [
            raw"\mathrm{scf} = \min\!\left(\beta_{\mathrm{scf}}\, \frac{z_{\mathrm{snow}}}{z_{\mathrm{snow}} + z_0},\ 1\right)",
            raw"\beta_{\mathrm{scf}} = \max\!\left[\beta_0 - \gamma\, (\Delta x - 1.5^\circ),\ \beta_{\min}\right]",
        ],
        source = "ClimaLand.jl src/standalone/Snow/snow_parameterizations.jl (`update_snow_cover_fraction!`), Snow.jl (`WuWuSnowCoverFractionModel`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:z_snow, "z_snow", "Snow depth (grid-cell mean)", u"m", 0.1, (0.0, 1.0); display = u"cm", kind = :driver),
            inp(:horz_degree_res, "Δx", "Horizontal resolution", u"°", 1.0, (0.25, 5.0)),
            inp(:β0, "β₀", "β_scf at 1.5° resolution", NoUnits, 1.77, (1.0, 3.0)),
            inp(:γ, "γ", "Resolution sensitivity of β_scf", u"°^-1", 0.08, (0.01, 0.3)),
            inp(:β_min, "β_min", "Minimum β_scf", NoUnits, 1.0, (0.5, 2.0)),
            inp(:z0, "z₀", "Snow depth scale", u"m", 0.106, (0.02, 0.5); display = u"cm"),
        ],
        outputs = [
            out(:scf, "scf", "Snow cover fraction", NoUnits),
            out(:β_scf, "β_scf", "Resolution-dependent scaling", NoUnits),
        ],
        f = snow_cover_fraction,
        axes = (:z_snow, :horz_degree_res),
    ),
    ParamModel(
        key = "snow_thermal",
        domain = :land,
        label = "Snow thermal conductivity & damping depth",
        description = raw"Snow thermal conductivity vs density: Sturm et al. (1997), the ClimaLand default (density capped at $\rho_{\max} = 600$ kg m⁻³), and Jordan (1991) for comparison, with $\rho_i = 916.7$ kg m⁻³, $\kappa_{\mathrm{ice}} = 2.21$ and $\kappa_{\mathrm{air}} = 0.024$ W m⁻¹ K⁻¹. The diurnal damping depth $d_0$ ($t_{\mathrm{day}} = 86400$ s, $c_i = 2070$ J kg⁻¹ K⁻¹) gives the surface-temperature scaling length $d_{\mathrm{sfc}}$ of a snowpack of depth $z_{\mathrm{snow}}$.",
        equations = [
            raw"\kappa_{\mathrm{snow}} = \begin{cases} 0.023 + 0.2\, x & x < 0.17 \\ 0.138 - 0.93\, x + 2.72\, x^2 & x \ge 0.17 \end{cases}, \qquad x = \frac{\min(\rho_{\mathrm{snow}}, \rho_{\max})}{\rho_i}",
            raw"\kappa_{\mathrm{Jordan}} = \kappa_{\mathrm{air}} + \left[0.07\, \frac{\rho_{\mathrm{snow}}}{\rho_i} + 0.93 \left(\frac{\rho_{\mathrm{snow}}}{\rho_i}\right)^2\right] (\kappa_{\mathrm{ice}} - \kappa_{\mathrm{air}})",
            raw"d_0 = \sqrt{\frac{\kappa_{\mathrm{snow}}\, t_{\mathrm{day}}}{\pi\, c_i\, \rho_{\mathrm{snow}}}}, \qquad d_{\mathrm{sfc}} = d_0 \left(1 - e^{-z_{\mathrm{snow}} / d_0}\right)",
        ],
        source = "ClimaLand.jl src/standalone/Snow/snow_parameterizations.jl (`snow_thermal_conductivity`, `diurnal_damping_depth`, `surface_temp_scaling_length`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:ρ_snow, "ρ_snow", "Snow density", u"kg/m^3", 250.0, (50.0, 600.0); kind = :driver),
            inp(:z_snow, "z_snow", "Snow depth", u"m", 0.3, (0.0, 2.0); display = u"cm", kind = :driver),
        ],
        outputs = [
            out(:d_sfc, "d_sfc", "Surface-temperature scaling length", u"m"; display = u"cm"),
            out(:κ_snow, "κ_snow", "Thermal conductivity (Sturm, default)", u"W/m/K"),
            out(:κ_jordan, "κ_Jordan", "Thermal conductivity (Jordan)", u"W/m/K"),
            out(:d0, "d₀", "Diurnal damping depth", u"m"; display = u"cm"),
        ],
        f = snow_thermal,
    ),
    ParamModel(
        key = "soil_gas_diffusivity",
        domain = :land,
        label = "Soil CO₂ / O₂ diffusivity",
        description = raw"Soil gas diffusivity of Ryan et al. (2018) after Moldrup, as used by ClimaLand's soil CO₂ model: the free-air diffusivity $D_{\mathrm{ref}}$ ($1.39 \times 10^{-5}$ m² s⁻¹ for $D_{\mathrm{CO_2}}$, $1.67 \times 10^{-5}$ for $D_{\mathrm{O_2}}$) is scaled to soil temperature and pressure ($T_0 = 273.16$ K, $P_0 = 101325$ Pa) and reduced by the tortuous air-filled pore space $\theta_a$. $\theta_{a,100}$ is the air content at $\psi = -1$ m and $b$ a Campbell-type exponent from the van Genuchten curve ($m = 1 - 1/n$).",
        equations = [
            raw"D = D_{\mathrm{ref}} \left(\frac{T_s}{T_0}\right)^{1.75} \frac{P_0}{P} \left(2\, \theta_{a,100}^3 + 0.04\, \theta_{a,100}\right) \min\!\left(\frac{\theta_a}{\theta_{a,100}},\ 5\right)^{2 + 3/b}",
            raw"\theta_a = \max(\nu - \theta,\ 0), \qquad \theta_{a,100} = (\nu - \theta_r) \left[1 - \left(1 + (\alpha \cdot 1\,\mathrm{m})^n\right)^{-m}\right], \qquad b = \frac{1 + m}{n\, m^2}",
        ],
        source = "ClimaLand.jl src/standalone/Soil/Biogeochemistry/co2_parameterizations.jl (`co2_diffusivity`, `o2_diffusivity`, `gas_diffusivity_in_soil`, `air_filled_porosity_100cm`), Soil/soil_hydrology_parameterizations.jl (`approximate_ψ_S_slope`)",
        provenance = _LAND_PROVENANCE,
        inputs = [
            inp(:T_soil, "Tₛ", "Soil temperature", u"K", 293.15, (263.15, 318.15); display = u"°C", kind = :driver),
            inp(:θ_w, "θ", "Soil water content (liquid + ice)", NoUnits, 0.2, (0.0, 0.6); kind = :driver),
            inp(:P_sfc, "P", "Surface air pressure", u"Pa", 101325.0, (60000.0, 105000.0); display = u"kPa"),
            inp(:ν, "ν", "Soil porosity", NoUnits, 0.43, (0.3, 0.6)),
            inp(:θ_r, "θ_r", "Residual water content", NoUnits, 0.078, (0.0, 0.15)),
            inp(:α, "α", "van Genuchten inverse air-entry potential", u"m^-1", 3.6, (0.3, 20.0); log = true),
            inp(:n, "n", "van Genuchten pore-size index", NoUnits, 1.56, (1.05, 3.0)),
        ],
        outputs = [
            out(:D_co2, "D_CO₂", "CO₂ diffusivity in soil", u"m^2/s"; display = u"mm^2/s"),
            out(:D_o2, "D_O₂", "O₂ diffusivity in soil", u"m^2/s"; display = u"mm^2/s"),
            out(:θ_a, "θ_a", "Air-filled porosity", NoUnits),
        ],
        f = soil_gas_diffusivity,
    ),
]
