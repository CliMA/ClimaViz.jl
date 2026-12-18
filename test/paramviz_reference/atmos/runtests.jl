# Reference check of the ParamViz atmosphere models (ext/ParamVizExt/models_atmos.jl)
# against ClimaAtmos and the packages it calls (Thermodynamics, CloudMicrophysics,
# SurfaceFluxes, Insolation), at the versions this environment resolves to.
#
# Run (from the repository root):
#     julia --project=test/paramviz_reference/atmos -e 'using Pkg; Pkg.instantiate()'
#     julia --project=test/paramviz_reference/atmos test/paramviz_reference/atmos/runtests.jl
#
# Each reference calls the real package functions with parameters built from
# `ClimaAtmos.create_toml_dict` (ClimaParams defaults + ClimaAtmos'
# toml/default_parameters.toml), overriding the entries that are model inputs by their
# ClimaParams names, so the parameter-name mapping is checked as well as the formulas.
# `atmos_smagorinsky_les` has no reference: ClimaAtmos computes it in inline lazy
# broadcasts over fields, with no scalar function to call (checked by re-reading).

include(joinpath(@__DIR__, "..", "harness.jl"))

import ClimaAtmos as CA
import ClimaAtmos.Parameters as CAP
import ClimaParams as CP
import Thermodynamics as TD
import Thermodynamics.Parameters as TP
import CloudMicrophysics.Parameters as CMP
import CloudMicrophysics.Microphysics1M as CM1
import CloudMicrophysics.Microphysics0M as CM0
import CloudMicrophysics.Common as CMC
import SurfaceFluxes as SF
import SurfaceFluxes.UniversalFunctions as UF
import SurfaceFluxes.Parameters as SFP
import Insolation
import Insolation.Parameters as IP
using Dates

const FT = Float64

# ClimaAtmos' parameter set, and the same with some ClimaParams entries overridden.
# (`CP.create_toml_dict` merges the override into `default_file` in place, hence the copy.)
const CA_TOML = CA.create_toml_dict(FT)
ca_toml(; kw...) = CP.create_toml_dict(FT;
    override_file = Dict(String(k) => Dict("value" => Float64(v), "type" => "float") for (k, v) in kw),
    default_file = deepcopy(CA_TOML.data))

const PARAMS = CA.ClimaAtmosParameters(CA_TOML)
const THP = CAP.thermodynamics_params(PARAMS)       # == TP.ThermodynamicsParameters(CA_TOML)
const SFP0 = CAP.surface_fluxes_params(PARAMS)     # SurfaceFluxesParameters(toml, UF.GryanikParams)
const TCP = CAP.turbconv_params(PARAMS)

"""
    with_edges(points; p = 0.25, transform = identity)

A `prepare` for [`Reference`](@ref) that, with probability `p`, overwrites some
inputs of a random draw with one of the `points` (branch switches, zeros, range
ends) so that edge cases are compared too; `transform` then adjusts the inputs.
"""
with_edges(points; p = 0.25, transform = identity) = function (rng, x)
    rand(rng) < p && (x = merge(x, points[rand(rng, 1:length(points))]))
    return transform(x), nothing
end

const REFERENCES = Dict{String, Reference}()

# ----------------------------------------------------------------------------- thermodynamics
# Thermodynamics: air_density, saturation_vapor_pressure, q_vap_saturation,
# relative_humidity, potential_temperature_given_pressure, virtual_temperature,
# latent_heat_vapor.
function ref_moist_thermo(::Any = nothing; T, p, q_tot)
    ρ = TD.air_density(THP, T, p, q_tot)
    return (;
        e_sat_liq = TD.saturation_vapor_pressure(THP, T, TD.Liquid()),
        e_sat = TD.saturation_vapor_pressure(THP, T),
        q_sat = TD.q_vap_saturation(THP, T, ρ),
        RH = TD.relative_humidity(THP, T, p, q_tot),
        theta = TD.potential_temperature_given_pressure(THP, T, p, q_tot),
        T_v = TD.virtual_temperature(THP, T, q_tot),
        rho = ρ,
        L_v = TD.latent_heat_vapor(THP, T),
    )
end
REFERENCES["atmos_moist_thermo"] = Reference(ref_moist_thermo; prepare = with_edges([
    (T = 273.05,), (T = 273.16,), (T = 240.0,), (T = 232.0,), (T = 300.0, q_tot = 0.03), (q_tot = 0.0,),
]))

# Thermodynamics: liquid_fraction_ramp, latent_heat_mixed, saturation_vapor_pressure
# (mixture), q_vap_saturation_from_pressure, with T_icenuc and pow_icenuc set by name.
function ref_liquid_fraction(::Any = nothing; T, p, T_icenuc, pow_icenuc)
    thp = TP.ThermodynamicsParameters(ca_toml(; temperature_homogenous_nucleation = T_icenuc, pow_icenuc))
    λ = TD.liquid_fraction_ramp(thp, T)
    return (;
        lambda = λ,
        L_mix = TD.latent_heat_mixed(thp, T, λ),
        e_sat = TD.saturation_vapor_pressure(thp, T),
        q_sat = TD.q_vap_saturation_from_pressure(thp, 0.0, p, T),
        S_ice = TD.saturation_vapor_pressure(thp, T, TD.Liquid()) / TD.saturation_vapor_pressure(thp, T, TD.Ice()),
    )
end
REFERENCES["atmos_liquid_fraction"] = Reference(ref_liquid_fraction; prepare = with_edges([
    (T = 274.0,), (T = 230.0,), (T = 273.15,), (T = 250.0, pow_icenuc = 0.3), (T = 265.0, T_icenuc = 265.0),
]))

# ----------------------------------------------------------------------------- Held–Suarez
# ClimaAtmos compute_ΔρT / height_factor / compute_σ at a sea-level surface. dT/dt is
# linear in T, −k_T (T − T_eq), so k_T and T_eq are recovered from two temperatures;
# theta_eq is derived from T_eq and not compared.
function ref_held_suarez(::Any = nothing; lat, p, T, delta_T_y_diff, delta_theta_z_diff, T_equator, T_min, sigma_b)
    s = CA.HeldSuarezForcingParams{FT}(delta_T_y_diff, CAP.day(PARAMS), sigma_b, CAP.R_d(PARAMS), T_min,
        T_equator, delta_theta_z_diff, CAP.p_ref_theta(PARAMS), CAP.kappa_d(PARAMS), CAP.grav(PARAMS),
        CAP.MSLP(PARAMS))
    R_d = CAP.R_d(PARAMS)
    T_sfc = 288.0   # only used to reduce MSLP to the surface, irrelevant at z_surface = 0
    dTdt(Tx) = (ρ = p / (R_d * Tx); -CA.compute_ΔρT(T_sfc, ρ, p, lat, 0.0, s) / ρ)
    d1 = dTdt(T)
    k_T = (d1 - dTdt(T + 10)) / 10
    return (;
        dTdt = d1, k_T, T_eq = T + d1 / k_T,
        k_v = CA.height_factor(0.0, p, T_sfc, s) / CAP.day(PARAMS),
        sigma = CA.compute_σ(0.0, p, T_sfc, s),
    )
end
REFERENCES["atmos_held_suarez"] = Reference(ref_held_suarez; prepare = with_edges([
    (p = 7.0e4,), (p = 101325.0, lat = 0.0), (lat = 90.0,), (lat = -60.0, p = 2.0e4), (p = 1000.0, T_min = 250.0),
]))

# ----------------------------------------------------------------------------- insolation
# Insolation: daily_distance_zenith_angle + insolation (the path of daily_insolation, with
# the orbital parameters as inputs) and distance_declination_mean_anomaly. The model
# time t (s since 2000-01-01T00:00) is rounded to whole milliseconds so that the model
# and the DateTime passed to Insolation are the same instant. F_ideal (ClimaAtmos'
# idealized insolation, an inline formula) is not compared.
function ref_insolation(::Any = nothing; lat, t, obliquity, eccentricity, lon_perihelion, S0)
    ip = IP.InsolationParameters(ca_toml(; total_solar_irradiance = S0))
    date = DateTime(2000, 1, 1) + Millisecond(round(Int, t * 1000))
    orb = (lon_perihelion, obliquity, eccentricity)
    (; daily_θ, d) = Insolation.daily_distance_zenith_angle(date, lat, orb, ip)
    (; F, S, μ) = Insolation.insolation(daily_θ, d, ip)
    _, δ, _ = Insolation.distance_declination_mean_anomaly(Insolation.years_since_epoch(ip, date), orb, ip)
    return (; F, mu = μ, S, delta = δ)
end
REFERENCES["atmos_insolation"] = Reference(ref_insolation; prepare = with_edges([
        (lat = 89.0, t = 172 * 86400.0), (lat = -89.0, t = 172 * 86400.0),   # polar night / day
        (lat = 75.0, t = 355 * 86400.0), (lat = 0.0, t = 80 * 86400.0), (lat = 90.0,), (lat = -90.0,),
    ]; transform = x -> merge(x, (; t = round(x.t * 1000) / 1000))))

# ----------------------------------------------------------------------------- surface layer
# SurfaceFluxes (Gryanik universal functions, PointValueScheme, as built by ClimaAtmos):
# drag_coefficient, heat_exchange_coefficient, UF.phi, UF.psi.
function ref_mo_transfer(::Any = nothing; zeta, z0m, dz, z0h, kappa, Pr_0, a_m, b_m, a_h, b_h)
    sfp = SFP.SurfaceFluxesParameters(ca_toml(;
            von_karman_constant = kappa, prandtl_number_0_gryanik = Pr_0, coefficient_a_m_gryanik = a_m,
            coefficient_b_m_gryanik = b_m, coefficient_a_h_gryanik = a_h, coefficient_b_h_gryanik = b_h),
        UF.GryanikParams)
    ufp = SFP.uf_params(sfp)
    sch = UF.PointValueScheme()
    return (;
        C_D = SF.drag_coefficient(sfp, zeta, z0m, dz, sch),
        C_H = SF.heat_exchange_coefficient(sfp, zeta, z0m, z0h, dz, sch),
        phi_m = UF.phi(ufp, zeta, UF.MomentumTransport()),
        phi_h = UF.phi(ufp, zeta, UF.HeatTransport()),
        psi_m = UF.psi(ufp, zeta, UF.MomentumTransport()),
        psi_h = UF.psi(ufp, zeta, UF.HeatTransport()),
    )
end
REFERENCES["atmos_mo_transfer"] = Reference(ref_mo_transfer; prepare = with_edges([
    (zeta = 0.0,), (zeta = -1e-8,), (zeta = 1e-8,), (zeta = -5.0, z0m = 0.1, dz = 2.0), (zeta = 5.0,),
]))

# SurfaceFluxes.surface_fluxes with prescribed exchange coefficients C_D = C_H, as in
# ClimaAtmos' default surface (surface_state_to_conditions: surface density by
# SF.surface_density, saturated surface over liquid); the buoyancy flux is the one
# ClimaAtmos reports (atmos_surface_conditions, with its ρ_sfc).
function ref_bulk_fluxes(::Any = nothing; U, Ts_Ta_diff, T_air, RH_air, p_air, dz, C_H, gustiness)
    q = TD.q_vap_from_RH(THP, p_air, T_air, RH_air, TD.Liquid())
    ρ_int = TD.air_density(THP, T_air, p_air, q)
    T_sfc = T_air + Ts_Ta_diff
    ρ_sfc = SF.surface_density(SFP0, T_air, ρ_int, T_sfc, dz, q, 0.0, 0.0)
    q_vap_sfc = TD.q_vap_saturation(THP, T_sfc, ρ_sfc, TD.Liquid())
    config = SF.SurfaceFluxConfig(SF.ConstantRoughnessParams{FT}(), SF.ConstantGustinessSpec(gustiness))
    inputs = SF.build_surface_flux_inputs(T_air, q, 0.0, 0.0, ρ_int, T_sfc, q_vap_sfc, 0.0,
        dz, 0.0, (U, 0.0), (0.0, 0.0), config, nothing, SF.FluxSpecs(Cd = C_H, Ch = C_H), nothing, nothing)
    sc = SF.surface_fluxes(SFP0, inputs, UF.PointValueScheme(), nothing)
    return (;
        shf = sc.shf, lhf = sc.lhf, evap = sc.evaporation, tau = -sc.ρτxz, ustar = sc.ustar,
        buoy_flux = SF.buoyancy_flux(SFP0, sc.shf, sc.lhf, sc.T_sfc, ρ_sfc, sc.q_vap_sfc),
        L_MO = sc.L_MO, q_vap_sfc = sc.q_vap_sfc,
    )
end
REFERENCES["atmos_bulk_fluxes"] = Reference(ref_bulk_fluxes; prepare = with_edges([
    (U = 0.0,), (U = 0.5, gustiness = 0.0), (Ts_Ta_diff = 0.0, RH_air = 1.0), (Ts_Ta_diff = -10.0,),
]))

# SurfaceFluxes COARE3RoughnessParams: momentum_and_scalar_roughness, charnock_parameter
# (at SurfaceFluxes' neutral 10-m wind proxy), and neutral (ζ = 0) exchange coefficients.
function ref_coare_roughness(::Any = nothing; ustar, z_ref, alpha_low, alpha_high, u_low, u_high, nu_air)
    spec = SF.COARE3RoughnessParams{FT}(; kinematic_visc = nu_air, z0m_default = 2.0e-4,
        α_low = alpha_low, α_high = alpha_high, u_low, u_high)
    z0m, z0s = SF.momentum_and_scalar_roughness(spec, ustar, SFP0, nothing)
    u10 = ustar / SFP.von_karman_const(SFP0) * log(10 / spec.z0m_default)
    return (;
        z0m, z0s, u10,
        alpha = SF.charnock_parameter(u10, alpha_low, alpha_high, u_low, u_high),
        C_DN = SF.drag_coefficient(SFP0, 0.0, z0m, z_ref),
        C_HN = SF.heat_exchange_coefficient(SFP0, 0.0, z0m, z0s, z_ref),
    )
end
REFERENCES["atmos_coare_roughness"] = Reference(ref_coare_roughness; prepare = with_edges([
    (ustar = 0.02,), (ustar = 0.5,), (ustar = 0.7,), (ustar = 2.0,),
]))

# ----------------------------------------------------------------------------- microphysics
# CloudMicrophysics 1-moment scheme through its option-dispatched API, with
# Microphysics1MParams built from the overridden parameter set.

# conv_q_lcl_to_q_rai for Kessler1M (ClimaAtmos' default), KK2000Autoconversion and
# PrescribedNd; rain_autoconversion_timescale / _threshold for the blended τ, q_thr.
function ref_rain_autoconversion(::Any = nothing; q_lcl, N_d, w, rho, tau_acnv, q_thr, k_thr,
    tau_strat_scale, q_thr_strat_scale, w_0)
    td = ca_toml(;
        rain_autoconversion_timescale = tau_acnv,
        rain_autoconversion_timescale_stratiform_scale = tau_strat_scale,
        cloud_liquid_water_specific_humidity_autoconversion_threshold = q_thr,
        cloud_liquid_water_specific_humidity_autoconversion_threshold_stratiform_scale = q_thr_strat_scale,
        threshold_smooth_transition_steepness = k_thr,
        prescribed_cloud_droplet_number_concentration = N_d,
        rain_autoconversion_velocity_scale = w_0,
    )
    micro = (; q_tot = q_lcl, q_lcl, q_icl = 0.0, q_rai = 0.0, q_sno = 0.0)
    thermo = (; ρ = rho, T = 285.0, w)
    mp_kessler = CMP.Microphysics1MParams(td; rain_autoconversion = CMP.Kessler1M())
    mp_nd = CMP.Microphysics1MParams(td; rain_autoconversion = CMP.PrescribedNd())
    mp_kk = CMP.Microphysics1MParams(td; rain_autoconversion = CMP.KK2000Autoconversion())
    return (;
        S_kessler = CM1.conv_q_lcl_to_q_rai(CMP.Kessler1M(), mp_kessler, THP, micro, thermo),
        S_kk2000 = CM1.conv_q_lcl_to_q_rai(CMP.KK2000Autoconversion(), mp_kk, THP, micro, thermo),
        S_azimi = CM1.conv_q_lcl_to_q_rai(CMP.PrescribedNd(), mp_nd, THP, micro, thermo),
        tau_eff = CM1.rain_autoconversion_timescale(CMP.Kessler1M(), mp_kessler, w),
        q_thr_eff = CM1.rain_autoconversion_threshold(CMP.Kessler1M(), mp_kessler, w),
    )
end
REFERENCES["atmos_rain_autoconversion"] = Reference(ref_rain_autoconversion; prepare = with_edges([
    (q_lcl = 0.0,), (q_thr = 0.0,), (q_lcl = 1.2e-4, w = 2.0), (q_lcl = 1.3e-4, w = 2.0),
    (w = 0.05, tau_strat_scale = 5.0, q_thr_strat_scale = 0.3), (w = 2.0, w_0 = 0.01),
    (w = -0.5, tau_strat_scale = 0.2, q_thr_strat_scale = 4.0), (k_thr = 1.0,), (k_thr = 50.0, q_lcl = 3e-3),
]))

# accretion(CloudLiquidRainAccretion) (ClimaAtmos' default), accretion(KK2000Accretion),
# lambda_inverse.
function ref_rain_accretion(::Any = nothing; q_lcl, q_rai, rho, E_col, n0)
    td = ca_toml(; cloud_liquid_rain_collision_efficiency = E_col, rain_drop_size_distribution_coefficient_n0 = n0)
    mp = CMP.Microphysics1MParams(td)
    mp_kk = CMP.Microphysics1MParams(td; cloud_liquid_rain_accretion = CMP.KK2000Accretion())
    micro = (; q_tot = q_lcl + q_rai, q_lcl, q_icl = 0.0, q_rai, q_sno = 0.0)
    thermo = (; ρ = rho, T = 285.0, w = 0.0)
    return (;
        S_accr = CM1.accretion(CMP.CloudLiquidRainAccretion(), mp, THP, micro, thermo),
        S_kk2000 = CM1.accretion(CMP.KK2000Accretion(), mp_kk, THP, micro, thermo),
        D_mean = 2 * CM1.lambda_inverse(mp.precip.rain.pdf, mp.precip.rain.mass, q_rai, rho),
    )
end
REFERENCES["atmos_rain_accretion"] = Reference(ref_rain_accretion; prepare = with_edges([
    (q_lcl = 0.0,), (q_rai = 0.0,), (q_rai = 5e-3, q_lcl = 3e-3, rho = 0.3),
]))

# conv_q_rai_to_q_vap(RainEvaporation), supersaturation over liquid, G_func_liquid, with
# q_vap = RH · q_vap_saturation(T, ρ, Liquid()) as in the model.
function ref_rain_evaporation(::Any = nothing; RH, q_rai, T, rho, n0, a_vent, b_vent)
    td = ca_toml(; rain_drop_size_distribution_coefficient_n0 = n0, rain_ventilation_coefficient_a = a_vent,
        rain_ventilation_coefficient_b = b_vent)
    mp = CMP.Microphysics1MParams(td)
    q_vap = RH * TD.q_vap_saturation(THP, T, rho, TD.Liquid())
    micro = (; q_tot = q_vap + q_rai, q_lcl = 0.0, q_icl = 0.0, q_rai, q_sno = 0.0)
    thermo = (; ρ = rho, T, w = 0.0)
    return (;
        S_evap = CM1.conv_q_rai_to_q_vap(CMP.RainEvaporation(), mp, THP, micro, thermo),
        S = TD.supersaturation(THP, q_vap, rho, T, TD.Liquid()),
        G = CMC.G_func_liquid(mp.air_properties, THP, T, TD.saturation_vapor_pressure(THP, T, TD.Liquid())),
    )
end
# No RH = 1 edge point: there the reference's q_tot − q_rai round trip can leave S a
# rounding error below zero (rate ~1e-21 instead of 0), an artefact of the comparison.
REFERENCES["atmos_rain_evaporation"] = Reference(ref_rain_evaporation; prepare = with_edges([
    (RH = 0.0,), (q_rai = 0.0,), (T = 250.0, rho = 1.3), (T = 310.0, rho = 0.3),
]))

# terminal_velocity for Chen2022VelTypeRain (ClimaAtmos' default) and Blk1MVelTypeRain,
# at max(q_rai, 1e-8) as in ClimaAtmos' terminal_velocity_utils.jl.
function ref_rain_velocity(::Any = nothing; q_rai, rho, n0, v_max, C_drag)
    td = ca_toml(; rain_drop_size_distribution_coefficient_n0 = n0, Chen2022_rain_terminal_velocity_max = v_max,
        rain_drop_drag_coefficient = C_drag)
    mp = CMP.Microphysics1MParams(td)
    rain = mp.precip.rain
    q = max(q_rai, FT(1e-8))
    return (;
        v_chen = CM1.terminal_velocity(rain, CMP.Chen2022VelType(td).rain, rho, q),
        v_blk = CM1.terminal_velocity(rain, mp.terminal_velocity.rain, rho, q),
        D_mean = 2 * CM1.lambda_inverse(rain.pdf, rain.mass, q, rho),
    )
end
REFERENCES["atmos_rain_velocity"] = Reference(ref_rain_velocity; prepare = with_edges([
    (q_rai = 1e-6,), (q_rai = 5e-3, rho = 0.3, v_max = 5.0), (q_rai = 5e-3, rho = 1.3, v_max = 20.0),
]))

# 0-moment: remove_precipitation in its supersaturation-threshold form (ClimaAtmos, with
# q_vap_saturation(T, ρ) over the liquid–ice ramp) and its condensate-threshold form.
# q_c_thr = S_0 q_sat is derived and not compared.
function ref_0m_precipitation(::Any = nothing; q_c, T, rho, tau_precip, S_0, qc_0)
    p0m = CMP.Parameters0M(ca_toml(; precipitation_timescale = tau_precip,
        supersaturation_precipitation_threshold = S_0, specific_humidity_precipitation_threshold = qc_0))
    q_sat = TD.q_vap_saturation(THP, T, rho)
    return (;
        dqdt_S0 = CM0.remove_precipitation(p0m, q_c, 0.0, q_sat),
        dqdt_qc0 = CM0.remove_precipitation(p0m, q_c, 0.0),
        q_sat,
    )
end
REFERENCES["atmos_0m_precipitation"] = Reference(ref_0m_precipitation; prepare = with_edges([
    (q_c = 0.0,), (T = 233.0,), (T = 273.15,), (T = 250.0, S_0 = 0.2), (qc_0 = 0.0, S_0 = 0.0),
]))

# 0-moment evaporation: evaporate_precipitation against saturation over liquid, and
# ClimaAtmos' wet_bulb_vapor_deficit (as in precipitation_evaporation_step).
function ref_0m_evaporation(::Any = nothing; F, RH, T, rho, p_over_ps, k_E, RH_c, a_p, alpha_2, alpha_3)
    ev = CMP.Evaporation0M(ca_toml(; precipitation_evaporation_coefficient = k_E,
        precipitation_evaporation_rh_crit = RH_c, precipitation_evaporation_area_fraction = a_p,
        precipitation_evaporation_flux_scale = alpha_2, precipitation_evaporation_exponent = alpha_3))
    q_sat = TD.q_vap_saturation(THP, T, rho, TD.Liquid())
    q_vap = RH * q_sat
    return (;
        E_rain = CM0.evaporate_precipitation(ev, q_vap, q_sat, p_over_ps, F),
        deficit = max(0.0, ev.RH_c * q_sat - q_vap),
        dq_wb = CA.wet_bulb_vapor_deficit(THP, RH_c, q_sat, q_vap, TD.latent_heat_vapor(THP, T), T),
    )
end
REFERENCES["atmos_0m_evaporation"] = Reference(ref_0m_evaporation; prepare = with_edges([
    (F = 0.0,), (RH = 1.0,), (RH = 0.0, RH_c = 1.0, F = 1e-3), (RH = 0.0, RH_c = 1.0, T = 310.0),
]))

# ----------------------------------------------------------------------------- turbulence
# ClimaAtmos EDMF closure: turbulent_prandtl_number, mixing_length_lopez_gomez_2020 with
# SmoothMinimumBlending, eddy_viscosity, eddy_diffusivity, gradient_richardson_number;
# strain = |∂u/∂z|²/2 (vertical_shear_norm_sqr), z_sfc = 0, L = 1/inv_L.
function ref_edmf_mixing_length(::Any = nothing; tke, N2, shear, z, ustar, sfc_tke, inv_L, Delta_f, c_m, c_b)
    tc = CA.TurbulenceConvectionParameters(ca_toml(;
        mixing_length_eddy_viscosity_coefficient = c_m, mixing_length_static_stab_coeff = c_b))
    strain = shear^2 / 2
    Pr = CA.turbulent_prandtl_number(tc, N2, strain)
    ml = CA.mixing_length_lopez_gomez_2020(tc, SFP0, CAP.von_karman_const(PARAMS), ustar, z, 0.0, Delta_f,
        sfc_tke, N2, tke, 1 / inv_L, strain, Pr, CA.SmoothMinimumBlending())
    K_u = CA.eddy_viscosity(tc, tke, ml.master)
    return (;
        l_mix = ml.master, l_W = ml.wall, l_TKE = ml.tke, l_N = ml.buoy,
        K_u, K_h = CA.eddy_diffusivity(K_u, Pr), Pr_t = Pr,
        Ri = CA.gradient_richardson_number(tc, N2, strain),
    )
end
REFERENCES["atmos_edmf_mixing_length"] = Reference(ref_edmf_mixing_length; prepare = with_edges([
    (tke = 0.0,), (N2 = 0.0,), (N2 = -1e-4,), (shear = 0.0,), (shear = 0.0, N2 = 0.0), (inv_L = 0.0,),
    (inv_L = -0.05, z = 1.0), (inv_L = 0.05, z = 3000.0), (Delta_f = 10.0,),
    (tke = 5.0, N2 = 4e-4, shear = 0.05), (sfc_tke = 0.01, ustar = 1.0),
]))

# ClimaAtmos turbulent_prandtl_number / gradient_richardson_number and the grid-mean
# smagorinsky_lilly_length as combined in compute_gm_mixing_length. Ri_f = Ri/Pr_t is
# derived and not compared.
function ref_prandtl_smagorinsky(::Any = nothing; shear, N2, dz, c_smag, Pr_0, omega_pr, Pr_max)
    tc = CA.TurbulenceConvectionParameters(ca_toml(; mixing_length_Prandtl_number_0 = Pr_0,
        mixing_length_Prandtl_number_scale = omega_pr, mixing_length_Prandtl_maximum = Pr_max))
    strain = shear^2 / 2
    Pr = CA.turbulent_prandtl_number(tc, N2, strain)
    return (;
        Pr_t = Pr,
        Ri = CA.gradient_richardson_number(tc, N2, strain),
        l_SL = CA.smagorinsky_lilly_length(c_smag, sqrt(max(N2, 0)), dz, Pr, strain),
    )
end
REFERENCES["atmos_prandtl_smagorinsky"] = Reference(ref_prandtl_smagorinsky; prepare = with_edges([
    (N2 = 0.0,), (N2 = -2e-4, shear = 1e-4), (N2 = 2e-4, shear = 1e-4), (N2 = 1e-6, shear = 0.05, Pr_max = 1.0),
]))

# ----------------------------------------------------------------------------- run
const MODELS = Dict(m.key => m for m in PV.ATMOS_MODELS)
default_of(model, input) = getproperty(PV.defaults(MODELS[model]), input)

# Model defaults (inputs) and constants hard-coded inside the model functions, against
# the parameters ClimaAtmos runs with. (The reference comparison also catches most of
# these, but a failure here names the parameter.)
@testset "ParamViz atmos defaults vs ClimaAtmos parameters" begin
    mp1 = CMP.Microphysics1MParams(CA_TOML)
    kessler = CMP.process_params(mp1, CMP.Kessler1M())
    p0m = CMP.Parameters0M(CA_TOML)
    checks = [
        # model defaults
        ("held_suarez delta_T_y_diff", default_of("atmos_held_suarez", :delta_T_y_diff), CAP.ΔT_y_dry(PARAMS)),
        ("held_suarez T_equator", default_of("atmos_held_suarez", :T_equator), CAP.T_equator_dry(PARAMS)),
        ("held_suarez delta_theta_z_diff", default_of("atmos_held_suarez", :delta_theta_z_diff), CAP.Δθ_z(PARAMS)),
        ("held_suarez T_min", default_of("atmos_held_suarez", :T_min), CAP.T_min_hs(PARAMS)),
        ("held_suarez sigma_b", default_of("atmos_held_suarez", :sigma_b), CAP.σ_b(PARAMS)),
        ("bulk_fluxes C_H", default_of("atmos_bulk_fluxes", :C_H), CAP.C_H(PARAMS)),
        ("rain_autoconversion tau_acnv", default_of("atmos_rain_autoconversion", :tau_acnv), kessler.τ_fast),
        ("rain_autoconversion tau_strat_scale", default_of("atmos_rain_autoconversion", :tau_strat_scale),
            kessler.τ_slow / kessler.τ_fast),
        ("rain_autoconversion q_thr", default_of("atmos_rain_autoconversion", :q_thr), kessler.q_threshold_fast),
        ("rain_autoconversion q_thr_strat_scale", default_of("atmos_rain_autoconversion", :q_thr_strat_scale),
            kessler.q_threshold_slow / kessler.q_threshold_fast),
        ("rain_autoconversion w_0", default_of("atmos_rain_autoconversion", :w_0), kessler.w_0),
        ("rain_autoconversion k_thr", default_of("atmos_rain_autoconversion", :k_thr), kessler.k),
        ("0m_precipitation tau_precip", default_of("atmos_0m_precipitation", :tau_precip), p0m.τ_precip),
        ("0m_precipitation S_0", default_of("atmos_0m_precipitation", :S_0), p0m.S_0),
        ("0m_precipitation qc_0", default_of("atmos_0m_precipitation", :qc_0), p0m.qc_0),
        ("smagorinsky_les c_smag", default_of("atmos_smagorinsky_les", :c_smag), CAP.c_smag(PARAMS)),
        ("smagorinsky_les Pr_t", default_of("atmos_smagorinsky_les", :Pr_t), CAP.Prandtl_number_0(TCP)),
        ("edmf c_m", default_of("atmos_edmf_mixing_length", :c_m), CAP.tke_ed_coeff(TCP)),
        ("edmf c_b", default_of("atmos_edmf_mixing_length", :c_b), CAP.static_stab_coeff(TCP)),
        ("prandtl Pr_0", default_of("atmos_prandtl_smagorinsky", :Pr_0), CAP.Prandtl_number_0(TCP)),
        ("prandtl omega_pr", default_of("atmos_prandtl_smagorinsky", :omega_pr), CAP.Prandtl_number_scale(TCP)),
        ("prandtl Pr_max", default_of("atmos_prandtl_smagorinsky", :Pr_max), CAP.Pr_max(TCP)),
        # constants hard-coded in atmos_edmf_mixing_length
        ("edmf constant Ri_crit", 0.25, CAP.Ri_crit(TCP)),
        ("edmf constant mixing_length_tke_coeff", 1.05, CAP.mixing_length_tke_coeff(TCP)),
        ("edmf constant mixing_length_tke_l_inf", 200.0, CAP.mixing_length_tke_l_inf(TCP)),
        ("edmf constant mixing_length_tke_tau_max", 600.0, CAP.mixing_length_tke_tau_max(TCP)),
        ("edmf constant smin_ub", 0.1, CAP.smin_ub(TCP)),
        ("edmf constant smin_rm", 1.5, CAP.smin_rm(TCP)),
        ("edmf constant von_karman_const", 0.4, CAP.von_karman_const(PARAMS)),
        ("edmf constant Pr_max", 100.0, CAP.Pr_max(TCP)),
    ]
    for (name, mine, ref) in checks
        ok = isapprox(mine, ref; rtol = 1e-12)
        ok || @printf("default/constant mismatch: %-40s model = %g, ClimaAtmos = %g\n", name, mine, ref)
        @test ok
    end
end

run_reference_checks(PV.ATMOS_MODELS, REFERENCES)
