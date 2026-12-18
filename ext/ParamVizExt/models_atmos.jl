# =============================================================================
# ParamViz — ATMOSPHERE parameterisations (ClimaAtmos.jl and its dependencies)
# =============================================================================
#
# Self-contained, pure-Julia transcriptions of pointwise formulas used by
# ClimaAtmos.jl (v0.43.x) and the packages it calls:
#   Thermodynamics.jl v1.4.0, CloudMicrophysics.jl v0.51.1, SurfaceFluxes.jl v1.7.0,
#   Insolation.jl v1.2.1 (the versions pinned by ClimaAtmos' .buildkite/Manifest-v1.13.toml),
# with default parameter values from ClimaParams.jl v1.3.14 (src/parameters.toml), except
# where ClimaAtmos' own toml/default_parameters.toml overrides them (rain autoconversion
# τ, q_thr, stratiform scales and w_0; 0-moment τ_precip; mixing_length_Prandtl_maximum):
# there the ClimaAtmos value is used, so defaults are what a ClimaAtmos run uses.
# Each hard-coded constant carries its ClimaParams name.
#
# See `schema.jl` for `ParamModel`, `inp`, `out`. No runtime dependency on any CliMA package, SpecialFunctions or
# LogExpFunctions: the few special functions needed (Γ, log1pexp, log1mexp) are
# implemented below.
#
# Conventions: all inputs/outputs in SI; absolute temperatures in K (display °C where
# natural), temperature differences in K with keys ending in `_diff`; angles that
# ClimaAtmos takes in degrees (latitude) are stored in degrees (unit u"°").

using Unitful: NoUnits

# -----------------------------------------------------------------------------
# Shared constants (ClimaParams v1.3.14 names in comments)
# -----------------------------------------------------------------------------
const _ATM_T_0 = 273.16          # thermodynamics_temperature_reference [K]
const _ATM_T_TRIPLE = 273.16     # temperature_triple_point [K]
const _ATM_T_FREEZE = 273.15     # temperature_water_freeze [K]
const _ATM_T_ICENUC = 233.0      # temperature_homogenous_nucleation [K]
const _ATM_POW_ICENUC = 1.0      # pow_icenuc [-]
const _ATM_P_TRIPLE = 611.657    # pressure_triple_point [Pa]
const _ATM_MSLP = 101325.0       # mean_sea_level_pressure [Pa]
const _ATM_P_REF_THETA = 1.0e5   # potential_temperature_reference_pressure [Pa]
const _ATM_R_D = 287.0           # gas_constant_dry_air [J/kg/K]
const _ATM_R_V = 461.5           # gas_constant_vapor [J/kg/K]
const _ATM_CP_D = 1004.5         # isobaric_specific_heat_dry_air [J/kg/K]
const _ATM_CP_V = 1859.0         # isobaric_specific_heat_vapor [J/kg/K]
const _ATM_CP_L = 4181.0         # isobaric_specific_heat_liquid [J/kg/K]
const _ATM_CP_I = 2070.0         # isobaric_specific_heat_ice [J/kg/K]
const _ATM_LH_V0 = 2.5008e6      # latent_heat_vaporization_at_reference [J/kg]
const _ATM_LH_S0 = 2.8344e6      # latent_heat_sublimation_at_reference [J/kg]
const _ATM_GRAV = 9.81           # gravitational_acceleration [m/s²]
const _ATM_Q_MIN = 1.0e-10       # specific_humidity_minimum [kg/kg]
const _ATM_DAY = 86400.0         # day [s]
const _ATM_EPS_TD = sqrt(floatmin(Float64))  # Thermodynamics.ϵ_numerics(Float64)

# -----------------------------------------------------------------------------
# Shared helpers
# -----------------------------------------------------------------------------

# Thermodynamics.jl src/air_saturation_functions.jl `saturation_vapor_pressure_calc`:
# Rankine–Kirchhoff integration of Clausius–Clapeyron (constant cp, T-linear latent heat).
@inline function _atm_esat_calc(T, LH_0, Δcp)
    T_pos = max(T, _ATM_EPS_TD)
    e = _ATM_P_TRIPLE * exp(
        (Δcp / _ATM_R_V) * log(T_pos / _ATM_T_TRIPLE) +
        (LH_0 - Δcp * _ATM_T_0) / _ATM_R_V * (1 / _ATM_T_TRIPLE - 1 / T_pos),
    )
    return T <= 0 ? 0.0 : e
end
# saturation_vapor_pressure(param_set, T, Liquid()) / (…, Ice())
@inline _atm_esat_liq(T) = _atm_esat_calc(T, _ATM_LH_V0, _ATM_CP_V - _ATM_CP_L)
@inline _atm_esat_ice(T) = _atm_esat_calc(T, _ATM_LH_S0, _ATM_CP_V - _ATM_CP_I)
# saturation_vapor_pressure_mixture(param_set, T, λ): weighted latent heats
@inline function _atm_esat_mix(T, λ)
    LH_0 = λ * _ATM_LH_V0 + (1 - λ) * _ATM_LH_S0
    Δcp = λ * (_ATM_CP_V - _ATM_CP_L) + (1 - λ) * (_ATM_CP_V - _ATM_CP_I)
    return _atm_esat_calc(T, LH_0, Δcp)
end
# liquid_fraction_ramp(param_set, T) (Kaul et al. 2015 power law between T_icenuc and T_freeze)
@inline function _atm_lambda_ramp(T, T_icenuc = _ATM_T_ICENUC, n = _ATM_POW_ICENUC)
    x = clamp((T - T_icenuc) / (_ATM_T_FREEZE - T_icenuc), 0.0, 1.0)
    λᵖ = x^n
    return T > _ATM_T_FREEZE ? 1.0 : (T > T_icenuc ? λᵖ : 0.0)
end
# liquid_fraction(param_set, T, 0, 0): no condensate -> 0.2 K linear ramp below T_freeze
@inline _atm_lambda_sharp(T) =
    clamp((T - (_ATM_T_FREEZE - 0.2)) / 0.2, 0.0, 1.0)
# latent_heat_vapor / latent_heat_sublim (Kirchhoff)
@inline _atm_Lv(T) = _ATM_LH_V0 + (_ATM_CP_V - _ATM_CP_L) * (T - _ATM_T_0)
@inline _atm_Ls(T) = _ATM_LH_S0 + (_ATM_CP_V - _ATM_CP_I) * (T - _ATM_T_0)
# gas_constant_air / cp_m (q_liq = q_ice = 0 unless given)
@inline _atm_Rm(q_tot, q_liq = 0.0, q_ice = 0.0) =
    _ATM_R_D * (1 - q_tot) + _ATM_R_V * (q_tot - q_liq - q_ice)
@inline _atm_cpm(q_tot, q_liq = 0.0, q_ice = 0.0) =
    _ATM_CP_D + (_ATM_CP_V - _ATM_CP_D) * q_tot + (_ATM_CP_L - _ATM_CP_V) * q_liq +
    (_ATM_CP_I - _ATM_CP_V) * q_ice
# q_vap_from_RH(param_set, p, T, RH, Liquid()) (Thermodynamics src/air_humidities.jl)
@inline function _atm_qvap_from_RH_liq(p, T, RH)
    p_vap = RH * _atm_esat_liq(T)
    Rv_over_Rd = _ATM_R_V / _ATM_R_D
    return p_vap / Rv_over_Rd / (p - (1 - 1 / Rv_over_Rd) * p_vap)
end

# Γ(x) for x > 0.5 (Lanczos, g = 7, n = 9; relative error ~1e-15). Stand-in for
# SpecialFunctions.gamma, which CloudMicrophysics uses.
const _ATM_LANCZOS = (
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
)
@inline function _atm_gamma(x)
    x -= 1
    a = _ATM_LANCZOS[1]
    for i in 1:8
        a += _ATM_LANCZOS[i + 1] / (x + i)
    end
    t = x + 7.5
    return sqrt(2π) * t^(x + 0.5) * exp(-t) * a
end
# LogExpFunctions.log1pexp / log1mexp stand-ins
@inline _atm_log1pexp(x) = x <= 18 ? log1p(exp(x)) : x + log1p(exp(-x))
@inline _atm_log1mexp(x) = x < -log(2.0) ? log1p(-exp(x)) : log(-expm1(x))

# =============================================================================
# 1. Moist thermodynamics (Thermodynamics.jl)
# =============================================================================
# Mirrors Thermodynamics.jl v1.4.0:
#   air_density, saturation_vapor_pressure(T, Liquid()), saturation_vapor_pressure(T)
#   (liquid_fraction_ramp), q_vap_saturation(T, ρ), relative_humidity(T, p, q_tot)
#   (0.2 K ramp, clipped to [0, 1]), potential_temperature_given_pressure,
#   virtual_temperature, latent_heat_vapor. All water is vapour (q_liq = q_ice = 0).
function atmos_moist_thermo(; T, p, q_tot)
    q = clamp(q_tot, 0.0, 0.999)
    R_m = _atm_Rm(q)
    cp_m = _atm_cpm(q)
    ρ = p / (R_m * T)                                   # air_density
    e_liq = _atm_esat_liq(T)                            # saturation_vapor_pressure(T, Liquid())
    e_sat = _atm_esat_mix(T, _atm_lambda_ramp(T))       # saturation_vapor_pressure(T)
    q_sat = e_sat / (ρ * _ATM_R_V * T)                  # q_vap_saturation(T, ρ)
    # relative_humidity(T, p, q_tot): partial_pressure_vapor / e_sat(T, q_liq=0, q_ice=0)
    Rv_over_Rd = _ATM_R_V / _ATM_R_D
    p_vap = p * q * Rv_over_Rd / (1 - q + q * Rv_over_Rd)
    e_rh = _atm_esat_mix(T, _atm_lambda_sharp(T))
    RH = max(0.0, min(1.0, p_vap / (e_rh + _ATM_EPS_TD)))
    θ = T / (p / _ATM_P_REF_THETA)^(R_m / cp_m)         # potential_temperature_given_pressure
    T_v = T * R_m / _ATM_R_D                            # virtual_temperature
    L_v = _atm_Lv(T)                                    # latent_heat_vapor
    return (; e_sat_liq = e_liq, e_sat, q_sat, RH, theta = θ, T_v, rho = ρ, L_v)
end

# =============================================================================
# 2. Mixed-phase partitioning and saturation (Thermodynamics.jl)
# =============================================================================
# Mirrors Thermodynamics.jl v1.4.0 `liquid_fraction_ramp` (Kaul et al. 2015 power law),
# `latent_heat_mixed`, `saturation_vapor_pressure_mixture`,
# `q_vap_saturation_from_pressure(q_tot = 0, p, T)` and the ratio
# saturation_vapor_pressure(T, Liquid()) / saturation_vapor_pressure(T, Ice()).
function atmos_liquid_fraction(; T, p, T_icenuc, pow_icenuc)
    λ = _atm_lambda_ramp(T, T_icenuc, pow_icenuc)
    L_mix = λ * _atm_Lv(T) + (1 - λ) * _atm_Ls(T)       # latent_heat_mixed
    e_mix = _atm_esat_mix(T, λ)
    # q_vap_saturation_from_pressure_calc with q_tot = 0 (capped at 1 if p - e < ϵ)
    q_sat = p - e_mix >= _ATM_EPS_TD ? _ATM_R_D / _ATM_R_V * e_mix / (p - e_mix) : 1.0
    S_ice = _atm_esat_liq(T) / _atm_esat_ice(T)
    return (; lambda = λ, L_mix, e_sat = e_mix, q_sat, S_ice)
end

# =============================================================================
# 3. Held–Suarez (1994) thermal relaxation and boundary-layer drag
# =============================================================================
# Mirrors ClimaAtmos src/parameterized_tendencies/radiation/held_suarez.jl
# (`compute_ΔρT`, `compute_σ`, `height_factor`, `held_suarez_forcing_tendency_uₕ`),
# at a sea-level surface (z_surface = 0 => σ = p / MSLP). Rates: k_a = 1/(40 d),
# k_s = 1/(4 d), k_f = 1/d (hard-coded in ClimaAtmos). The temperature tendency is
# dT/dt = -k_T (T - T_eq) (the ρe_tot tendency divided by ρ cp_d).
function atmos_held_suarez(;
    lat, p, T, delta_T_y_diff, delta_theta_z_diff, T_equator, T_min, sigma_b,
)
    κ_d = _ATM_R_D / _ATM_CP_D                          # kappa_d = R_d / cp_d
    k_a = 1 / (40 * _ATM_DAY)
    k_s = 1 / (4 * _ATM_DAY)
    k_f = 1 / _ATM_DAY
    σ = p / _ATM_MSLP                                   # compute_σ with z_surface = 0
    hf = max(0.0, (σ - sigma_b) / (1 - sigma_b))        # height_factor
    φ = deg2rad(lat)
    k_T = k_a + (k_s - k_a) * hf * cos(φ)^4
    k_v = k_f * hf
    pr = p / _ATM_P_REF_THETA
    T_eq = max(
        T_min,
        (T_equator - delta_T_y_diff * sin(φ)^2 - delta_theta_z_diff * log(pr) * cos(φ)^2) *
        pr^κ_d,
    )
    θ_eq = T_eq / pr^κ_d
    dTdt = -k_T * (T - T_eq)
    return (; T_eq, theta_eq = θ_eq, k_T, k_v, dTdt, sigma = σ)
end

# =============================================================================
# 4. Daily-mean top-of-atmosphere insolation (Insolation.jl)
# =============================================================================
# Mirrors Insolation.jl v1.2.1 `daily_insolation` -> `daily_distance_zenith_angle`
# (`years_since_epoch`, `mean_anomaly`, `true_anomaly` O(e³) series, `solar_longitude`,
# `planet_star_distance`) and `insolation(θ, d)`, with the orbital parameters (ϖ, γ, e)
# as inputs. `t` is the time since 1 January 00:00 UTC of year 2000. Also returns
# ClimaAtmos' default `IdealizedInsolation` (O'Gorman & Schneider 2008 annual mean,
# src/callbacks/callbacks.jl): F = 680 · 0.5 (1 + Δs/4 (1 − 3 sin²φ)), Δs = 1.2.
function atmos_insolation(; lat, t, obliquity, eccentricity, lon_perihelion, S0)
    year_anom = 31558433.5      # anomalistic_year_length [s]
    M0 = 6.2400213902           # mean_anomaly_at_epoch [rad]
    # epoch_time = 2000-01-01T11:58:55.816 = 0.49925712963 d after 2000-01-01T00:00
    epoch_offset_days = 0.49925712962963
    e = eccentricity
    Δt_years = (t / _ATM_DAY - epoch_offset_days) / (year_anom / _ATM_DAY)
    MA = mod(2π * Δt_years + M0, 2π)                                   # mean_anomaly
    TA = mod(
        MA + (2e - e^3 / 4) * sin(MA) + 5 / 4 * e^2 * sin(2MA) + 13 / 12 * e^3 * sin(3MA),
        2π,
    )                                                                  # true_anomaly
    SL = mod(TA + lon_perihelion, 2π)                                  # solar_longitude
    δ = asin(sin(obliquity) * sin(SL))                                 # declination
    d = (1 - e^2) / (1 + e * cos(TA))                                  # planet_star_distance
    ϕ = deg2rad(lat)
    ηd = acos(clamp(-tan(ϕ) * tan(δ), -1.0, 1.0))                      # sunrise hour angle
    cosθ = clamp((ηd * sin(ϕ) * sin(δ) + cos(ϕ) * cos(δ) * sin(ηd)) / π, -1.0, 1.0)
    θ = acos(cosθ)
    S = S0 / d^2                                                       # solar_flux
    μ = max(0.0, cos(θ))
    F = S * μ
    Δs = 1.2                    # ClimaAtmos IdealizedInsolation (hard-coded)
    F_ideal = 680 * 0.5 * (1 + Δs / 4 * (1 - 3 * sin(ϕ)^2))
    return (; F, mu = μ, S, delta = δ, F_ideal)
end

# =============================================================================
# 5. Monin–Obukhov transfer coefficients (SurfaceFluxes.jl, Gryanik functions)
# =============================================================================
# Universal functions of SurfaceFluxes.jl v1.7.0 src/UniversalFunctions.jl for
# `GryanikParams` (ClimaAtmos src/parameters/create_parameters.jl builds
# `SurfaceFluxesParameters(toml_dict, UF.GryanikParams)`): Gryanik et al. (2020) for
# ζ > 0, Businger/Nishizawa–Kitamura fallback for ζ ≤ 0 with the Businger coefficients
# b_m_unstable = 15, b_h_unstable = 9 (coefficient_b_m_businger, coefficient_b_h_businger).
@inline function _atm_phi_m(ζ, a_m, b_m)
    return ζ > 0 ? 1 + a_m * ζ / cbrt((1 + b_m * ζ)^2) : 1 / sqrt(sqrt(1 - 15 * ζ))
end
@inline function _atm_phi_h(ζ, Pr_0, a_h, b_h)
    return ζ >= 0 ? Pr_0 * (1 + a_h * ζ / (1 + b_h * ζ)) : Pr_0 / sqrt(1 - 9 * ζ)
end
@inline function _atm_psi_m(ζ, a_m, b_m)
    ζ > 0 && return -3 * (a_m / b_m) * (cbrt(1 + b_m * ζ) - 1)
    x = sqrt(sqrt(1 - 15 * ζ))
    return log((1 + x)^2 * (1 + x^2) / 8) - 2 * atan(x) + π / 2
end
@inline function _atm_psi_h(ζ, Pr_0, a_h, b_h)
    ζ > 0 && return -Pr_0 * (a_h / b_h) * log1p(b_h * ζ)
    return Pr_0 * 2 * log((1 + sqrt(1 - 9 * ζ)) / 2)
end

# Mirrors SurfaceFluxes.jl v1.7.0 src/exchange_coefficients.jl `drag_coefficient`,
# `heat_exchange_coefficient` (no roughness sublayer, PointValueScheme as in ClimaAtmos)
# with `UniversalFunctions.dimensionless_profile`:
#   F_m = ln(Δz/z0m) − ψ_m(ζ) + ψ_m(ζ z0m/Δz),  F_h = Pr₀ ln(Δz/z0h) − ψ_h(ζ) + ψ_h(ζ z0h/Δz),
#   C_D = (κ/F_m)²,  C_H = κ²/(F_m F_h).
function atmos_mo_transfer(; zeta, z0m, dz, z0h, kappa, Pr_0, a_m, b_m, a_h, b_h)
    ζ = zeta
    F_m = log(dz / z0m) - _atm_psi_m(ζ, a_m, b_m) + _atm_psi_m(z0m * ζ / dz, a_m, b_m)
    F_h = Pr_0 * log(dz / z0h) - _atm_psi_h(ζ, Pr_0, a_h, b_h) +
          _atm_psi_h(z0h * ζ / dz, Pr_0, a_h, b_h)
    C_D = (kappa / F_m)^2
    C_H = kappa^2 / (F_m * F_h)
    return (;
        C_D, C_H,
        phi_m = _atm_phi_m(ζ, a_m, b_m), phi_h = _atm_phi_h(ζ, Pr_0, a_h, b_h),
        psi_m = _atm_psi_m(ζ, a_m, b_m), psi_h = _atm_psi_h(ζ, Pr_0, a_h, b_h),
    )
end

# =============================================================================
# 6. Bulk aerodynamic surface fluxes (ClimaAtmos default: prescribed C_D = C_H)
# =============================================================================
# SurfaceFluxes.jl v1.7.0 src/utilities.jl `surface_density`: hydrostatic extrapolation
# of the first-level density to the surface with the mean virtual temperature.
@inline function _atm_surface_density(T_int, ρ_int, T_sfc, Δz, q_tot_int, q_vap_sfc)
    R_m_int = _atm_Rm(q_tot_int)
    R_m_sfc = _atm_Rm(q_vap_sfc)
    R_m_T_avg = (R_m_int * T_int + R_m_sfc * T_sfc) / 2
    return ρ_int * (R_m_int * T_int) / (R_m_sfc * T_sfc) * exp(_ATM_GRAV * Δz / R_m_T_avg)
end

# Mirrors ClimaAtmos src/surface_conditions/surface_conditions.jl
# `surface_state_to_conditions` with the default `DefaultExchangeCoefficients`
# (Cd = Ch = C_H, constant gustiness, saturated surface air over liquid water,
# sea-level surface Φ_sfc = 0) and SurfaceFluxes.jl v1.7.0 src/SurfaceFluxes.jl
# `compute_fluxes_given_coefficients` / `compute_flux_components`, src/bulk_fluxes.jl
# (`evaporation`, `latent_heat_flux`, `sensible_heat_flux` in dry-static-energy form,
# `buoyancy_flux`, `momentum_fluxes`), src/physical_scales.jl (`obukhov_length`).
# The first-level air has relative humidity RH_air over liquid and no condensate.
function atmos_bulk_fluxes(; U, Ts_Ta_diff, T_air, RH_air, p_air, dz, C_H, gustiness)
    κ = 0.4                                         # von_karman_constant
    q_vap_int = _atm_qvap_from_RH_liq(p_air, T_air, RH_air)
    q_tot_int = q_vap_int
    ρ_int = p_air / (_atm_Rm(q_tot_int) * T_air)    # air_density
    T_sfc = T_air + Ts_Ta_diff
    # ClimaAtmos: ρ_sfc from SF.surface_density (q_vap_sfc = q_vap_int), then q_vap_sfc
    # = q_vap_saturation(T_sfc, ρ_sfc, Liquid()); SurfaceFluxes then recomputes ρ_sfc.
    ρ_sfc_0 = _atm_surface_density(T_air, ρ_int, T_sfc, dz, q_tot_int, q_vap_int)
    q_vap_sfc = _atm_esat_liq(T_sfc) / (ρ_sfc_0 * _ATM_R_V * T_sfc)
    ρ_sfc = _atm_surface_density(T_air, ρ_int, T_sfc, dz, q_tot_int, q_vap_sfc)
    ΔU = max(abs(U), gustiness)                     # windspeed = max(|Δu|, gustiness)
    g_h = C_H * ΔU                                  # heat conductance
    E = -ρ_sfc * g_h * (q_vap_int - q_vap_sfc)      # evaporation
    lhf = _ATM_LH_V0 * E                            # latent_heat_flux (uses LH_v0)
    DSE_int = _ATM_CP_D * (T_air - _ATM_T_0) + _ATM_GRAV * dz   # dry_static_energy
    DSE_sfc = _ATM_CP_D * (T_sfc - _ATM_T_0)
    VSE_sfc = _ATM_CP_V * (T_sfc - _ATM_T_0)                    # vapor_static_energy
    shf = -ρ_sfc * g_h * (DSE_int - DSE_sfc) + VSE_sfc * E
    # buoyancy_flux(param_set, shf, lhf, T_sfc, ρ, q_vap_sfc): SurfaceFluxes evaluates it
    # with its own ρ_sfc (-> L_MO); ClimaAtmos' reported buoyancy flux
    # (`atmos_surface_conditions`) uses its ρ_sfc_0.
    b_kin = shf / (_atm_cpm(q_vap_sfc) * T_sfc) + (_ATM_R_V / _ATM_R_D - 1) * lhf / _ATM_LH_V0
    B_sf = _ATM_GRAV / ρ_sfc * b_kin
    B = _ATM_GRAV / ρ_sfc_0 * b_kin
    ustar = sqrt(C_H) * max(ΔU, eps())
    tau = ρ_sfc * C_H * abs(U) * ΔU                 # |ρτ| (momentum_fluxes)
    B_nz = abs(B_sf) < eps() ? copysign(eps(), B_sf) : B_sf   # non_zero
    L_MO = ustar > 0 ? -ustar^3 / (κ * B_nz) : 0.0
    return (; shf, lhf, evap = E, tau, ustar, buoy_flux = B, L_MO, q_vap_sfc)
end

# =============================================================================
# 7. Ocean roughness: Charnock / COARE 3.0 (SurfaceFluxes.jl)
# =============================================================================
# Mirrors SurfaceFluxes.jl v1.7.0 src/roughness_lengths.jl `momentum_roughness`,
# `momentum_and_scalar_roughness`, `charnock_parameter` for `COARE3RoughnessParams`
# (Fairall et al. 2003): z0m = 0.11 ν/u★ + α u★²/g with α interpolated in the neutral
# 10-m wind u10 = (u★/κ) ln(10/z0_proxy); z0s = min(1.1e-4, 5.5e-5 Re★^-0.6).
# Neutral transfer coefficients at z_ref from `drag_coefficient` /
# `heat_exchange_coefficient` at ζ = 0 (Pr₀ = 0.98, prandtl_number_0_gryanik).
function atmos_coare_roughness(; ustar, z_ref, alpha_low, alpha_high, u_low, u_high, nu_air)
    κ = 0.4                     # von_karman_constant
    z0_proxy = 2.0e-4           # default_momentum_roughness_length [m] (COARE3 z0m_default)
    Pr_0 = 0.98                 # prandtl_number_0_gryanik
    u10 = (ustar / κ) * log(10 / z0_proxy)
    α = if u10 <= u_low
        alpha_low
    elseif u10 >= u_high
        alpha_high
    else
        alpha_low + (alpha_high - alpha_low) * (u10 - u_low) / (u_high - u_low)
    end
    u★ = max(ustar, eps())
    z0m = 0.11 * nu_air / u★ + α * u★^2 / _ATM_GRAV
    Re_star = z0m * u★ / nu_air
    z0s = min(1.1e-4, 5.5e-5 * Re_star^(-0.6))
    F_m = log(z_ref / z0m)
    F_h = Pr_0 * log(z_ref / z0s)
    return (; z0m, z0s, alpha = α, u10, C_DN = (κ / F_m)^2, C_HN = κ^2 / (F_m * F_h))
end

# =============================================================================
# Cloud microphysics (CloudMicrophysics.jl v0.51.1), shared rain constants
# =============================================================================
const _ATM_EPS_CM = cbrt(floatmin(Float64))   # CloudMicrophysics.Utilities.ϵ_numerics(Float64)
# Rain (Marshall–Palmer exponential PSD), CMP.Rain / CMP.Blk1MVelTypeRain / CMP.AirProperties
const _ATM_RAIN_N0 = 1.6e7          # rain_drop_size_distribution_coefficient_n0 [1/m⁴]
const _ATM_RAIN_R0 = 1.0e-3         # rain_drop_length_scale [m] (also snow_flake_length_scale for v0)
const _ATM_RHO_W = 1000.0           # density_liquid_water [kg/m³]
const _ATM_RAIN_ME = 3.0            # rain_mass_size_relation_coefficient_me (Δm = 0, χm = 1)
const _ATM_RAIN_M0 = 4 / 3 * π * _ATM_RHO_W * _ATM_RAIN_R0^3   # ParticleMass m0 [kg]
const _ATM_RAIN_AE = 2.0            # rain_cross_section_size_relation_coefficient_ae (Δa = 0, χa = 1)
const _ATM_RAIN_A0 = π * _ATM_RAIN_R0^2                        # ParticleArea a0 [m²]
const _ATM_RAIN_VE = 0.5            # rain_terminal_velocity_size_relation_coefficient_ve (Δv = 0, χv = 1)
const _ATM_RAIN_CDRAG = 0.55        # rain_drop_drag_coefficient
const _ATM_K_THERM = 0.024          # thermal_conductivity_of_air [W/m/K]
const _ATM_D_VAPOR = 2.26e-5        # diffusivity_of_water_vapor [m²/s]
const _ATM_NU_AIR = 1.6e-5          # kinematic_viscosity_of_air [m²/s]

# Microphysics1M.jl `lambda_inverse` (rain): inverse slope of the exponential PSD [m]
@inline function _atm_rain_lambda_inv(q, ρ, n0)
    qp = max(q, 0.0)
    ρp = max(ρ, 0.0)
    denom = _ATM_RAIN_M0 * max(n0, _ATM_EPS_CM) * _atm_gamma(_ATM_RAIN_ME + 1)
    λ_inv = (ρp * qp * _ATM_RAIN_R0^_ATM_RAIN_ME / denom)^(1 / (_ATM_RAIN_ME + 1))
    return max(_ATM_RAIN_R0 * 1e-5, λ_inv)
end
# Microphysics1M.jl `get_v0(::Blk1MVelTypeRain, ρ)`
@inline function _atm_rain_v0(ρ; C_drag = _ATM_RAIN_CDRAG)
    ρ_safe = max(ρ, _ATM_EPS_CM)
    density_factor = max(_ATM_RHO_W / ρ_safe - 1, _ATM_EPS_CM)
    return sqrt(8 * density_factor * _ATM_GRAV * _ATM_RAIN_R0 / (3 * C_drag))
end

# =============================================================================
# 8. Rain autoconversion (CloudMicrophysics 1M: Kessler1M, KK2000, PrescribedNd)
# =============================================================================
# Mirrors CloudMicrophysics.jl v0.51.1 src/Microphysics1M.jl `conv_q_lcl_to_q_rai` for
# Defaults are ClimaAtmos' effective values (toml/default_parameters.toml overrides
# ClimaParams: τ 1200 s, q_thr 1.25e-4, stratiform scales 2.5 and 3.0, w_0 0.05 m/s).
#  - Kessler1M (ClimaAtmos default `rain_autoconversion: Kessler1M`): smooth-threshold
#    Kessler rate, `Common.logistic_function_integral(q_lcl, q_thr(w), k) / τ(w)`, with
#    τ and q_thr blended between stratiform ("slow") and convective ("fast") values by
#    f(w) = w₊²/(w₊² + w₀²) (`rain_autoconversion_timescale/threshold`);
#  - KK2000Autoconversion: A (N_d/N_ref)^b q_lcl^a (ρ/ρ_ref)^c (`Common.KK2000_autoconversion`);
#  - PrescribedNd (Azimi 2023): q_lcl / (τ (N_d/10⁸)^α).
@inline function _atm_logistic_function_integral(x, x_0, k)
    trnslt = -_atm_log1mexp(-k) / k                 # Common.logistic_translation
    x = max(0.0, x)
    x_safe = max(x, _ATM_EPS_CM)
    x_0_safe = max(x_0, _ATM_EPS_CM)
    kt = k * (x_safe / x_0_safe - 1 + trnslt)
    result = (_atm_log1pexp(kt) / k - trnslt) * x_0_safe
    return x < _ATM_EPS_CM ? 0.0 : (x_0 < _ATM_EPS_CM ? x : result)
end
function atmos_rain_autoconversion(;
    q_lcl, N_d, w, rho, tau_acnv, q_thr, k_thr, tau_strat_scale, q_thr_strat_scale, w_0,
)
    # w_0: rain_autoconversion_velocity_scale; tau_acnv: rain_autoconversion_timescale
    # k_thr: threshold_smooth_transition_steepness; q_thr: cloud_liquid_water_specific_humidity_autoconversion_threshold;
    # tau_strat_scale: rain_autoconversion_timescale_stratiform_scale;
    # q_thr_strat_scale: cloud_liquid_water_specific_humidity_autoconversion_threshold_stratiform_scale
    # Kessler1M (KesslerAcnv: τ_fast = rain_autoconversion_timescale,
    # τ_slow = τ_fast · rain_autoconversion_timescale_stratiform_scale, same for q_thr)
    τ_fast, τ_slow = tau_acnv, tau_acnv * tau_strat_scale
    q_fast, q_slow = q_thr, q_thr * q_thr_strat_scale
    w₊ = max(w, 0.0)
    f_w = w₊^2 / (w₊^2 + w_0^2)
    τ_eff = τ_slow + (τ_fast - τ_slow) * f_w
    q_thr_eff = q_slow + (q_fast - q_slow) * f_w
    S_kessler = _atm_logistic_function_integral(q_lcl, q_thr_eff, k_thr) / τ_eff
    # KK2000 (AcnvKK2000): KK2000_autoconversion_coeff_{A,a,b,c} = 1350, 2.47, −1.79, −1.47;
    # KK2000_reference_cloud_droplet_number_concentration = 1e6 m⁻³;
    # KK2000_reference_air_density = 1 kg/m³
    A_N = 1350.0 * (N_d / 1.0e6)^(-1.79)
    S_kk2000 = A_N * max(0.0, q_lcl)^2.47 * (rho / 1.0)^(-1.47)
    # PrescribedNd (VarTimescaleAcnv): τ = rain_autoconversion_timescale,
    # α = Variable_time_scale_autoconversion_coeff_alpha = 1
    S_azimi = max(0.0, q_lcl) / (tau_acnv * (N_d / 1.0e8)^1.0)
    return (; S_kessler, S_kk2000, S_azimi, tau_eff = τ_eff, q_thr_eff)
end

# =============================================================================
# 9. Accretion of cloud liquid by rain (CloudMicrophysics 1M / KK2000)
# =============================================================================
# Mirrors CloudMicrophysics.jl v0.51.1 src/Microphysics1M.jl
# `accretion(::CloudLiquidRainAccretion, …)` -> low-level `accretion(cloud, precip,
# vel::Blk1MVelTypeRain, E, q_clo, q_pre, ρ, n0, v0, λ_inv)` (continuous collection over
# the Marshall–Palmer PSD with the Blk1M power-law fall speed; ClimaAtmos default
# `cloud_liquid_rain_accretion: CloudLiquidRainAccretion`), and
# `accretion(::KK2000Accretion, …)` = `Common.KK2000_accretion`.
function atmos_rain_accretion(; q_lcl, q_rai, rho, E_col, n0)
    # E_col: cloud_liquid_rain_collision_efficiency; n0: rain_drop_size_distribution_coefficient_n0
    Γ_accr = _atm_gamma(_ATM_RAIN_AE + _ATM_RAIN_VE + 1)   # Blk1MVelTypeRain gamma_accr
    λ_inv = _atm_rain_lambda_inv(q_rai, rho, n0)
    v0 = _atm_rain_v0(rho)
    accr = q_lcl * E_col * n0 * _ATM_RAIN_A0 * v0 * λ_inv * Γ_accr /
           (_ATM_RAIN_R0 / λ_inv)^(_ATM_RAIN_AE + _ATM_RAIN_VE)
    S_accr = (q_lcl > _ATM_EPS_CM && q_rai > _ATM_EPS_CM) ? accr : 0.0
    # AccrKK2000: KK2000_accretion_coeff_{A,a,b} = 67, 1.15, −1.3; ρ_ref = 1 kg/m³
    S_kk2000 = 67.0 * (max(0.0, q_lcl) * max(0.0, q_rai))^1.15 * (rho / 1.0)^(-1.3)
    return (; S_accr, S_kk2000, D_mean = 2 * λ_inv)
end

# =============================================================================
# 10. Rain evaporation (CloudMicrophysics 1M)
# =============================================================================
# Mirrors CloudMicrophysics.jl v0.51.1 src/Microphysics1M.jl
# `conv_q_rai_to_q_vap(::RainEvaporation, …)` with `Common.G_func_liquid` and
# `ThermodynamicsInterface.supersaturation_over_liquid` (ventilation following
# Seifert & Beheng 2006; ClimaAtmos default `rain_condensation_evaporation: RainEvaporation`).
# The vapour is set from the relative humidity over liquid at (T, ρ):
# q_vap = RH · q_vap_saturation(T, ρ, Liquid()), so S = RH − 1; q_lcl = q_ice = q_sno = 0.
function atmos_rain_evaporation(; RH, q_rai, T, rho, n0, a_vent, b_vent)
    # a_vent, b_vent: rain_ventilation_coefficient_a, rain_ventilation_coefficient_b
    p_sat = _atm_esat_liq(T)
    q_vap = RH * p_sat / (rho * _ATM_R_V * T)
    S = q_vap * (rho * _ATM_R_V * T) / p_sat - 1        # TD.supersaturation
    L = _atm_Lv(T)
    G = 1 / (L / _ATM_K_THERM / T * (L / _ATM_R_V / T - 1) +
             _ATM_R_V * T / _ATM_D_VAPOR / p_sat)       # G_func_liquid
    λ_inv = _atm_rain_lambda_inv(q_rai, rho, n0)
    v0 = _atm_rain_v0(rho)
    Γ_vent = _atm_gamma((_ATM_RAIN_VE + 5) / 2)         # Blk1MVelTypeRain gamma_vent
    evap = 4 * π * n0 / rho * S * G * λ_inv^2 * (
        a_vent + b_vent * cbrt(_ATM_NU_AIR / _ATM_D_VAPOR) /
                 (_ATM_RAIN_R0 / λ_inv)^(_ATM_RAIN_VE / 2) *
                 sqrt(2 * v0 / _ATM_NU_AIR * λ_inv) * Γ_vent
    )
    S_evap = min(0.0, (q_rai > _ATM_EPS_CM && S < 0) ? evap : 0.0)
    return (; S_evap, S, G)
end

# =============================================================================
# 11. Rain terminal velocity (CloudMicrophysics 1M: Chen et al. 2022, Blk1M)
# =============================================================================
# Mirrors CloudMicrophysics.jl v0.51.1 src/Microphysics1M.jl
# `terminal_velocity(::Rain, ::Chen2022VelTypeRain, ρ, q)` (ClimaAtmos default
# `rain_terminal_velocity: Chen2022`; Common.jl `Chen2022_vel_coeffs`,
# `Chen2022_exponential_pdf_k3`, `bounded_fall_speed`) and
# `terminal_velocity(::Rain, ::Blk1MVelTypeRain, ρ, q)`, mass-weighted over the
# Marshall–Palmer PSD. ClimaAtmos evaluates both at max(q_rai, 1e-8)
# (src/parameterized_tendencies/microphysics/terminal_velocity_utils.jl).
function atmos_rain_velocity(; q_rai, rho, n0, v_max, C_drag)
    # v_max: Chen2022_rain_terminal_velocity_max; C_drag: rain_drop_drag_coefficient
    q = max(q_rai, 1.0e-8)
    # Chen2022VelTypeRain (Chen2022_table_B1_*): q_coeff ρ0, ai, a3_pow_coeff, bi, b_rho_coeff, ci
    ρ0, a3_pow, b_ρ = 0.115231, -0.47335, 0.038465
    a = (0.044612, -0.263166, 4.7178)
    b = (2.2955, 2.2955, 1.1451)
    c = (0.0, 0.184325, 0.184325)
    ρₐ = max(rho, _ATM_EPS_CM)
    qf = exp(ρ0 * ρₐ)
    ai = (a[1] * qf, a[2] * qf, a[3] * qf * ρₐ^a3_pow)
    bi = map(bk -> bk - b_ρ * ρₐ, b)
    aiu = map((ak, bk) -> ak * 1000^bk, ai, bi)          # chen2022_coeffs_si
    ciu = map(ck -> ck * 1000, c)
    λ_inv_D = 2 * _atm_rain_lambda_inv(q, rho, n0)
    log_λ = log(λ_inv_D)
    w = 0.0
    for kk in 1:3
        log_inv = iszero(ciu[kk]) ? ciu[kk] * λ_inv_D - log_λ : log(1 / λ_inv_D + ciu[kk])
        w += aiu[kk] * exp(-4 * log_λ - (bi[kk] + 4) * log_inv) * _atm_gamma(bi[kk] + 4) / 6
    end
    w = max(w, 0.0)
    v_chen = w / hypot(1.0, w / v_max)                  # bounded_fall_speed
    v_chen = q > _ATM_EPS_CM ? v_chen : 0.0
    # Blk1MVelTypeRain: χv v0 (λ⁻¹/r0)^ve Γ(me+ve+1)/Γ(me+1)
    λ_inv = _atm_rain_lambda_inv(q, rho, n0)
    v_blk = _atm_rain_v0(rho; C_drag) * (λ_inv / _ATM_RAIN_R0)^_ATM_RAIN_VE *
            _atm_gamma(_ATM_RAIN_ME + _ATM_RAIN_VE + 1) / _atm_gamma(_ATM_RAIN_ME + 1)
    v_blk = q > _ATM_EPS_CM ? v_blk : 0.0
    return (; v_chen, v_blk, D_mean = λ_inv_D)
end

# =============================================================================
# 12. 0-moment precipitation removal (CloudMicrophysics 0M)
# =============================================================================
# Mirrors CloudMicrophysics.jl v0.51.1 src/Microphysics0M.jl `remove_precipitation`
# (both the supersaturation-threshold form, used by ClimaAtmos via
# `BulkMicrophysicsTendencies.bulk_microphysics_tendencies(Microphysics0Moment(), …, q_vap_sat)`,
# and the fixed-condensate-threshold form), with q_vap_sat = TD.q_vap_saturation(T, ρ)
# (liquid–ice ramp) as in ClimaAtmos src/parameterized_tendencies/microphysics/
# microphysics_wrappers.jl. The time-step limiter (`apply_0m_tendency_limit`) is omitted.
function atmos_0m_precipitation(; q_c, T, rho, tau_precip, S_0, qc_0)
    # tau_precip: precipitation_timescale (ClimaAtmos default_parameters.toml: 1200 s); S_0: supersaturation_precipitation_threshold;
    # qc_0: specific_humidity_precipitation_threshold
    q_sat = _atm_esat_mix(T, _atm_lambda_ramp(T)) / (rho * _ATM_R_V * T)
    qc = max(q_c, 0.0)
    dqdt_S0 = -max(0.0, qc - S_0 * q_sat) / tau_precip
    dqdt_qc0 = -max(0.0, qc - qc_0) / tau_precip
    return (; dqdt_S0, dqdt_qc0, q_sat, q_c_thr = S_0 * q_sat)
end

# =============================================================================
# 13. 0-moment precipitation evaporation (Kessler 1969 / IFS)
# =============================================================================
# Mirrors CloudMicrophysics.jl v0.51.1 src/Microphysics0M.jl `evaporate_precipitation`
# (rain against saturation over liquid, as in ClimaAtmos
# `precipitation_evaporation_step`) and ClimaAtmos `wet_bulb_vapor_deficit`
# (src/parameterized_tendencies/microphysics/microphysics_wrappers.jl). Optional in
# ClimaAtmos (config `precipitation_evaporation_0m`, default false).
# q_vap = RH · q_vap_saturation(T, ρ, Liquid()).
function atmos_0m_evaporation(; F, RH, T, rho, p_over_ps, k_E, RH_c, a_p, alpha_2, alpha_3)
    # precipitation_evaporation_{coefficient (k_E), rh_crit (RH_c), area_fraction (a_p),
    # flux_scale (alpha_2), exponent (alpha_3)}
    q_sat = _atm_esat_liq(T) / (rho * _ATM_R_V * T)
    q_vap = RH * q_sat
    deficit = max(0.0, RH_c * q_sat - q_vap)
    flux = sqrt(max(0.0, p_over_ps)) * max(0.0, F) / (a_p * alpha_2)
    E_rain = a_p * k_E * deficit * flux^alpha_3
    L = _atm_Lv(T)
    dq_wb = max(RH_c * q_sat - q_vap, 0.0) /
            (1 + RH_c * L^2 * q_sat / (_ATM_CP_D * _ATM_R_V * T^2))
    return (; E_rain, deficit, dq_wb)
end

# =============================================================================
# Turbulence closures (ClimaAtmos-internal), shared helpers
# =============================================================================
const _ATM_EPS = eps(Float64)   # eps(FT) used throughout the ClimaAtmos closures

# ClimaAtmos src/prognostic_equations/eddy_diffusion_closures.jl `turbulent_prandtl_number`
# (Li et al. 2015, Eq. 39, corrected) with `gradient_richardson_number`;
# `strain` = |∂u_h/∂z|²/2 (`vertical_shear_norm_sqr`).
@inline function _atm_turbulent_prandtl(N2, strain, Pr_n, ω_pr, Pr_max)
    Ri = N2 / max(2 * strain, _ATM_EPS)
    X = Pr_n + ω_pr * Ri
    disc = max(X * X - 4 * Pr_n * Ri, 0.0)
    return min(max((X + sqrt(disc)) / 2, _ATM_EPS), Pr_max)
end
# ClimaAtmos eddy_diffusion_closures.jl `lamb_smooth_minimum` (W(2/e) hard-coded as there)
@inline function _atm_lamb_smooth_minimum(l, smoothness_param, λ_floor)
    x_min = minimum(l)
    λ_0 = max(x_min * smoothness_param / 0.46305551336554884, λ_floor)
    λ_0_safe = max(λ_0, _ATM_EPS)
    num = sum(l_i -> l_i * exp(-(l_i - x_min) / λ_0_safe), l)
    den = sum(l_i -> exp(-(l_i - x_min) / λ_0_safe), l)
    return num / max(_ATM_EPS, den)
end

# =============================================================================
# 14. Smagorinsky–Lilly LES closure (ClimaAtmos)
# =============================================================================
# Mirrors ClimaAtmos.jl src/parameterized_tendencies/les_sgs_models/smagorinsky_lilly.jl
# `set_smagorinsky_lilly_precomputed_quantities!` (default horizontal/vertical split, not
# `axes = :UVW`) and `lilly_stratification_correction`:
#   Ri = N²/(|S|_v² + eps), f_b = Ri ≤ 0 ? 1 : max(0, 1 − Ri/Pr_t)^(1/4),
#   ν_h = (c_s Δx)² |S|_h, ν_v = (c_s Δz f_b)² |S|_v, D = ν/Pr_t,
# where |S|_h, |S|_v = √(2 S:S) of the strain-rate tensor projected on the horizontal (UV)
# and vertical (W) axes (`strain_rate_norm`); the W×W projection keeps only S_33, so
# |S|_v = √2 |∂w/∂z|. c_smag: `c_smag`; Pr_t: `mixing_length_Prandtl_number_0`.
function atmos_smagorinsky_les(; S_v, N2, S_h, dz, dx, c_smag, Pr_t)
    Ri = N2 / (S_v^2 + _ATM_EPS)
    fb = Ri <= 0 ? 1.0 : sqrt(sqrt(max(0.0, 1 - Ri / Pr_t)))
    L_h = c_smag * dx
    L_v = c_smag * dz * fb
    nu_h = L_h^2 * S_h
    nu_v = L_v^2 * S_v
    return (; nu_v, nu_h, D_v = nu_v / Pr_t, D_h = nu_h / Pr_t, f_b = fb, Ri, L_v)
end

# =============================================================================
# 15. EDMF TKE mixing length and eddy diffusivities (ClimaAtmos, Lopez-Gomez 2020 modified)
# =============================================================================
# Mirrors ClimaAtmos.jl src/prognostic_equations/eddy_diffusion_closures.jl
# `mixing_length_lopez_gomez_2020` (with `SmoothMinimumBlending` -> `lamb_smooth_minimum`,
# `tke_dissipation_coefficient`), `turbulent_prandtl_number`, `eddy_viscosity`,
# `eddy_diffusivity`; surface φ_m from SurfaceFluxes Gryanik functions (as `sf_params.ufp`).
# N² is used both as the production N² and for the Prandtl number (as at cell faces in
# `set_face_diffusivities!`); the Obukhov length enters as 1/L; z_sfc = 0.
function atmos_edmf_mixing_length(; tke, N2, shear, z, ustar, sfc_tke, inv_L, Delta_f, c_m, c_b)
    κ = 0.4                     # von_karman_constant
    Ri_c = 0.25                 # mixing_length_Ri_crit
    c_tke = 1.05                # mixing_length_tke_coeff
    l_inf = 200.0               # mixing_length_tke_l_inf [m]
    τ_ε_max = 600.0             # mixing_length_tke_tau_max [s]
    smin_ub, smin_rm = 0.1, 1.5 # mixing_length_smin_ub, mixing_length_smin_rm [m]
    # mixing_length_Prandtl_number_0, _Prandtl_number_scale, _Prandtl_maximum (ClimaAtmos toml: 100)
    Pr_n, ω_pr, Pr_max = 0.74, 4.076923076923077, 100.0
    a_m, b_m = 5.0, 0.3         # coefficient_a_m_gryanik, coefficient_b_m_gryanik
    c_d = c_m * c_b / Ri_c      # tke_dissipation_coefficient
    strain = shear^2 / 2        # vertical_shear_norm_sqr = |∂u_h/∂z|²/2
    Pr = _atm_turbulent_prandtl(N2, strain, Pr_n, ω_pr, Pr_max)

    l_z = max(z, 0.0)
    # l_W: wall scale matched to Monin–Obukhov similarity
    l_W_denom = max(c_m * sqrt(max(sfc_tke, _ATM_EPS) / max(ustar * ustar, _ATM_EPS)), _ATM_EPS)
    l_W_base = κ * l_z / l_W_denom
    L = 1 / inv_L
    L_safe = L < 0 ? min(L, -_ATM_EPS) : max(L, _ATM_EPS)
    l_W = max(l_W_base / max(_atm_phi_m(l_z / L_safe, a_m, b_m), _ATM_EPS), 0.0)
    # l_TKE: empirical production–dissipation scale
    tke_pos = max(tke, 0.0)
    a_pd = c_m * (2 * strain - N2 / Pr)
    τ_ε = min(τ_ε_max, c_tke * sqrt(c_d / max(a_pd, _ATM_EPS)))
    x = tke_pos / (l_inf / τ_ε)^2
    l_TKE = l_inf * sqrt(x) * (1 + x) * exp(-x)
    # l_N: static-stability scale √(c_b e)/N, capped by the wall distance
    l_N = l_z
    if max(N2, 0.0) > _ATM_EPS && tke_pos > _ATM_EPS
        l_N = min(sqrt(c_b * tke_pos) / sqrt(N2), l_z)
    end
    l_N = max(l_N, 0.0)
    l_smin = max(_atm_lamb_smooth_minimum((l_W, l_TKE, l_N), smin_ub, smin_rm), 0.0)
    l_mix = max(min(min(l_smin, l_z), Delta_f), 0.0)
    K_u = c_m * l_mix * sqrt(tke_pos)
    return (; l_mix, l_W, l_TKE, l_N, K_u, K_h = K_u / Pr, Pr_t = Pr,
        Ri = N2 / max(2 * strain, _ATM_EPS))
end

# =============================================================================
# 16. Turbulent Prandtl number and grid-mean Smagorinsky–Lilly length (ClimaAtmos)
# =============================================================================
# Mirrors ClimaAtmos.jl src/prognostic_equations/eddy_diffusion_closures.jl
# `turbulent_prandtl_number` / `gradient_richardson_number` and
# src/prognostic_equations/gm_sgs_closures.jl `smagorinsky_lilly_length` as combined in
# `compute_gm_mixing_length` (the SGS mixing length used without EDMF, e.g. for the
# cloud-fraction variance): l = c_s Δz max(0, 1 − N²/(2 Pr ϵ))^(1/4) for N² > 0,
# with ϵ = |∂u_h/∂z|²/2.
function atmos_prandtl_smagorinsky(; shear, N2, dz, c_smag, Pr_0, omega_pr, Pr_max)
    strain = shear^2 / 2
    Pr = _atm_turbulent_prandtl(N2, strain, Pr_0, omega_pr, Pr_max)
    Ri = N2 / max(2 * strain, _ATM_EPS)
    N_eff = sqrt(max(N2, 0.0))
    l_SL = N_eff > 0 ? c_smag * dz * max(0.0, 1 - N_eff^2 / Pr / 2 / max(strain, _ATM_EPS))^(1 / 4) :
           c_smag * dz
    return (; Pr_t = Pr, Ri, Ri_f = Ri / Pr, l_SL)
end

# =============================================================================
# Model metadata
# =============================================================================
const _ATM_PROVENANCE = "Transcribed from ClimaAtmos.jl v0.43 and the packages it calls (Thermodynamics 1.4, CloudMicrophysics 0.51, SurfaceFluxes 1.7, Insolation 1.2) with ClimaAtmos default parameters; matches them to within 1×10⁻⁹ at random points."
const _ATM_PROVENANCE_REREAD = "Transcribed from ClimaAtmos.jl v0.43 (inline lazy broadcasts, no scalar function to call) and checked by re-reading the source."

const _ATM_MODEL_MOIST_THERMO = ParamModel(
    key = "atmos_moist_thermo",
    domain = :atmos,
    label = "Moist thermodynamics (saturation, RH, θ, ρ)",
    description = raw"Clausius–Clapeyron saturation vapour pressure integrated with a temperature-dependent latent heat (Rankine–Kirchhoff), " *
                  raw"and the derived moist-air state for unsaturated air (all water as vapour). $L_0$ and $\Delta c_p$ are those of liquid water for $e^*_l$, " *
                  raw"and are weighted between liquid and ice by the liquid fraction $\lambda(T)$ (linear from 233 K to 273.15 K) for $e^*$; " *
                  raw"for RH, which is clipped to [0, 1], $\lambda$ is instead a 0.2 K ramp below freezing ($e^*_{\mathrm{RH}}$). $p_0 = 1000$ hPa.",
    equations = [
        raw"e^*(T) = p_{\mathrm{tr}} \left(\frac{T}{T_{\mathrm{tr}}}\right)^{\Delta c_p / R_v} \exp\!\left[\frac{L_0 - \Delta c_p\, T_0}{R_v}\left(\frac{1}{T_{\mathrm{tr}}} - \frac{1}{T}\right)\right]",
        raw"q^* = \frac{e^*}{\rho\, R_v T}, \qquad \rho = \frac{p}{R_m T}, \qquad R_m = R_d\,(1 - q_t) + R_v\, q_t, \qquad c_{pm} = c_{pd} + (c_{pv} - c_{pd})\, q_t",
        raw"\mathrm{RH} = \min\!\left(1,\ \frac{p_v}{e^*_{\mathrm{RH}}}\right), \qquad p_v = \frac{p\, q_t R_v}{R_m}",
        raw"\theta = T \left(\frac{p_0}{p}\right)^{R_m / c_{pm}}, \qquad T_v = \frac{T R_m}{R_d}, \qquad L_v = L_{v0} + (c_{pv} - c_{pl})(T - T_0)",
    ],
    source = "Thermodynamics.jl v1.4.0 src/air_saturation_functions.jl (`saturation_vapor_pressure`, `q_vap_saturation`, `liquid_fraction_ramp`), " *
             "src/air_humidities.jl (`relative_humidity`), src/air_temperatures.jl (`potential_temperature_given_pressure`, `virtual_temperature`), " *
             "src/air_pressure_and_density.jl (`air_density`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:T, "T", "Air temperature", u"K", 293.15, (220.0, 320.0); display = u"°C", kind = :driver),
        inp(:p, "p", "Air pressure", u"Pa", 1.0e5, (1.0e4, 1.05e5); display = u"hPa", kind = :driver),
        inp(:q_tot, "q_t", "Specific humidity (all vapour)", NoUnits, 0.01, (0.0, 0.04); display = u"g/kg", kind = :driver),
    ],
    outputs = [
        out(:q_sat, "q*", "Saturation specific humidity", NoUnits; display = u"g/kg"),
        out(:RH, "RH", "Relative humidity (clipped to [0, 1])", NoUnits; display = u"percent"),
        out(:e_sat_liq, "e*_l", "Saturation vapour pressure over liquid", u"Pa"; display = u"hPa"),
        out(:e_sat, "e*", "Saturation vapour pressure (liquid/ice ramp)", u"Pa"; display = u"hPa"),
        out(:theta, "θ", "Potential temperature", u"K"),
        out(:T_v, "T_v", "Virtual temperature", u"K"),
        out(:rho, "ρ", "Moist-air density", u"kg/m^3"),
        out(:L_v, "L_v", "Latent heat of vaporization", u"J/kg"; display = u"kJ/kg"),
    ],
    f = atmos_moist_thermo,
)

const _ATM_MODEL_LIQUID_FRACTION = ParamModel(
    key = "atmos_liquid_fraction",
    domain = :atmos,
    label = "Mixed-phase liquid fraction & saturation",
    description = raw"Liquid fraction of condensate in equilibrium, a power law between homogeneous ice nucleation and freezing " *
                  raw"(Kaul et al. 2015; $T_{\mathrm{freeze}} = 273.15$ K), used by ClimaAtmos' saturation adjustment; with the mixed-phase latent heat " *
                  raw"(Kirchhoff $L_v(T)$, $L_s(T)$), the mixed saturation vapour pressure (latent-heat-weighted), $q^*$ over dry air, " *
                  raw"and the ratio $e^*_l/e^*_i$ of the pure-liquid ($\lambda = 1$) and pure-ice ($\lambda = 0$) values of $e^*$.",
    equations = [
        raw"\lambda = \begin{cases} 0, & T \le T_{\mathrm{icenuc}} \\ \left(\dfrac{T - T_{\mathrm{icenuc}}}{T_{\mathrm{freeze}} - T_{\mathrm{icenuc}}}\right)^{n}, & T_{\mathrm{icenuc}} < T \le T_{\mathrm{freeze}} \\ 1, & T > T_{\mathrm{freeze}} \end{cases} \qquad L = \lambda L_v(T) + (1 - \lambda)\, L_s(T)",
        raw"e^* = p_{\mathrm{tr}} \left(\frac{T}{T_{\mathrm{tr}}}\right)^{\Delta c_p / R_v} \exp\!\left[\frac{L_0 - \Delta c_p\, T_0}{R_v}\left(\frac{1}{T_{\mathrm{tr}}} - \frac{1}{T}\right)\right], \qquad q^* = \frac{R_d}{R_v}\, \frac{e^*}{p - e^*}",
        raw"L_0 = \lambda L_{v0} + (1 - \lambda)\, L_{s0}, \qquad \Delta c_p = \lambda\, (c_{pv} - c_{pl}) + (1 - \lambda)(c_{pv} - c_{pi})",
        raw"L_v(T) = L_{v0} + (c_{pv} - c_{pl})(T - T_0), \qquad L_s(T) = L_{s0} + (c_{pv} - c_{pi})(T - T_0)",
    ],
    source = "Thermodynamics.jl v1.4.0 src/air_saturation_functions.jl (`liquid_fraction_ramp`, `latent_heat_mixed`, " *
             "`saturation_vapor_pressure_mixture`, `q_vap_saturation_from_pressure`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:T, "T", "Air temperature", u"K", 253.15, (210.0, 290.0); display = u"°C", kind = :driver),
        inp(:T_icenuc, "T_icenuc", "Homogeneous ice nucleation temperature", u"K", 233.0, (200.0, 265.0); display = u"°C", kind = :driver),
        inp(:p, "p", "Air pressure", u"Pa", 5.0e4, (1.0e4, 1.05e5); display = u"hPa", kind = :driver),
        inp(:pow_icenuc, "n", "Ice nucleation power-law exponent", NoUnits, 1.0, (0.1, 5.0)),
    ],
    outputs = [
        out(:lambda, "λ", "Liquid fraction", NoUnits),
        out(:L_mix, "L", "Mixed-phase latent heat", u"J/kg"; display = u"kJ/kg"),
        out(:e_sat, "e*", "Mixed-phase saturation vapour pressure", u"Pa"; display = u"hPa"),
        out(:q_sat, "q*", "Saturation specific humidity (dry air)", NoUnits; display = u"g/kg"),
        out(:S_ice, "e*_l/e*_i", "Ice saturation ratio at liquid saturation", NoUnits),
    ],
    f = atmos_liquid_fraction,
)

const _ATM_MODEL_HELD_SUAREZ = ParamModel(
    key = "atmos_held_suarez",
    domain = :atmos,
    label = "Held–Suarez forcing (relaxation & drag)",
    description = raw"Idealized dry-GCM forcing (Held & Suarez 1994): Newtonian relaxation of temperature toward a radiative-equilibrium profile " *
                  raw"and Rayleigh drag in the boundary layer below $\sigma_b$, with $k_a = 1/40\ \mathrm{d}^{-1}$, $k_s = 1/4\ \mathrm{d}^{-1}$, " *
                  raw"$k_f = 1\ \mathrm{d}^{-1}$, $p_0 = 1000$ hPa and $\sigma = p/p_s$ for a sea-level surface ($p_s = 1013.25$ hPa). " *
                  raw"Defaults are ClimaAtmos' dry values (moist runs use $T_{\mathrm{eq0}} = 294$ K, $\Delta T_y = 65$ K).",
    equations = [
        raw"T_{\mathrm{eq}} = \max\!\left[T_{\mathrm{min}},\ \left(T_{\mathrm{eq0}} - \Delta T_y \sin^2\varphi - \Delta\theta_z \ln\frac{p}{p_0} \cos^2\varphi\right)\left(\frac{p}{p_0}\right)^{\kappa}\right], \qquad \kappa = \frac{R_d}{c_{pd}}",
        raw"\frac{\partial T}{\partial t} = -k_T\, (T - T_{\mathrm{eq}}), \qquad \theta_{\mathrm{eq}} = T_{\mathrm{eq}} \left(\frac{p_0}{p}\right)^{\kappa}",
        raw"k_T = k_a + (k_s - k_a)\, h(\sigma) \cos^4\varphi, \qquad k_v = k_f\, h(\sigma), \qquad h(\sigma) = \max\!\left(0,\ \frac{\sigma - \sigma_b}{1 - \sigma_b}\right)",
    ],
    source = "ClimaAtmos.jl src/parameterized_tendencies/radiation/held_suarez.jl (`compute_ΔρT`, `compute_σ`, `height_factor`, `held_suarez_forcing_tendency_uₕ`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:lat, "φ", "Latitude", u"°", 30.0, (-90.0, 90.0); kind = :driver),
        inp(:p, "p", "Air pressure", u"Pa", 8.5e4, (1.0e3, 1.01325e5); display = u"hPa", kind = :driver),
        inp(:T, "T", "Air temperature", u"K", 280.0, (180.0, 320.0)),
        inp(:delta_T_y_diff, "ΔT_y", "Equator-to-pole temperature difference", u"K", 60.0, (0.0, 120.0); fixed_unit = true),
        inp(:delta_theta_z_diff, "Δθ_z", "Vertical potential temperature difference", u"K", 10.0, (0.0, 40.0); fixed_unit = true),
        inp(:T_equator, "T_eq0", "Equatorial surface equilibrium temperature", u"K", 315.0, (270.0, 340.0)),
        inp(:T_min, "T_min", "Minimum (stratospheric) equilibrium temperature", u"K", 200.0, (150.0, 250.0)),
        inp(:sigma_b, "σ_b", "Top of the frictional boundary layer (σ)", NoUnits, 0.7, (0.5, 0.95)),
    ],
    outputs = [
        out(:T_eq, "T_eq", "Equilibrium temperature", u"K"),
        out(:theta_eq, "θ_eq", "Equilibrium potential temperature", u"K"),
        out(:k_T, "k_T", "Thermal relaxation rate", u"s^-1"; display = u"d^-1"),
        out(:k_v, "k_v", "Rayleigh drag rate", u"s^-1"; display = u"d^-1"),
        out(:dTdt, "∂T/∂t", "Temperature tendency", u"K/s"; display = u"K/d"),
        out(:sigma, "σ", "Sigma coordinate p/p_s", NoUnits),
    ],
    f = atmos_held_suarez,
)

const _ATM_MODEL_INSOLATION = ParamModel(
    key = "atmos_insolation",
    domain = :atmos,
    label = "Daily-mean TOA insolation (orbital)",
    description = raw"Diurnally averaged top-of-atmosphere insolation: the declination $\delta$ and the planet–star distance $d$ (in units of the semi-major axis) " *
                  raw"follow from the true anomaly $\nu$, a series to $O(e^3)$ in the mean anomaly $M$; $\eta_d$ is the sunrise hour angle " *
                  raw"(0 in polar night, $\pi$ in polar day), $t_0$ the J2000 epoch (1 Jan 2000, 11:58:55.816 UTC), $M_0 = 6.2400213902$ rad the mean anomaly at $t_0$ and $Y_a = 31\,558\,433.5$ s the anomalistic year. " *
                  raw"Also shows ClimaAtmos' default idealized annual-mean insolation $F_{\mathrm{ideal}}$ (O'Gorman & Schneider 2008; no seasons).",
    equations = [
        raw"F = \frac{S_0}{d^2} \cos\bar\theta, \qquad \cos\bar\theta = \frac{\eta_d \sin\varphi \sin\delta + \cos\varphi \cos\delta \sin\eta_d}{\pi}, \qquad \cos\eta_d = -\tan\varphi \tan\delta",
        raw"\sin\delta = \sin\gamma\, \sin(\nu + \varpi), \qquad d = \frac{1 - e^2}{1 + e \cos\nu}, \qquad S = \frac{S_0}{d^2}",
        raw"\nu = M + \left(2e - \frac{e^3}{4}\right)\sin M + \frac{5}{4} e^2 \sin 2M + \frac{13}{12} e^3 \sin 3M, \qquad M = M_0 + 2\pi\, \frac{t - t_0}{Y_a}",
        raw"F_{\mathrm{ideal}} = \frac{680\ \mathrm{W\,m^{-2}}}{2} \left[1 + \frac{\Delta_s}{4}\left(1 - 3 \sin^2\varphi\right)\right], \qquad \Delta_s = 1.2",
    ],
    source = "Insolation.jl v1.2.1 src/InsolationCalc.jl (`daily_insolation`, `insolation`, `solar_flux`), src/SolarGeometry.jl " *
             "(`daily_distance_zenith_angle`, `distance_declination_mean_anomaly`, `true_anomaly`); ClimaAtmos src/callbacks/callbacks.jl (`IdealizedInsolation`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:lat, "φ", "Latitude", u"°", 45.0, (-90.0, 90.0); kind = :driver),
        inp(:t, "t", "Time of year (since 1 Jan)", u"s", 172 * 86400.0, (0.0, 365 * 86400.0); display = u"d", kind = :driver),
        inp(:obliquity, "γ", "Obliquity", u"rad", 0.4090926006, (0.0, deg2rad(60.0)); display = u"°"),
        inp(:eccentricity, "e", "Orbital eccentricity", NoUnits, 0.01671123, (0.0, 0.1)),
        inp(:lon_perihelion, "ϖ", "Longitude of perihelion", u"rad", 4.93819412764, (0.0, 2π); display = u"°"),
        inp(:S0, "S₀", "Total solar irradiance", u"W/m^2", 1362.0, (1000.0, 1600.0)),
    ],
    outputs = [
        out(:F, "F", "Daily-mean TOA insolation", u"W/m^2"),
        out(:mu, "cos θ̄", "Daily-mean cosine of solar zenith angle", NoUnits),
        out(:S, "S", "Solar flux at planet–star distance", u"W/m^2"),
        out(:delta, "δ", "Solar declination", u"rad"; display = u"°"),
        out(:F_ideal, "F_ideal", "ClimaAtmos idealized annual-mean insolation", u"W/m^2"),
    ],
    f = atmos_insolation,
)

const _ATM_MODEL_MO_TRANSFER = ParamModel(
    key = "atmos_mo_transfer",
    domain = :atmos,
    label = "Surface-layer drag & heat transfer (Monin–Obukhov)",
    description = raw"Monin–Obukhov similarity for the surface-layer drag and heat transfer coefficients at height $\Delta z$, with the stability functions " *
                  raw"ClimaAtmos uses: Gryanik et al. (2020) for stable $\zeta > 0$, and Businger for unstable $\zeta < 0$ " *
                  raw"(with $x = (1 - 15\zeta)^{1/4}$).",
    equations = [
        raw"C_D = \left(\frac{\kappa}{F_m}\right)^2, \qquad C_H = \frac{\kappa^2}{F_m F_h}",
        raw"F_m = \ln\frac{\Delta z}{z_{0m}} - \psi_m(\zeta) + \psi_m\!\left(\frac{z_{0m}}{\Delta z}\zeta\right), \qquad F_h = \mathrm{Pr}_0 \ln\frac{\Delta z}{z_{0h}} - \psi_h(\zeta) + \psi_h\!\left(\frac{z_{0h}}{\Delta z}\zeta\right)",
        raw"\varphi_m = \begin{cases} 1 + \dfrac{a_m \zeta}{(1 + b_m \zeta)^{2/3}}, & \zeta > 0 \\ (1 - 15\zeta)^{-1/4}, & \zeta \le 0 \end{cases} \qquad \varphi_h = \begin{cases} \mathrm{Pr}_0 \left(1 + \dfrac{a_h \zeta}{1 + b_h \zeta}\right), & \zeta \ge 0 \\ \mathrm{Pr}_0\, (1 - 9\zeta)^{-1/2}, & \zeta < 0 \end{cases}",
        raw"\psi_m = \begin{cases} -\dfrac{3 a_m}{b_m} \left[(1 + b_m \zeta)^{1/3} - 1\right], & \zeta > 0 \\ \ln\dfrac{(1 + x)^2 (1 + x^2)}{8} - 2 \arctan x + \dfrac{\pi}{2}, & \zeta \le 0 \end{cases} \qquad \psi_h = \begin{cases} -\mathrm{Pr}_0\, \dfrac{a_h}{b_h} \ln(1 + b_h \zeta), & \zeta > 0 \\ 2\, \mathrm{Pr}_0 \ln\dfrac{1 + \sqrt{1 - 9\zeta}}{2}, & \zeta \le 0 \end{cases}",
    ],
    source = "SurfaceFluxes.jl v1.7.0 src/exchange_coefficients.jl (`drag_coefficient`, `heat_exchange_coefficient`), " *
             "src/UniversalFunctions.jl (`GryanikParams` `phi`/`psi`, `dimensionless_profile`); ClimaAtmos src/parameters/create_parameters.jl (Gryanik choice)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:zeta, "ζ", "Stability parameter Δz/L", NoUnits, 0.3, (-5.0, 5.0); kind = :driver),
        inp(:z0m, "z0m", "Momentum roughness length", u"m", 2.0e-4, (1.0e-5, 0.1); display = u"mm", kind = :driver, log = true),
        inp(:dz, "Δz", "Reference height", u"m", 10.0, (2.0, 100.0); log = true),
        inp(:z0h, "z0h", "Scalar (heat) roughness length", u"m", 2.0e-5, (1.0e-6, 0.01); display = u"mm", log = true),
        inp(:kappa, "κ", "von Kármán constant", NoUnits, 0.4, (0.35, 0.45)),
        inp(:Pr_0, "Pr₀", "Neutral turbulent Prandtl number", NoUnits, 0.98, (0.6, 1.2)),
        inp(:a_m, "a_m", "Gryanik momentum coefficient a_m", NoUnits, 5.0, (1.0, 10.0)),
        inp(:b_m, "b_m", "Gryanik momentum coefficient b_m", NoUnits, 0.3, (0.05, 1.0)),
        inp(:a_h, "a_h", "Gryanik heat coefficient a_h", NoUnits, 5.0, (1.0, 10.0)),
        inp(:b_h, "b_h", "Gryanik heat coefficient b_h", NoUnits, 0.4, (0.05, 1.0)),
    ],
    outputs = [
        out(:C_D, "C_D", "Drag coefficient", NoUnits),
        out(:C_H, "C_H", "Heat transfer coefficient", NoUnits),
        out(:phi_m, "φ_m", "Momentum similarity function φ_m(ζ)", NoUnits),
        out(:phi_h, "φ_h", "Heat similarity function φ_h(ζ)", NoUnits),
        out(:psi_m, "ψ_m", "Momentum stability correction ψ_m(ζ)", NoUnits),
        out(:psi_h, "ψ_h", "Heat stability correction ψ_h(ζ)", NoUnits),
    ],
    f = atmos_mo_transfer,
)

const _ATM_MODEL_BULK_FLUXES = ParamModel(
    key = "atmos_bulk_fluxes",
    domain = :atmos,
    label = "Bulk surface fluxes (sensible, latent, stress)",
    description = raw"Bulk aerodynamic fluxes as in ClimaAtmos' default surface scheme (prescribed exchange coefficients $C_D = C_H$, constant gustiness $u_g$), " *
                  raw"with the surface air saturated over liquid water at $T_s$, the first-level air at relative humidity $\mathrm{RH}_a$ over liquid ($q_a$, no condensate), " *
                  raw"the surface density extrapolated hydrostatically from the first level in two passes ($\rho_s^{(1)}$ gives $q^*_s$ and the reported $B$, $\rho_s^{(2)}$ the fluxes and $L$), " *
                  raw"$T_0 = 273.16$ K and $\kappa = 0.4$; " *
                  raw"plus friction velocity, buoyancy flux and Obukhov length.",
    equations = [
        raw"E = \rho_s C_H\, \Delta U\, (q^*_s - q_a), \qquad \mathrm{LH} = L_{v0}\, E, \qquad \tau = \rho_s C_D\, |U|\, \Delta U, \qquad \Delta U = \max(|U|,\ u_g)",
        raw"\mathrm{SH} = \rho_s C_H\, \Delta U \left[c_{pd}\, (T_s - T_a) - g\, \Delta z\right] + c_{pv}\, (T_s - T_0)\, E",
        raw"u_\star = \sqrt{C_D}\, \Delta U, \qquad B = \frac{g}{\rho_s^{(1)}}\, b, \qquad L = -\frac{\rho_s\, u_\star^3}{\kappa\, g\, b}, \qquad b = \frac{\mathrm{SH}}{c_{pm}(q^*_s)\, T_s} + \left(\frac{R_v}{R_d} - 1\right) E",
        raw"q^*_s = \frac{e^*_l(T_s)}{\rho_s^{(1)} R_v T_s}, \qquad \rho_s^{(i)} = \rho_a\, \frac{R_{m,a} T_a}{R_{m,s}^{(i)} T_s} \exp\!\left(\frac{2 g\, \Delta z}{R_{m,a} T_a + R_{m,s}^{(i)} T_s}\right), \qquad \rho_s \equiv \rho_s^{(2)}, \quad R_{m,s}^{(1)} = R_m(q_a), \quad R_{m,s}^{(2)} = R_m(q^*_s)",
        raw"q_a = \frac{\varepsilon\, p_v}{p_a - (1 - \varepsilon)\, p_v}, \quad p_v = \mathrm{RH}_a\, e^*_l(T_a), \quad \varepsilon = \frac{R_d}{R_v}, \qquad \rho_a = \frac{p_a}{R_{m,a} T_a}, \quad R_m(q) = R_d (1 - q) + R_v q, \quad c_{pm}(q) = c_{pd} + (c_{pv} - c_{pd})\, q",
    ],
    source = "ClimaAtmos.jl src/surface_conditions/surface_conditions.jl (`surface_state_to_conditions`, `DefaultExchangeCoefficients`); " *
             "SurfaceFluxes.jl v1.7.0 src/SurfaceFluxes.jl (`compute_fluxes_given_coefficients`), src/bulk_fluxes.jl, src/utilities.jl (`surface_density`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:U, "U", "Wind speed at first level", u"m/s", 5.0, (0.0, 25.0); kind = :driver),
        # temperature difference T_sfc − T_air (K, no °C conversion)
        inp(:Ts_Ta_diff, "T_s − T_a", "Surface minus air temperature", u"K", 2.0, (-10.0, 10.0); kind = :driver, fixed_unit = true),
        inp(:T_air, "T_a", "Air temperature at first level", u"K", 293.15, (250.0, 310.0); display = u"°C"),
        inp(:RH_air, "RH_a", "Relative humidity at first level", NoUnits, 0.7, (0.0, 1.0); display = u"percent"),
        inp(:p_air, "p_a", "Air pressure at first level", u"Pa", 1.0e5, (5.0e4, 1.05e5); display = u"hPa"),
        inp(:dz, "Δz", "Height of first level", u"m", 10.0, (2.0, 100.0)),
        inp(:C_H, "C_H", "Exchange coefficient (C_D = C_H)", NoUnits, 0.0044, (5.0e-4, 0.01)),
        inp(:gustiness, "u_g", "Gustiness (minimum wind speed)", u"m/s", 1.0, (0.0, 5.0)),
    ],
    outputs = [
        out(:shf, "SH", "Sensible heat flux (upward)", u"W/m^2"),
        out(:lhf, "LH", "Latent heat flux (upward)", u"W/m^2"),
        out(:evap, "E", "Evaporation rate", u"kg/m^2/s"; display = u"kg/m^2/d"),
        out(:tau, "τ", "Surface stress magnitude", u"Pa"),
        out(:ustar, "u★", "Friction velocity", u"m/s"),
        out(:buoy_flux, "B", "Surface buoyancy flux", u"m^2/s^3"),
        out(:L_MO, "L", "Obukhov length", u"m"),
        out(:q_vap_sfc, "q*_s", "Surface saturation specific humidity", NoUnits; display = u"g/kg"),
    ],
    f = atmos_bulk_fluxes,
)

const _ATM_MODEL_COARE_ROUGHNESS = ParamModel(
    key = "atmos_coare_roughness",
    domain = :atmos,
    label = "Ocean roughness and neutral drag (Charnock / COARE 3.0)",
    description = raw"Sea-surface roughness from COARE 3.0 (Fairall et al. 2003): smooth-flow plus Charnock momentum roughness, with the Charnock coefficient $\alpha$ " *
                  raw"rising linearly from $\alpha_{\mathrm{low}}$ to $\alpha_{\mathrm{high}}$ between $u_{\mathrm{low}}$ and $u_{\mathrm{high}}$ of the neutral 10-m wind " *
                  raw"(computed with a fixed proxy roughness $z_{0p} = 2 \times 10^{-4}$ m), the scalar roughness from the roughness Reynolds number, and the neutral " *
                  raw"transfer coefficients at $z$ ($\kappa = 0.4$, $\mathrm{Pr}_0 = 0.98$). (SurfaceFluxes' ocean option; ClimaAtmos standalone runs use a constant $z_0$.)",
    equations = [
        raw"U_{10} = \frac{u_\star}{\kappa} \ln\frac{10\ \mathrm{m}}{z_{0p}}, \qquad \alpha = \alpha_{\mathrm{low}} + (\alpha_{\mathrm{high}} - \alpha_{\mathrm{low}}) \min\!\left[1,\ \max\!\left(0,\ \frac{U_{10} - u_{\mathrm{low}}}{u_{\mathrm{high}} - u_{\mathrm{low}}}\right)\right]",
        raw"z_{0m} = 0.11\, \frac{\nu}{u_\star} + \alpha\, \frac{u_\star^2}{g}, \qquad \mathrm{Re}_\star = \frac{z_{0m}\, u_\star}{\nu}, \qquad z_{0s} = \min\!\left(1.1 \times 10^{-4},\ 5.5 \times 10^{-5}\, \mathrm{Re}_\star^{-0.6}\right)\ \mathrm{m}",
        raw"C_{DN} = \left(\frac{\kappa}{\ln(z/z_{0m})}\right)^2, \qquad C_{HN} = \frac{\kappa^2}{\ln(z/z_{0m})\ \mathrm{Pr}_0 \ln(z/z_{0s})}",
    ],
    source = "SurfaceFluxes.jl v1.7.0 src/roughness_lengths.jl (`COARE3RoughnessParams`, `momentum_roughness`, `momentum_and_scalar_roughness`, `charnock_parameter`), " *
             "src/exchange_coefficients.jl (ζ = 0)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:ustar, "u★", "Friction velocity", u"m/s", 0.3, (0.02, 2.0); kind = :driver),
        inp(:z_ref, "z", "Reference height", u"m", 10.0, (2.0, 100.0); kind = :driver, log = true),
        inp(:alpha_low, "α_low", "Charnock coefficient at low wind", NoUnits, 0.011, (0.005, 0.03)),
        inp(:alpha_high, "α_high", "Charnock coefficient at high wind", NoUnits, 0.018, (0.005, 0.04)),
        inp(:u_low, "u_low", "Wind speed below which α = α_low", u"m/s", 10.0, (5.0, 15.0)),
        inp(:u_high, "u_high", "Wind speed above which α = α_high", u"m/s", 18.0, (15.0, 30.0)),
        inp(:nu_air, "ν", "Kinematic viscosity of air", u"m^2/s", 1.6e-5, (1.0e-5, 2.5e-5)),
    ],
    outputs = [
        out(:C_DN, "C_DN", "Neutral drag coefficient at z", NoUnits),
        out(:C_HN, "C_HN", "Neutral heat transfer coefficient at z", NoUnits),
        out(:z0m, "z0m", "Momentum roughness length", u"m"; display = u"mm"),
        out(:z0s, "z0s", "Scalar roughness length", u"m"; display = u"mm"),
        out(:alpha, "α", "Charnock coefficient", NoUnits),
        out(:u10, "U₁₀", "Neutral 10-m wind (proxy roughness)", u"m/s"),
    ],
    f = atmos_coare_roughness,
)

const _ATM_MODEL_RAIN_AUTOCONVERSION = ParamModel(
    key = "atmos_rain_autoconversion",
    domain = :atmos,
    label = "Rain autoconversion (Kessler, KK2000, Azimi)",
    description = raw"Conversion of cloud liquid to rain in the 1-moment scheme. Kessler (ClimaAtmos default): a smoothed threshold rate " *
                  raw"$\approx \max(0, q_l - q_{\mathrm{thr}})/\tau$ (logistic transition of steepness $k$), where $\tau$ and $q_{\mathrm{thr}}$ blend from stratiform " *
                  raw"($\tau_s$, $q_s$, for $w \le 0$) to convective values with updraft speed (ClimaAtmos defaults: $\tau = 1200$ s and $q_{\mathrm{thr}} = 0.125$ g/kg in updrafts, " *
                  raw"2.5× and 3× larger in still air, $w_0 = 5$ cm/s). Alternatives: Khairoutdinov & Kogan (2000) and the prescribed-$N_d$ timescale of Azimi (2023).",
    equations = [
        raw"S_{\mathrm{Kessler}} = \frac{q_{\mathrm{thr}}(w)}{\tau(w)} \left[\frac{1}{k} \ln\!\left(1 + \exp\!\left[k \left(\frac{q_l}{q_{\mathrm{thr}}(w)} - 1 + c\right)\right]\right) - c\right], \qquad c = -\frac{\ln(1 - e^{-k})}{k}",
        raw"\tau(w) = \tau_s + (\tau - \tau_s)\, f(w), \qquad q_{\mathrm{thr}}(w) = q_s + (q_{\mathrm{thr}} - q_s)\, f(w), \qquad f(w) = \frac{w_+^2}{w_+^2 + w_0^2}, \qquad w_+ = \max(w, 0)",
        raw"S_{\mathrm{KK2000}} = 1350 \left(\frac{N_d}{10^6\ \mathrm{m^{-3}}}\right)^{-1.79} q_l^{2.47} \left(\frac{\rho}{1\ \mathrm{kg\,m^{-3}}}\right)^{-1.47}\ \mathrm{s^{-1}}",
        raw"S_{\mathrm{Azimi}} = \frac{q_l}{\tau\, N_d / (10^8\ \mathrm{m^{-3}})}",
    ],
    source = "CloudMicrophysics.jl v0.51.1 src/Microphysics1M.jl (`conv_q_lcl_to_q_rai` for Kessler1M, KK2000Autoconversion, PrescribedNd; " *
             "`rain_autoconversion_timescale`, `rain_autoconversion_threshold`), src/Common.jl (`logistic_function_integral`, `KK2000_autoconversion`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:q_lcl, "q_l", "Cloud liquid specific content", NoUnits, 1.0e-3, (0.0, 3.0e-3); display = u"g/kg", kind = :driver),
        inp(:w, "w", "Vertical velocity", u"m/s", 0.0, (-0.5, 2.0); kind = :driver),
        inp(:N_d, "N_d", "Cloud droplet number concentration", u"m^-3", 1.0e8, (1.0e7, 1.0e9); display = u"cm^-3", kind = :driver, log = true),
        inp(:rho, "ρ", "Air density", u"kg/m^3", 1.0, (0.3, 1.3)),
        inp(:tau_acnv, "τ", "Autoconversion timescale (convective)", u"s", 1200.0, (100.0, 1.0e4); display = u"minute", log = true),
        inp(:q_thr, "q_thr", "Autoconversion threshold (convective)", NoUnits, 1.25e-4, (0.0, 2.0e-3); display = u"g/kg"),
        inp(:k_thr, "k", "Threshold transition steepness", NoUnits, 10.0, (1.0, 50.0)),
        inp(:tau_strat_scale, "τ_s/τ", "Stratiform-to-convective timescale ratio", NoUnits, 2.5, (0.2, 10.0); log = true),
        inp(:q_thr_strat_scale, "q_s/q_thr", "Stratiform-to-convective threshold ratio", NoUnits, 3.0, (0.2, 5.0)),
        inp(:w_0, "w₀", "Blending velocity scale", u"m/s", 0.05, (0.01, 2.0); log = true),
    ],
    outputs = [
        out(:S_kessler, "S_Kessler", "Kessler autoconversion rate", u"s^-1"; display = u"g/kg/hr"),
        out(:S_kk2000, "S_KK2000", "KK2000 autoconversion rate", u"s^-1"; display = u"g/kg/hr"),
        out(:S_azimi, "S_Azimi", "Prescribed-N_d (Azimi 2023) autoconversion rate", u"s^-1"; display = u"g/kg/hr"),
        out(:tau_eff, "τ(w)", "Kessler effective timescale", u"s"; display = u"minute"),
        out(:q_thr_eff, "q_thr(w)", "Kessler effective threshold", NoUnits; display = u"g/kg"),
    ],
    f = atmos_rain_autoconversion,
)

const _ATM_MODEL_RAIN_ACCRETION = ParamModel(
    key = "atmos_rain_accretion",
    domain = :atmos,
    label = "Accretion of cloud liquid by rain",
    description = raw"Collection of cloud droplets by falling rain. 1-moment (ClimaAtmos default): continuous collection over a Marshall–Palmer " *
                  raw"drop-size distribution $n(r) = n_0\, e^{-r/\lambda^{-1}}$ with power-law cross-section and fall speed " *
                  raw"($r_0 = 1$ mm, $\rho_w = 1000\ \mathrm{kg\,m^{-3}}$, $C_d = 0.55$); zero unless both $q_l$ and $q_r$ are positive. " *
                  raw"Alternative: Khairoutdinov & Kogan (2000).",
    equations = [
        raw"S_{\mathrm{acc}} = q_l\, E\, n_0\, a_0\, v_0\, \lambda^{-1}\, \Gamma(a_e + v_e + 1) \left(\frac{\lambda^{-1}}{r_0}\right)^{a_e + v_e}, \qquad a_0 = \pi r_0^2, \quad a_e = 2, \quad v_e = \frac{1}{2}",
        raw"\lambda^{-1} = \left(\frac{\rho\, q_r}{8 \pi \rho_w\, n_0}\right)^{1/4}, \qquad v_0 = \sqrt{\frac{8\, g\, r_0}{3\, C_d} \left(\frac{\rho_w}{\rho} - 1\right)}, \qquad \bar D = 2 \lambda^{-1}",
        raw"S_{\mathrm{KK2000}} = 67\, (q_l\, q_r)^{1.15} \left(\frac{\rho}{1\ \mathrm{kg\,m^{-3}}}\right)^{-1.3}\ \mathrm{s^{-1}}",
    ],
    source = "CloudMicrophysics.jl v0.51.1 src/Microphysics1M.jl (`accretion(::CloudLiquidRainAccretion, …)`, `lambda_inverse`, `get_v0`, " *
             "`accretion(::KK2000Accretion, …)`), src/Common.jl (`KK2000_accretion`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:q_lcl, "q_l", "Cloud liquid specific content", NoUnits, 5.0e-4, (0.0, 3.0e-3); display = u"g/kg", kind = :driver),
        inp(:q_rai, "q_r", "Rain specific content", NoUnits, 5.0e-4, (0.0, 5.0e-3); display = u"g/kg", kind = :driver),
        inp(:rho, "ρ", "Air density", u"kg/m^3", 1.0, (0.3, 1.3)),
        inp(:E_col, "E", "Cloud–rain collision efficiency", NoUnits, 0.8, (0.1, 1.0)),
        inp(:n0, "n₀", "Rain size-distribution intercept", u"m^-4", 1.6e7, (1.0e6, 1.0e8); log = true),
    ],
    outputs = [
        out(:S_accr, "S_acc", "1-moment accretion rate", u"s^-1"; display = u"g/kg/hr"),
        out(:S_kk2000, "S_KK2000", "KK2000 accretion rate", u"s^-1"; display = u"g/kg/hr"),
        out(:D_mean, "D̄", "Mean rain drop diameter (2λ⁻¹)", u"m"; display = u"mm"),
    ],
    f = atmos_rain_accretion,
)

const _ATM_MODEL_RAIN_EVAPORATION = ParamModel(
    key = "atmos_rain_evaporation",
    domain = :atmos,
    label = "Rain evaporation (1-moment)",
    description = raw"Evaporation of rain in subsaturated air (ClimaAtmos default), integrated over the Marshall–Palmer distribution with a ventilation factor " *
                  raw"(Seifert & Beheng 2006); $\lambda^{-1}$ and $v_0$ as for accretion, $v_e = 1/2$, $K = 0.024\ \mathrm{W\,m^{-1}\,K^{-1}}$, " *
                  raw"$D_v = 2.26 \times 10^{-5}\ \mathrm{m^2\,s^{-1}}$, $\nu = 1.6 \times 10^{-5}\ \mathrm{m^2\,s^{-1}}$, $L_v = L_{v0} + (c_{pv} - c_{pl})(T - T_0)$. Negative = rain lost to vapour.",
    equations = [
        raw"S_{\mathrm{evap}} = \frac{4 \pi n_0}{\rho}\, S\, G\, \lambda^{-2} \left[a_v + b_v\, \mathrm{Sc}^{1/3} \left(\frac{\lambda^{-1}}{r_0}\right)^{v_e/2} \sqrt{\frac{2\, v_0\, \lambda^{-1}}{\nu}}\ \Gamma\!\left(\frac{v_e + 5}{2}\right)\right] \quad (S < 0)",
        raw"S = \mathrm{RH} - 1, \qquad G = \left[\frac{L_v}{K T} \left(\frac{L_v}{R_v T} - 1\right) + \frac{R_v T}{D_v\, e^*_l(T)}\right]^{-1}, \qquad \mathrm{Sc} = \frac{\nu}{D_v}",
        raw"\lambda^{-1} = \left(\frac{\rho\, q_r}{8 \pi \rho_w\, n_0}\right)^{1/4}, \qquad v_0 = \sqrt{\frac{8\, g\, r_0}{3\, C_d} \left(\frac{\rho_w}{\rho} - 1\right)}",
    ],
    source = "CloudMicrophysics.jl v0.51.1 src/Microphysics1M.jl (`conv_q_rai_to_q_vap(::RainEvaporation, …)`), src/Common.jl (`G_func_liquid`), " *
             "src/ThermodynamicsInterface.jl (`supersaturation_over_liquid`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:RH, "RH", "Relative humidity over liquid", NoUnits, 0.7, (0.0, 1.0); display = u"percent", kind = :driver),
        inp(:q_rai, "q_r", "Rain specific content", NoUnits, 1.0e-3, (0.0, 5.0e-3); display = u"g/kg", kind = :driver),
        inp(:T, "T", "Air temperature", u"K", 288.15, (250.0, 310.0); display = u"°C"),
        inp(:rho, "ρ", "Air density", u"kg/m^3", 1.0, (0.3, 1.3)),
        inp(:n0, "n₀", "Rain size-distribution intercept", u"m^-4", 1.6e7, (1.0e6, 1.0e8); log = true),
        inp(:a_vent, "a_v", "Ventilation coefficient a", NoUnits, 1.5, (0.5, 3.0)),
        inp(:b_vent, "b_v", "Ventilation coefficient b", NoUnits, 0.53, (0.1, 1.0)),
    ],
    outputs = [
        out(:S_evap, "S_evap", "Rain evaporation rate (≤ 0)", u"s^-1"; display = u"g/kg/hr"),
        out(:S, "S", "Supersaturation over liquid", NoUnits; display = u"percent"),
        out(:G, "G", "Diffusional growth factor G", u"kg/m/s"),
    ],
    f = atmos_rain_evaporation,
)

const _ATM_MODEL_RAIN_VELOCITY = ParamModel(
    key = "atmos_rain_velocity",
    domain = :atmos,
    label = "Rain terminal velocity (Chen 2022, power law)",
    description = raw"Mass-weighted fall speed of rain over the Marshall–Palmer distribution ($\bar D = 2\lambda^{-1}$). Chen et al. (2022) (ClimaAtmos default): " *
                  raw"the single-drop speed $v(D) = \sum_i a_i D^{b_i} e^{-c_i D}$ (three terms; density-dependent coefficients built from $\hat a_i$, $\hat b_i$, $c_i$ of Table B1; $D$ and $\bar D$ in mm in these formulas) " *
                  raw"integrated over the distribution, then smoothly capped at $v_{\mathrm{max}}$. Power law (Blk1M) for comparison; " *
                  raw"both evaluated at $\max(q_r, 10^{-8})$ as in ClimaAtmos.",
    equations = [
        raw"v_{\mathrm{Chen}} = \frac{w}{\sqrt{1 + (w/v_{\mathrm{max}})^2}}, \qquad w = \sum_{i=1}^{3} \frac{a_i\, \Gamma(b_i + 4)}{6\, \bar D^4\, (1/\bar D + c_i)^{b_i + 4}}",
        raw"a_{1,2} = \hat a_{1,2}\, e^{0.115 \rho}, \quad a_3 = \hat a_3\, e^{0.115 \rho} \rho^{-0.473}, \quad b_i = \hat b_i - 0.0385\, \rho, \qquad (\rho\ \text{in kg m}^{-3})",
        raw"v_{\mathrm{pow}} = v_0 \left(\frac{\lambda^{-1}}{r_0}\right)^{1/2} \frac{\Gamma(4.5)}{\Gamma(4)}, \qquad v_0 = \sqrt{\frac{8\, g\, r_0}{3\, C_d} \left(\frac{\rho_w}{\rho} - 1\right)}",
        raw"\lambda^{-1} = \left(\frac{\rho\, q_r}{8 \pi \rho_w\, n_0}\right)^{1/4}, \qquad \bar D = 2 \lambda^{-1}",
    ],
    source = "CloudMicrophysics.jl v0.51.1 src/Microphysics1M.jl (`terminal_velocity(::Rain, ::Chen2022VelTypeRain, …)`, " *
             "`terminal_velocity(::Rain, ::Blk1MVelTypeRain, …)`), src/Common.jl (`Chen2022_vel_coeffs`, `bounded_fall_speed`); " *
             "ClimaAtmos.jl src/parameterized_tendencies/microphysics/terminal_velocity_utils.jl",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:q_rai, "q_r", "Rain specific content", NoUnits, 1.0e-3, (1.0e-6, 5.0e-3); display = u"g/kg", kind = :driver, log = true),
        inp(:rho, "ρ", "Air density", u"kg/m^3", 1.0, (0.3, 1.3); kind = :driver),
        inp(:n0, "n₀", "Rain size-distribution intercept", u"m^-4", 1.6e7, (1.0e6, 1.0e8); log = true),
        inp(:v_max, "v_max", "Chen 2022 maximum fall speed", u"m/s", 10.0, (5.0, 20.0)),
        inp(:C_drag, "C_d", "Drop drag coefficient (power law)", NoUnits, 0.55, (0.3, 1.0)),
    ],
    outputs = [
        out(:v_chen, "v_Chen", "Chen 2022 mass-weighted fall speed", u"m/s"),
        out(:v_blk, "v_pow", "Power-law mass-weighted fall speed", u"m/s"),
        out(:D_mean, "D̄", "Mean rain drop diameter (2λ⁻¹)", u"m"; display = u"mm"),
    ],
    f = atmos_rain_velocity,
)

const _ATM_MODEL_0M_PRECIPITATION = ParamModel(
    key = "atmos_0m_precipitation",
    domain = :atmos,
    label = "0-moment precipitation removal",
    description = raw"Simplest microphysics: condensate above a threshold is removed as precipitation on a timescale $\tau$ (ClimaAtmos default 1200 s). " *
                  raw"ClimaAtmos uses the supersaturation form, with $q_{\mathrm{sat}}$ over the liquid–ice mixture ($e^*$ weighted by the liquid fraction $\lambda(T)$, linear from 233 K to 273.15 K); " *
                  raw"the fixed-threshold form is the alternative. (ClimaAtmos' time-step limiter is not included.)",
    equations = [
        raw"\left.\frac{dq}{dt}\right|_{S_0} = -\frac{\max(0,\ q_c - S_0\, q_{\mathrm{sat}})}{\tau}, \qquad q_{\mathrm{sat}} = \frac{e^*(T)}{\rho\, R_v T}",
        raw"\left.\frac{dq}{dt}\right|_{q_{c0}} = -\frac{\max(0,\ q_c - q_{c0})}{\tau}",
    ],
    source = "CloudMicrophysics.jl v0.51.1 src/Microphysics0M.jl (`remove_precipitation`); ClimaAtmos.jl " *
             "src/parameterized_tendencies/microphysics/microphysics_wrappers.jl (0M tendency, q_sat = TD.q_vap_saturation(T, ρ))",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:q_c, "q_c", "Cloud condensate (liquid + ice)", NoUnits, 1.0e-3, (0.0, 3.0e-3); display = u"g/kg", kind = :driver),
        inp(:T, "T", "Air temperature", u"K", 280.0, (220.0, 310.0); display = u"°C", kind = :driver),
        inp(:rho, "ρ", "Air density", u"kg/m^3", 1.0, (0.1, 1.3)),
        inp(:tau_precip, "τ", "Precipitation timescale", u"s", 1200.0, (100.0, 1.0e4); display = u"minute", log = true),
        inp(:S_0, "S₀", "Supersaturation threshold", NoUnits, 0.02, (0.0, 0.2); display = u"percent"),
        inp(:qc_0, "q_c0", "Condensate threshold", NoUnits, 5.0e-6, (0.0, 1.0e-3); display = u"g/kg"),
    ],
    outputs = [
        out(:dqdt_S0, "dq/dt (S₀)", "Precipitation removal, supersaturation threshold", u"s^-1"; display = u"g/kg/hr"),
        out(:dqdt_qc0, "dq/dt (q_c0)", "Precipitation removal, condensate threshold", u"s^-1"; display = u"g/kg/hr"),
        out(:q_sat, "q_sat", "Saturation specific humidity (liquid–ice ramp)", NoUnits; display = u"g/kg"),
        out(:q_c_thr, "S₀ q_sat", "Condensate threshold, supersaturation form", NoUnits; display = u"g/kg"),
    ],
    f = atmos_0m_precipitation,
)

const _ATM_MODEL_0M_EVAPORATION = ParamModel(
    key = "atmos_0m_evaporation",
    domain = :atmos,
    label = "0-moment precipitation evaporation (Kessler/IFS)",
    description = raw"Below-cloud evaporation of a precipitation flux $F$ (Kessler 1969, as in the IFS), with $q_{\mathrm{sat}}$ over liquid and the vapour " *
                  raw"$q_v$ set by the relative humidity RH; also the wet-bulb vapour deficit $\Delta q_{\mathrm{wb}}$ that ClimaAtmos uses to cap it, with $L_v = L_{v0} + (c_{pv} - c_{pl})(T - T_0)$. " *
                  raw"(Optional in ClimaAtmos: `precipitation_evaporation_0m`, off by default.)",
    equations = [
        raw"E = a_p\, k_E\, \max(0,\ \mathrm{RH}_c\, q_{\mathrm{sat}} - q_v) \left(\frac{\sqrt{p/p_s}\, F}{a_p\, \alpha_2}\right)^{\alpha_3}, \qquad q_v = \mathrm{RH}\, q_{\mathrm{sat}}, \qquad q_{\mathrm{sat}} = \frac{e^*_l(T)}{\rho\, R_v T}",
        raw"\Delta q_{\mathrm{wb}} = \frac{\max(0,\ \mathrm{RH}_c\, q_{\mathrm{sat}} - q_v)}{1 + \mathrm{RH}_c\, L_v^2\, q_{\mathrm{sat}} / (c_{pd}\, R_v\, T^2)}",
    ],
    source = "CloudMicrophysics.jl v0.51.1 src/Microphysics0M.jl (`evaporate_precipitation`); ClimaAtmos.jl " *
             "src/parameterized_tendencies/microphysics/microphysics_wrappers.jl (`wet_bulb_vapor_deficit`, `precipitation_evaporation_step`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:F, "F", "Precipitation flux", u"kg/m^2/s", 1.0e-4, (0.0, 1.0e-3); display = u"kg/m^2/d", kind = :driver),
        inp(:RH, "RH", "Relative humidity over liquid", NoUnits, 0.6, (0.0, 1.0); display = u"percent", kind = :driver),
        inp(:T, "T", "Air temperature", u"K", 288.15, (250.0, 310.0); display = u"°C"),
        inp(:rho, "ρ", "Air density", u"kg/m^3", 1.0, (0.3, 1.3)),
        inp(:p_over_ps, "p/p_s", "Pressure over surface pressure", NoUnits, 0.9, (0.1, 1.0)),
        inp(:k_E, "k_E", "Evaporation coefficient", u"s^-1", 1.36e-4, (1.0e-5, 1.0e-3); log = true),
        inp(:RH_c, "RH_c", "Critical relative humidity", NoUnits, 0.9, (0.5, 1.0); display = u"percent"),
        inp(:a_p, "a_p", "Precipitating area fraction", NoUnits, 0.3, (0.05, 1.0)),
        inp(:alpha_2, "α₂", "Flux scale", u"kg/m^2/s", 5.09e-3, (1.0e-3, 2.0e-2)),
        inp(:alpha_3, "α₃", "Flux exponent", NoUnits, 0.5777, (0.2, 1.0)),
    ],
    outputs = [
        out(:E_rain, "E", "Evaporation rate of precipitation", u"s^-1"; display = u"g/kg/hr"),
        out(:deficit, "RH_c q_sat − q_v", "Vapour deficit (clipped at 0)", NoUnits; display = u"g/kg"),
        out(:dq_wb, "Δq_wb", "Wet-bulb vapour deficit (evaporation cap)", NoUnits; display = u"g/kg"),
    ],
    f = atmos_0m_evaporation,
)

const _ATM_MODEL_SMAGORINSKY_LES = ParamModel(
    key = "atmos_smagorinsky_les",
    domain = :atmos,
    label = "Smagorinsky–Lilly LES eddy viscosity",
    description = raw"Subgrid eddy viscosity and diffusivity of ClimaAtmos' Smagorinsky–Lilly LES closure, with the Lilly stability factor $f_b$ in the vertical. " *
                  raw"$|S|_h$, $|S|_v$ are the norms $\sqrt{2 S_{ij} S_{ij}}$ of the strain-rate tensor projected on the horizontal (u, v) and vertical (w) axes; " *
                  raw"the vertical projection keeps only $S_{ww}$, so $|S|_v = \sqrt{2}\, |\partial w/\partial z|$ (not the vertical shear of the horizontal wind).",
    equations = [
        raw"\nu_h = (c_s\, \Delta x)^2\, |S|_h, \qquad \nu_v = L_v^2\, |S|_v, \qquad L_v = c_s\, \Delta z\, f_b, \qquad D_h = \frac{\nu_h}{\mathrm{Pr}_t}, \quad D_v = \frac{\nu_v}{\mathrm{Pr}_t}",
        raw"f_b = \begin{cases} \max\!\left(0,\ 1 - \mathrm{Ri}/\mathrm{Pr}_t\right)^{1/4}, & \mathrm{Ri} > 0 \\ 1, & \mathrm{Ri} \le 0 \end{cases} \qquad \mathrm{Ri} = \frac{N^2}{|S|_v^2}",
    ],
    source = "ClimaAtmos.jl src/parameterized_tendencies/les_sgs_models/smagorinsky_lilly.jl " *
             "(`set_smagorinsky_lilly_precomputed_quantities!`, `lilly_stratification_correction`)",
    provenance = _ATM_PROVENANCE_REREAD,
    inputs = [
        inp(:S_v, "|S|_v", "Vertical strain-rate norm √2|∂w/∂z|", u"s^-1", 0.01, (1.0e-4, 0.1); kind = :driver, log = true),
        inp(:N2, "N²", "Squared buoyancy frequency", u"s^-2", 1.0e-5, (-2.0e-4, 4.0e-4); kind = :driver),
        inp(:S_h, "|S|_h", "Horizontal strain-rate norm (u, v block)", u"s^-1", 0.01, (1.0e-4, 0.1); log = true),
        inp(:dz, "Δz", "Vertical grid spacing", u"m", 10.0, (1.0, 100.0); log = true),
        inp(:dx, "Δx", "Horizontal grid spacing", u"m", 50.0, (1.0, 1000.0); log = true),
        inp(:c_smag, "c_s", "Smagorinsky coefficient", NoUnits, 0.2, (0.05, 0.4)),
        inp(:Pr_t, "Pr_t", "Turbulent Prandtl number (neutral)", NoUnits, 0.74, (0.3, 1.5)),
    ],
    outputs = [
        out(:nu_v, "ν_v", "Vertical eddy viscosity", u"m^2/s"),
        out(:nu_h, "ν_h", "Horizontal eddy viscosity", u"m^2/s"),
        out(:D_v, "D_v", "Vertical eddy diffusivity", u"m^2/s"),
        out(:D_h, "D_h", "Horizontal eddy diffusivity", u"m^2/s"),
        out(:f_b, "f_b", "Lilly stratification factor", NoUnits),
        out(:Ri, "Ri", "Richardson number N²/|S|_v²", NoUnits),
        out(:L_v, "L_v", "Vertical mixing length c_s Δz f_b", u"m"),
    ],
    f = atmos_smagorinsky_les,
)

const _ATM_MODEL_EDMF_MIXING_LENGTH = ParamModel(
    key = "atmos_edmf_mixing_length",
    domain = :atmos,
    label = "EDMF TKE mixing length and eddy diffusivity",
    description = raw"Mixing length of ClimaAtmos' EDMF/TKE closure (modified Lopez-Gomez et al. 2020): a smooth minimum of a wall scale $l_W$, " *
                  raw"a TKE production–dissipation scale $l_{\mathrm{TKE}}$ and a static-stability scale $l_N$ ($= z$ if $N^2 \le 0$ or $e = 0$), capped by $z$ and the filter scale $\Delta_f$; $\tau_\varepsilon = 600$ s where $|\partial u/\partial z|^2 \le N^2/\mathrm{Pr}_t$. " *
                  raw"$\operatorname{smin}$ is the Lamb smooth minimum, a mean weighted by $\exp[-(l_i - l_{\mathrm{min}})/\lambda_0]$ with $\lambda_0 = \max(0.1\, l_{\mathrm{min}}/W(2/e),\ 1.5\ \mathrm{m})$ ($1/W(2/e) \approx 2.16$, $W$ the Lambert function); " *
                  raw"$\varphi_m$ is the Gryanik/Businger function ($a_m = 5$, $b_m = 0.3$; see Monin–Obukhov), $\kappa = 0.4$, $l_\infty = 200$ m, $\mathrm{Ri}_c = 0.25$, and $\mathrm{Pr}_t(\mathrm{Ri})$ is from Li et al. (2015) " *
                  raw"with $\mathrm{Pr}_0 = 0.74$, $\omega = 53/13 \approx 4.077$, $\mathrm{Pr}_{\mathrm{max}} = 100$.",
    equations = [
        raw"l = \min\!\left[\operatorname{smin}(l_W,\ l_{\mathrm{TKE}},\ l_N),\ z,\ \Delta_f\right], \qquad K_u = c_m\, l \sqrt{e}, \qquad K_h = \frac{K_u}{\mathrm{Pr}_t}",
        raw"l_W = \frac{\kappa\, z\, u_\star}{c_m \sqrt{e_s}\ \varphi_m(z/L)}, \qquad l_N = \min\!\left(\frac{\sqrt{c_b\, e}}{N},\ z\right), \qquad l_{\mathrm{TKE}} = l_\infty \sqrt{x}\, (1 + x) \exp(-x)",
        raw"x = \frac{e\, \tau_\varepsilon^2}{l_\infty^2}, \qquad \tau_\varepsilon = \min\!\left[600\ \mathrm{s},\ 1.05 \sqrt{\frac{c_d}{c_m\, (|\partial u/\partial z|^2 - N^2/\mathrm{Pr}_t)}}\right], \qquad c_d = \frac{c_m\, c_b}{\mathrm{Ri}_c}",
        raw"\mathrm{Pr}_t = \min\!\left[\frac{X + \sqrt{\max(0,\ X^2 - 4\, \mathrm{Pr}_0\, \mathrm{Ri})}}{2},\ \mathrm{Pr}_{\mathrm{max}}\right], \qquad X = \mathrm{Pr}_0 + \omega\, \mathrm{Ri}, \qquad \mathrm{Ri} = \frac{N^2}{|\partial u/\partial z|^2}",
    ],
    source = "ClimaAtmos.jl src/prognostic_equations/eddy_diffusion_closures.jl (`mixing_length_lopez_gomez_2020`, `lamb_smooth_minimum`, " *
             "`turbulent_prandtl_number`, `tke_dissipation_coefficient`, `eddy_viscosity`, `eddy_diffusivity`); SurfaceFluxes.jl v1.7.0 Gryanik φ_m",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:tke, "e", "Turbulent kinetic energy", u"m^2/s^2", 0.5, (0.0, 5.0); kind = :driver),
        inp(:N2, "N²", "Squared buoyancy frequency", u"s^-2", 1.0e-4, (-4.0e-4, 4.0e-4); kind = :driver),
        inp(:shear, "|∂u/∂z|", "Vertical wind shear", u"s^-1", 0.01, (0.0, 0.05)),
        inp(:z, "z", "Height above the surface", u"m", 100.0, (1.0, 3000.0); log = true),
        inp(:ustar, "u★", "Friction velocity", u"m/s", 0.3, (0.01, 1.0)),
        inp(:sfc_tke, "e_s", "TKE at the first level", u"m^2/s^2", 1.0, (0.01, 5.0)),
        inp(:inv_L, "1/L", "Inverse Obukhov length", u"m^-1", 0.0, (-0.05, 0.05)),
        inp(:Delta_f, "Δ_f", "Resolvability filter scale max(Δx, Δz)", u"m", 1.0e4, (10.0, 1.0e5); display = u"km", log = true),
        inp(:c_m, "c_m", "Eddy-viscosity coefficient", NoUnits, 0.14, (0.05, 0.5)),
        inp(:c_b, "c_b", "Static-stability coefficient", NoUnits, 0.4, (0.1, 1.0)),
    ],
    outputs = [
        out(:l_mix, "l", "Mixing length", u"m"),
        out(:l_W, "l_W", "Wall (surface-layer) scale", u"m"),
        out(:l_TKE, "l_TKE", "TKE production–dissipation scale", u"m"),
        out(:l_N, "l_N", "Static-stability scale", u"m"),
        out(:K_u, "K_u", "Eddy viscosity", u"m^2/s"),
        out(:K_h, "K_h", "Eddy diffusivity", u"m^2/s"),
        out(:Pr_t, "Pr_t", "Turbulent Prandtl number", NoUnits),
        out(:Ri, "Ri", "Gradient Richardson number", NoUnits),
    ],
    f = atmos_edmf_mixing_length,
)

const _ATM_MODEL_PRANDTL_SMAGORINSKY = ParamModel(
    key = "atmos_prandtl_smagorinsky",
    domain = :atmos,
    label = "Turbulent Prandtl number and Smagorinsky length",
    description = raw"Turbulent Prandtl number as a function of the gradient Richardson number (Li et al. 2015), capped at $\mathrm{Pr}_{\mathrm{max}}$; " *
                  raw"and the grid-mean Smagorinsky–Lilly mixing length used by ClimaAtmos without EDMF (e.g. for cloud-fraction variance).",
    equations = [
        raw"\mathrm{Pr}_t = \min\!\left[\frac{X + \sqrt{\max(0,\ X^2 - 4\, \mathrm{Pr}_0\, \mathrm{Ri})}}{2},\ \mathrm{Pr}_{\mathrm{max}}\right], \qquad X = \mathrm{Pr}_0 + \omega\, \mathrm{Ri}",
        raw"\mathrm{Ri} = \frac{N^2}{|\partial u/\partial z|^2}, \qquad \mathrm{Ri}_f = \frac{\mathrm{Ri}}{\mathrm{Pr}_t}",
        raw"l = \begin{cases} c_s\, \Delta z\, \max\!\left(0,\ 1 - \mathrm{Ri}/\mathrm{Pr}_t\right)^{1/4}, & N^2 > 0 \\ c_s\, \Delta z, & N^2 \le 0 \end{cases}",
    ],
    source = "ClimaAtmos.jl src/prognostic_equations/eddy_diffusion_closures.jl (`turbulent_prandtl_number`, `gradient_richardson_number`), " *
             "src/prognostic_equations/gm_sgs_closures.jl (`smagorinsky_lilly_length`, `compute_gm_mixing_length`)",
    provenance = _ATM_PROVENANCE,
    inputs = [
        inp(:shear, "|∂u/∂z|", "Vertical wind shear", u"s^-1", 0.01, (1.0e-4, 0.05); kind = :driver, log = true),
        inp(:N2, "N²", "Squared buoyancy frequency", u"s^-2", 2.0e-5, (-2.0e-4, 2.0e-4); kind = :driver),
        inp(:dz, "Δz", "Vertical grid spacing", u"m", 100.0, (5.0, 1000.0); log = true),
        inp(:c_smag, "c_s", "Smagorinsky coefficient", NoUnits, 0.2, (0.05, 0.4)),
        inp(:Pr_0, "Pr₀", "Neutral turbulent Prandtl number", NoUnits, 0.74, (0.3, 1.5)),
        inp(:omega_pr, "ω", "Prandtl number scale coefficient", NoUnits, 4.076923076923077, (0.0, 10.0)),
        inp(:Pr_max, "Pr_max", "Maximum Prandtl number", NoUnits, 100.0, (1.0, 1000.0); log = true),
    ],
    outputs = [
        out(:Pr_t, "Pr_t", "Turbulent Prandtl number", NoUnits),
        out(:Ri, "Ri", "Gradient Richardson number", NoUnits),
        out(:Ri_f, "Ri_f", "Flux Richardson number Ri/Pr_t", NoUnits),
        out(:l_SL, "l", "Grid-mean Smagorinsky–Lilly mixing length", u"m"),
    ],
    f = atmos_prandtl_smagorinsky,
)

# =============================================================================
# Registry
# =============================================================================
const ATMOS_MODELS = [
    _ATM_MODEL_MOIST_THERMO,
    _ATM_MODEL_LIQUID_FRACTION,
    _ATM_MODEL_HELD_SUAREZ,
    _ATM_MODEL_INSOLATION,
    _ATM_MODEL_MO_TRANSFER,
    _ATM_MODEL_BULK_FLUXES,
    _ATM_MODEL_COARE_ROUGHNESS,
    _ATM_MODEL_RAIN_AUTOCONVERSION,
    _ATM_MODEL_RAIN_ACCRETION,
    _ATM_MODEL_RAIN_EVAPORATION,
    _ATM_MODEL_RAIN_VELOCITY,
    _ATM_MODEL_0M_PRECIPITATION,
    _ATM_MODEL_0M_EVAPORATION,
    _ATM_MODEL_SMAGORINSKY_LES,
    _ATM_MODEL_EDMF_MIXING_LENGTH,
    _ATM_MODEL_PRANDTL_SMAGORINSKY,
]
