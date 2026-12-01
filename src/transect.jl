# ─── Transect (click-and-drag on a map) ──────────────────────────────────────
# Dragging on the main or bias map draws a line; on release the right-hand
# column swaps the time series + vertical profile for a single "transect"
# figure: a distance × height/depth heatmap of the variable along the line (or,
# for 2D variables, the value along the line, with the observation overlaid
# when one is registered). It follows the time slider, so ▶ animates it. A
# plain click on a map returns to the point view (time series + profile).
#
# Sampling is nearest-neighbour on the model grid along the straight lon/lat
# segment between the endpoints — straight on the equirectangular maps, so the
# sampled points sit exactly under the drawn line.

const TRANSECT_MAX_POINTS = 400
const EARTH_RADIUS_KM = 6371.0

mutable struct TransectState
    active::Observable{Bool}
    # The drawn line, as lon/lat points (empty when nothing is drawn).
    line::Observable{Vector{Point2f}}
    drag_start::Union{Nothing, Tuple{Float64, Float64}}
    endpoints::Union{Nothing, NTuple{4, Float64}}  # (lon1, lat1, lon2, lat2)
    # Sampled data for the active variable/aggregation:
    distance::Vector{Float64}          # km along the line
    zs::Vector{Float64}                # height/depth levels (sorted ascending)
    sim::Array{Float64, 3}             # (point, level, time); level = 1 for 2D
    obs::Union{Nothing, Matrix{Float64}}  # (point, time) for 2D vars with obs
    # Figure
    fig::Any
    ax::Any
    title::Observable{String}
    colorbar::Any
    colorbar_label::Observable{String}
    colorrange::Observable{Tuple{Float64, Float64}}
    heatmap::Any
    # Data the transect plots are bound to (fresh Observables per refresh,
    # since the plots are rebuilt whenever the sampled shape changes).
    heatmap_values::Observable{Matrix{Float64}}
    sim_points::Observable{Vector{Point2f}}
    obs_points::Observable{Vector{Point2f}}
    sim_line::Any
    obs_line::Any
    height_line::Any
    legend::Any
end

# Great-circle distance (km) between two lon/lat points.
function haversine_km(lon1, lat1, lon2, lat2)
    φ1, φ2 = deg2rad(lat1), deg2rad(lat2)
    dφ, dλ = φ2 - φ1, deg2rad(lon2 - lon1)
    a = sin(dφ / 2)^2 + cos(φ1) * cos(φ2) * sin(dλ / 2)^2
    return 2 * EARTH_RADIUS_KM * asin(min(1.0, sqrt(a)))
end

_grid_step(v) = length(v) > 1 ? abs(Float64(v[2]) - Float64(v[1])) : 1.0

"""
    transect_points(lon1, lat1, lon2, lat2, lon_grid, lat_grid; max_points)

Sample the straight lon/lat segment between two points at about twice the grid
resolution (at least 2, at most `max_points` samples). Returns
`(lons, lats, distance_km)`, the distance being cumulative along the segment.
"""
function transect_points(lon1, lat1, lon2, lat2, lon_grid, lat_grid; max_points = TRANSECT_MAX_POINTS)
    cells = max(abs(lon2 - lon1) / _grid_step(lon_grid), abs(lat2 - lat1) / _grid_step(lat_grid))
    n = clamp(ceil(Int, 2 * cells) + 1, 2, max_points)
    lons = collect(range(Float64(lon1), Float64(lon2); length = n))
    lats = collect(range(Float64(lat1), Float64(lat2); length = n))
    dist = zeros(n)
    for i in 2:n
        dist[i] = dist[i - 1] + haversine_km(lons[i - 1], lats[i - 1], lons[i], lats[i])
    end
    return lons, lats, dist
end

# Index of the grid longitude nearest to `lon`, accounting for wrap-around
# (grids may run -180..180 or 0..360).
nearest_lon_index(lon_grid, lon) =
    argmin(abs.(mod.(Float64.(lon_grid) .- lon .+ 180, 360) .- 180))
nearest_index(grid, x) = argmin(abs.(Float64.(grid) .- x))

"""
    transect_values(var, lons, lats) -> (zs, values)

Nearest-neighbour values of `var` along the sampled points. `values` is a
`(point, level, time)` array (level dimension of length 1 for 2D variables);
`zs` holds the height/depth levels, sorted ascending (empty for 2D).
"""
function transect_values(var, lons, lats)
    data = var.data
    d2i = var.dim2index
    lon_ax, lat_ax = d2i["lon"], d2i["lat"]
    t_ax = d2i["time"]
    zname = has_height(var) ? get_height_dim_name(var) : nothing
    z_ax = isnothing(zname) ? nothing : d2i[zname]
    zs = isnothing(zname) ? Float64[] : Float64.(var.dims[zname])
    nz, nt = max(1, length(zs)), size(data, t_ax)
    ilon = [nearest_lon_index(var.dims["lon"], x) for x in lons]
    ilat = [nearest_index(var.dims["lat"], y) for y in lats]
    out = Array{Float64, 3}(undef, length(lons), nz, nt)
    N = ndims(data)
    for p in eachindex(lons)
        inds = ntuple(i -> i == lon_ax ? ilon[p] : i == lat_ax ? ilat[p] : Colon(), N)
        sub = data[inds...]  # remaining dims, in original order: (z, time) / (time, z) / (time)
        if isnothing(z_ax)
            out[p, 1, :] .= vec(sub)
        elseif z_ax < t_ax
            out[p, :, :] .= sub
        else
            out[p, :, :] .= permutedims(sub)
        end
    end
    if !isempty(zs) && !issorted(zs)
        perm = sortperm(zs)
        zs = zs[perm]
        out = out[:, perm, :]
    end
    return zs, out
end

# Quantile limits over all finite values (stable across time, for animation).
function _transect_limits(values; low_q = 0.02, high_q = 0.98, pad = 0.0)
    data = filter(isfinite, vec(values))
    isempty(data) && return (0.0, 1.0)
    lo, hi = Statistics.quantile(data, low_q), Statistics.quantile(data, high_q)
    if lo == hi
        buffer = abs(lo) * 0.1 + 0.1
        return (lo - buffer, hi + buffer)
    end
    p = (hi - lo) * pad
    return (lo - p, hi + p)
end

# ─── Figure ──────────────────────────────────────────────────────────────────
function create_transect_figure(bg_color, current_height)
    fig = Figure(size = (800, 1140), backgroundcolor = bg_color, figure_padding = 0)
    title = Observable("Transect")
    ax = Axis(
        fig[1, 1];
        title = title, xlabel = "Distance along transect [km]",
        xlabelsize = 16, ylabelsize = 16,
        xticklabelsize = 14, yticklabelsize = 14, titlesize = 18,
    )
    deactivate_interaction!(ax, :scrollzoom)
    colorrange = Observable((0.0, 1.0))
    colorbar_label = Observable("")
    colorbar = Colorbar(
        fig[1, 2]; colormap = :thermal, limits = colorrange,
        label = colorbar_label, labelsize = 16, ticklabelsize = 14,
    )
    height_line = hlines!(ax, current_height; color = (:grey, 0.7), linewidth = 2, visible = false)
    return fig, ax, title, colorbar, colorbar_label, colorrange, height_line
end

function TransectState(bg_color, current_height)
    fig, ax, title, colorbar, colorbar_label, colorrange, height_line =
        create_transect_figure(bg_color, current_height)
    return TransectState(
        Observable(false), Observable(Point2f[]), nothing, nothing,
        Float64[], Float64[], zeros(0, 1, 0), nothing,
        fig, ax, title, colorbar, colorbar_label, colorrange,
        nothing, Observable(zeros(0, 0)), Observable(Point2f[]), Observable(Point2f[]),
        nothing, nothing, height_line, nothing,
    )
end

# Draw the transect line on a map axis (lon/lat points; GeoAxis projects them).
function add_transect_line!(ax, line::Observable)
    lines!(ax, line; color = :white, linewidth = 4)
    return lines!(ax, line; color = :red, linewidth = 2, linestyle = :dash)
end

function transect_title_string(var, endpoints, dates_array, t, level)
    lon1, lat1, lon2, lat2 = endpoints
    fmt(x) = round(x, digits = 1)
    return string(
        clean_long_name(ClimaAnalysis.long_name(var)), " — Transect\n",
        "(", fmt(lon1), "°, ", fmt(lat1), "°) → (", fmt(lon2), "°, ", fmt(lat2), "°), ",
        format_date_for_level(dates_array[clamp(t, 1, length(dates_array))], level),
    )
end

function _clear_transect_plots!(tr::TransectState)
    for name in (:heatmap, :sim_line, :obs_line, :legend)
        p = getfield(tr, name)
        isnothing(p) && continue
        name === :legend ? delete!(p) : delete!(tr.ax, p)
        setfield!(tr, name, nothing)
    end
end

# The colorbar only applies to the 3D heatmap; collapse its column for 2D lines.
function _show_colorbar!(tr::TransectState, show::Bool)
    tr.colorbar.blockscene.visible[] = show
    colsize!(tr.fig.layout, 2, show ? Auto() : Fixed(0))
    colgap!(tr.fig.layout, show ? 10 : 0)
end

_line_points(x, y) = Point2f.(x, y)

# Index of the current frame into the transect arrays (clamped).
_transect_t(tr::TransectState, t) = clamp(t, 1, size(tr.sim, 3))

# (Re)sample the transect for the active variable / aggregation and rebuild
# its plots. Cheap (nearest-neighbour indexing), so it runs on every variable,
# reduction, period or aggregation switch while the transect view is active.
function refresh_transect!(state::AppState)
    tr = state.transect
    (tr.active[] && !isnothing(tr.endpoints)) || return
    sim_agg = state.sim_agg[]
    lon1, lat1, lon2, lat2 = tr.endpoints
    lons, lats, dist = transect_points(lon1, lat1, lon2, lat2, sim_agg.dims["lon"], sim_agg.dims["lat"])
    zs, values = transect_values(sim_agg, lons, lats)
    tr.distance, tr.zs, tr.sim = dist, zs, values
    nt = size(values, 3)
    obs_agg = state.obs_agg[]
    tr.obs = if isempty(zs) && !isnothing(obs_agg)
        try
            _, ov = transect_values(obs_agg, lons, lats)
            o = fill(NaN, length(lons), nt)
            m = min(nt, size(ov, 3))
            o[:, 1:m] .= ov[:, 1, 1:m]
            o
        catch e
            @debug "obs transect failed" exception = (e, catch_backtrace())
            nothing
        end
    else
        nothing
    end

    _clear_transect_plots!(tr)
    var = state.var[]
    units_label = string(ClimaAnalysis.short_name(var), " [", ClimaAnalysis.units(var), "]")
    t = _transect_t(tr, state.time_selected[])
    is_dark = state.dark_mode[]
    line_color = is_dark ? :white : :black
    ax = tr.ax
    if isempty(zs)
        _show_colorbar!(tr, false)
        tr.height_line.visible = false
        ax.ylabel = units_label
        tr.sim_points = Observable(_line_points(dist, values[:, 1, t]))
        tr.sim_line = lines!(ax, tr.sim_points; color = line_color, linewidth = 2)
        ylo, yhi = _transect_limits(values; low_q = 0.0, high_q = 1.0, pad = 0.05)
        if !isnothing(tr.obs)
            tr.obs_points = Observable(_line_points(dist, tr.obs[:, t]))
            tr.obs_line = lines!(ax, tr.obs_points; color = :orange, linewidth = 2)
            olo, ohi = _transect_limits(tr.obs; low_q = 0.0, high_q = 1.0, pad = 0.05)
            any(isfinite, tr.obs) && ((ylo, yhi) = (min(ylo, olo), max(yhi, ohi)))
            tr.legend = axislegend(
                ax, [tr.sim_line, tr.obs_line], ["model", state.obs_name[]];
                position = :rt, framevisible = false, labelsize = 12, padding = (4, 4, 2, 2),
            )
            tr.legend.labelcolor = line_color
        end
        limits!(ax, (first(dist), max(last(dist), first(dist) + 1e-6)), (ylo, yhi))
    else
        _show_colorbar!(tr, true)
        tr.height_line.visible = true
        ax.ylabel = all(<=(0), zs) ? "Depth [m]" : "Height [m]"
        tr.colorrange[] = _transect_limits(values)
        tr.colorbar_label[] = units_label
        tr.heatmap_values = Observable(values[:, :, t])
        tr.heatmap = heatmap!(
            ax, dist, zs, tr.heatmap_values;
            colormap = :thermal, colorrange = tr.colorrange,
            lowclip = :navy, highclip = :yellow, nan_color = (:grey, 0.3),
        )
        translate!(tr.heatmap, 0, 0, -10)  # keep the height marker on top
        limits!(ax, (first(dist), max(last(dist), first(dist) + 1e-6)), (first(zs), max(last(zs), first(zs) + 1e-6)))
    end
    tr.title[] = transect_title_string(var, tr.endpoints, state.dates_array, t, state.aggregation_level[])
    return
end

# Show frame `t` (time slider / animation).
function update_transect_time!(state::AppState, t)
    tr = state.transect
    tr.active[] || return
    isempty(tr.sim) && return
    ti = _transect_t(tr, t)
    if !isnothing(tr.heatmap)
        tr.heatmap_values[] = tr.sim[:, :, ti]
    end
    if !isnothing(tr.sim_line)
        tr.sim_points[] = _line_points(tr.distance, tr.sim[:, 1, ti])
    end
    if !isnothing(tr.obs_line) && !isnothing(tr.obs)
        tr.obs_points[] = _line_points(tr.distance, tr.obs[:, ti])
    end
    tr.title[] = transect_title_string(state.var[], tr.endpoints, state.dates_array, t, state.aggregation_level[])
    return
end

function start_transect!(state::AppState, lon1, lat1, lon2, lat2)
    tr = state.transect
    tr.endpoints = (lon1, lat1, lon2, lat2)
    tr.line[] = Point2f[(lon1, lat1), (lon2, lat2)]
    tr.active[] = true
    refresh_transect!(state)
end

function exit_transect!(state::AppState)
    tr = state.transect
    tr.drag_start = nothing
    isempty(tr.line[]) || (tr.line[] = Point2f[])
    tr.active[] || return
    tr.active[] = false
    tr.endpoints = nothing
    tr.line[] = Point2f[]
    _clear_transect_plots!(tr)
    tr.sim = zeros(0, 1, 0)
    tr.obs = nothing
end

# ─── Dark mode ───────────────────────────────────────────────────────────────
function style_transect!(tr::TransectState, is_dark)
    bg_color, text_color = is_dark ? (:black, :white) : (:white, :black)
    tr.fig.scene.backgroundcolor[] = is_dark ? RGBf(0, 0, 0) : RGBf(1, 1, 1)
    ax = tr.ax
    ax.backgroundcolor = bg_color
    for prop in (:titlecolor, :xlabelcolor, :ylabelcolor, :xticklabelcolor, :yticklabelcolor,
                 :xtickcolor, :ytickcolor, :leftspinecolor, :rightspinecolor,
                 :topspinecolor, :bottomspinecolor)
        setproperty!(ax, prop, text_color)
    end
    ax.xgridcolor = (text_color, 0.2)
    ax.ygridcolor = (text_color, 0.2)
    tr.colorbar.labelcolor = text_color
    tr.colorbar.ticklabelcolor = text_color
    tr.colorbar.tickcolor = text_color
    isnothing(tr.sim_line) || (tr.sim_line.color = text_color)
    isnothing(tr.legend) || (tr.legend.labelcolor = text_color)
end
