# The ParamViz selector app: pick a domain (land / atmosphere) and a
# parameterisation, choose which inputs go on the x and y axes and which output
# is the response z, choose display units, and move sliders for the other
# inputs. The page is rebuilt whenever a menu changes; slider moves only update
# the figure. Slider values are kept in SI so they survive axis and unit changes.

const _GRID = 41          # surface resolution along each axis
const _LINE = 121         # cross-section resolution
const _SLIDER_STEPS = 121 # positions per slider

const _FONT = "font-family: system-ui, -apple-system, 'Segoe UI', Roboto, sans-serif;"
const _CARD = "border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.25); padding: 10px 14px; margin: 6px; background: white;"
const _MUTED = "color: #555;"
const _LABEL = "font-weight: 600; margin-right: 6px;"

const _MENU_STYLE = Bonito.Styles(
    "font-size" => "0.95rem", "padding" => "4px 8px",
    "border-radius" => "4px", "cursor" => "pointer", "font-weight" => "400",
)
const _SMALL_MENU_STYLE = Bonito.Styles(
    "font-size" => "0.9rem", "padding" => "2px 6px", "min-width" => "4.5rem",
    "border-radius" => "4px", "cursor" => "pointer", "font-weight" => "400",
)
const _BUTTON_STYLE = Bonito.Styles(
    "font-size" => "0.9rem", "padding" => "3px 10px", "min-width" => "0",
    "font-weight" => "400",
)

# Math is LaTeX, typeset in the browser by KaTeX: `$…$` in a description is
# inline math, `equations` are display math. The KaTeX script is the one bundled
# with Bonito; its stylesheet comes from jsDelivr (same KaTeX version), because
# Bonito does not ship the KaTeX fonts and without them delimiters do not scale.
const _KATEX_CSS = Bonito.Asset("https://cdn.jsdelivr.net/npm/katex@0.16.9/dist/katex.min.css")

function _math(tex::AbstractString; display::Bool = false)
    elem = DOM.span()
    render = js"""
        const elem = $(elem);
        const source = $(Observable(String(tex))).value;
        $(Bonito.KaTeXJS).then(katex => {
            katex.default.render(source, elem, {displayMode: $(display), throwOnError: false});
        }).catch(e => { elem.textContent = source; });
    """
    return DOM.span(_KATEX_CSS, elem, render; class = "pv-math")
end

"Text with inline `\$…\$` math, as DOM nodes (plain text if the `\$` are unbalanced)."
function _rich_text(s::AbstractString)
    parts = split(s, '\$')
    iseven(length(parts)) && return [DOM.span(s)]
    return [isodd(i) ? DOM.span(p) : _math(p) for (i, p) in enumerate(parts) if !isempty(p)]
end

const _EQUATION_CSS = """
    .pv-equations .katex-display { margin: 0.35em 0; text-align: left; }
    .pv-equations .katex-display > .katex { text-align: left; }
    .pv-equations .katex { font-size: 1.12em; }
"""

function _equations_dom(equations)
    isempty(equations) && return DOM.span()
    return DOM.div(DOM.style(_EQUATION_CSS), (_math(e; display = true) for e in equations)...;
        class = "pv-equations", style = "margin: 6px 0 2px 0; overflow-x: auto;")
end

"""
Per-session state of the selector app. `units` maps a unit-menu title to the
chosen unit (absent = model default) and persists across models.
"""
mutable struct _ViewState
    model::Int
    ix::Int
    iy::Int
    iz::Int
    units::Dict{String, Any}
    values::Dict{Symbol, Float64}
end

function _ViewState(i::Int)
    st = _ViewState(i, 1, 2, 1, Dict{String, Any}(), Dict{Symbol, Float64}())
    _select_model!(st, i)
    return st
end

function _select_model!(st::_ViewState, i::Int)
    m = PARAM_MODELS[i]
    st.model = i
    st.ix, st.iy = default_axes(m)
    st.iz = 1
    st.values = Dict(v.key => v.default for v in m.inputs)
    return st
end

_models_in(domain::Symbol) = findall(m -> m.domain == domain, PARAM_MODELS)

_current_values(m::ParamModel, st::_ViewState) =
    NamedTuple{Tuple(v.key for v in m.inputs)}(Tuple(st.values[v.key] for v in m.inputs))

# SI grid along an input's range, linear or log-spaced.
_si_grid(v::PVar, n::Int) =
    v.log ? exp10.(range(log10(v.range[1]), log10(v.range[2]), n)) :
    collect(range(v.range[1], v.range[2], n))

"""
Map from an input's SI value to its coordinate on a plot axis: converted to the
display unit, then log10 if the input is log-scaled.
"""
struct _AxisMap
    a::Float64
    b::Float64
    log::Bool
end
_AxisMap(v::PVar, du) = _AxisMap(converter(v.unit, du)..., v.log)
(t::_AxisMap)(x) = (c = t.a * x + t.b; t.log ? (c > 0 ? log10(c) : NaN) : c)

function _axis_label(v::PVar, du; long = false)
    u = unit_label(du)
    name = long ? "$(v.name), $(v.symbol)" : v.symbol
    s = u == "–" ? name : "$name ($u)"
    return v.log ? "log₁₀ $s" : s
end

_out_label(o::POut, du; long = false) =
    (u = unit_label(du); n = long ? "$(o.name), $(o.symbol)" : o.symbol; u == "–" ? n : "$n ($u)")

function _zrange(vals...)
    lo, hi = Inf, -Inf
    for v in vals, x in v
        isfinite(x) || continue
        lo = min(lo, x)
        hi = max(hi, x)
    end
    isfinite(lo) || return (0.0, 1.0)
    if hi - lo <= 1e-12 * max(abs(lo), abs(hi), 1e-300)
        δ = abs(lo) > 0 ? 0.05 * abs(lo) : 1.0
        return (lo - δ, hi + δ)
    end
    pad = 0.04 * (hi - lo)
    return (lo - pad, hi + pad)
end

# ---------------------------------------------------------------------------
# Widgets
# ---------------------------------------------------------------------------

function _menu(labels, index, onselect; small = false)
    dd = Bonito.Dropdown(collect(String, labels); index, style = small ? _SMALL_MENU_STYLE : _MENU_STYLE)
    on(onselect, dd.option_index)
    return dd
end

function _labelled(label, widget)
    return DOM.div(
        DOM.span(label; style = _LABEL), widget;
        style = "display: inline-flex; align-items: center; margin: 2px 14px 2px 0;",
    )
end

"""
A slider for one input, showing its value in `du`. Calls `onchange(si_value)`.
"""
function _input_slider(v::PVar, du, current_si::Float64, onchange; tag = "")
    a, b = converter(v.unit, du)
    si = sort!(unique!(vcat(_si_grid(v, _SLIDER_STEPS), v.default)))
    vals = unique!(round.(a .* si .+ b; sigdigits = 3))
    issorted(vals) || sort!(vals)
    idx = argmin(abs.(vals .- (a * current_si + b)))
    s = Bonito.Slider(vals; value = vals[idx], style = "width: 100%;")
    on(s.value) do w
        onchange((w - b) / a)
    end
    u = unit_label(du)
    title = DOM.div(
        DOM.span(
            isempty(tag) ? "" : DOM.span(tag; style = "background: #e8eefc; color: #1d4ed8; border-radius: 4px; padding: 0 5px; margin-right: 6px; font-size: 0.8rem;"),
            v.name, ", ", DOM.span(v.symbol; style = "font-style: italic;"),
        ),
        DOM.span(map(fmt, s.value), u == "–" ? "" : " $u"; style = "font-variant-numeric: tabular-nums; white-space: nowrap; margin-left: 8px;");
        style = "display: flex; justify-content: space-between; font-size: 0.92rem;",
    )
    return DOM.div(title, s; style = "margin: 6px 0 10px 0;")
end

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------

"""
    _figure_panel(m, st, dus, duz) -> (fig, refresh!, readout, fit!)

Build the figure for model `m` with the axes and response in `st`. `dus` are
the display units of the inputs, `duz` that of the response. `refresh!(key)`
recomputes what depends on input `key` (or everything if `nothing`).
"""
function _figure_panel(m::ParamModel, st::_ViewState, dus, duz)
    vx, vy = m.inputs[st.ix], m.inputs[st.iy]
    o = m.outputs[st.iz]
    kx, ky, kz = vx.key, vy.key, o.key
    tx, ty = _AxisMap(vx, dus[st.ix]), _AxisMap(vy, dus[st.iy])
    az, bz = converter(o.unit, duz)
    tz(z) = az * z + bz

    xs, ys = _si_grid(vx, _GRID), _si_grid(vy, _GRID)
    xl, yl = _si_grid(vx, _LINE), _si_grid(vy, _LINE)
    xc, yc, xlc, ylc = tx.(xs), ty.(ys), tx.(xl), ty.(yl)
    XY = NamedTuple{(kx, ky)}

    Z = Observable(zeros(_GRID, _GRID))
    zx = Observable(zeros(_LINE))         # z along x at the current y
    zy = Observable(zeros(_LINE))         # z along y at the current x
    p0 = Observable(Point3f(0, 0, 0))
    zlim = Observable((0.0, 1.0))

    function surface_values(base)
        return [tz(evaluate_output(m, merge(base, XY((x, y))), kz)) for x in xs, y in ys]
    end

    function refresh!(changed)
        base = _current_values(m, st)
        x0, y0 = base[kx], base[ky]
        changed in (kx, ky) || (Z[] = surface_values(base))
        zx[] = [tz(evaluate_output(m, merge(base, XY((x, y0))), kz)) for x in xl]
        zy[] = [tz(evaluate_output(m, merge(base, XY((x0, y))), kz)) for y in yl]
        z0 = tz(evaluate_output(m, base, kz))
        p0[] = Point3f(tx(x0), ty(y0), isfinite(z0) ? z0 : NaN)
        # z-axis limits only grow (so moving a slider shows the response
        # changing), until "Fit z-axis" is pressed.
        lo, hi = _zrange(Z[], zx[], zy[])
        olo, ohi = zlim[]
        (lo < olo || hi > ohi) && (zlim[] = (min(lo, olo), max(hi, ohi)))
        return z0
    end
    fit!() = (zlim[] = _zrange(Z[], zx[], zy[]))

    # initial state
    refresh!(nothing)
    fit!()

    fig = Figure(size = (820, 780), fontsize = 14)
    ax3 = Axis3(
        fig[1, 1:2][1, 1];
        xlabel = _axis_label(vx, dus[st.ix]), ylabel = _axis_label(vy, dus[st.iy]),
        zlabel = _out_label(o, duz), title = "",
        azimuth = 1.275π, elevation = π / 8,
    )
    xlims!(ax3, extrema(xc)...)
    ylims!(ax3, extrema(yc)...)
    ax1 = Axis(fig[2, 1]; xlabel = _axis_label(vx, dus[st.ix]; long = true), ylabel = _out_label(o, duz))
    ax2 = Axis(fig[2, 2]; xlabel = _axis_label(vy, dus[st.iy]; long = true), ylabel = _out_label(o, duz))
    xlims!(ax1, extrema(xlc)...)
    xlims!(ax2, extrema(ylc)...)
    function apply_limits(lims)
        zlims!(ax3, lims...)
        ylims!(ax1, lims...)
        ylims!(ax2, lims...)
    end
    apply_limits(zlim[])
    on(apply_limits, zlim)

    cmap = Reverse(:Spectral)
    surface!(ax3, xc, yc, Z; colormap = cmap, colorrange = zlim, shading = NoShading, alpha = 0.85, transparency = true)
    Colorbar(fig[1, 1:2][1, 2]; colormap = cmap, limits = zlim, label = _out_label(o, duz))

    yc0 = map(p -> p[2], p0)
    xc0 = map(p -> p[1], p0)
    lines!(ax3, map((z, y) -> Point3f.(xlc, y, z), zx, yc0); color = :red, linewidth = 4)
    lines!(ax3, map((z, x) -> Point3f.(x, ylc, z), zy, xc0); color = :blue, linewidth = 4)
    scatter!(ax3, map(p -> [p], p0); color = :black, markersize = 14)

    lines!(ax1, xlc, zx; color = :red, linewidth = 3)
    lines!(ax2, ylc, zy; color = :blue, linewidth = 3)
    scatter!(ax1, map(p -> [Point2f(p[1], p[3])], p0); color = :black, markersize = 14)
    scatter!(ax2, map(p -> [Point2f(p[2], p[3])], p0); color = :black, markersize = 14)
    Label(fig[3, 1]; text = "red: varying x at the current y", color = :red, fontsize = 12, tellwidth = false)
    Label(fig[3, 2]; text = "blue: varying y at the current x", color = :blue, fontsize = 12, tellwidth = false)
    rowsize!(fig.layout, 1, Relative(0.58))

    return fig, refresh!, fit!
end

# ---------------------------------------------------------------------------
# Page
# ---------------------------------------------------------------------------

# CliMA packages whose source paths in `ParamModel.source` become GitHub links.
const _CLIMA_REPOS = (
    "ClimaLand", "ClimaAtmos", "Thermodynamics", "CloudMicrophysics", "SurfaceFluxes",
    "Insolation", "ClimaParams",
)

"""
    _source_dom(source)

The "Source:" line under the description. Each `<Package>.jl <src/...jl>`
mention of a CliMA package becomes a link to that file on GitHub (main branch,
or the tag when a version is given, as in `Thermodynamics.jl v1.4.0 src/...`).
"""
function _source_dom(source::AbstractString)
    isempty(source) && return DOM.span()
    pattern = Regex("\\b(" * join(_CLIMA_REPOS, "|") * ")\\.jl[:,]?\\s+(?:(v\\d+\\.\\d+\\.\\d+)\\s+)?`?((?:src|ext|toml)/[A-Za-z0-9_./]+\\.(?:jl|toml))`?")
    parts = Any[]
    pos = 1
    for mt in eachmatch(pattern, source)
        mt.offset > pos && push!(parts, source[pos:prevind(source, mt.offset)])
        ref = isnothing(mt[2]) ? "main" : mt[2]   # a version in the text pins the tag
        url = "https://github.com/CliMA/$(mt[1]).jl/blob/$ref/$(mt[3])"
        push!(parts, DOM.a(mt.match; href = url, target = "_blank", rel = "noopener", style = "color: #1d4ed8;"))
        pos = mt.offset + ncodeunits(mt.match)
    end
    pos <= ncodeunits(source) && push!(parts, source[pos:end])
    return DOM.div(DOM.span("Source: "; style = "font-weight: 600;"), parts...;
        style = "font-size: 0.85rem; margin-top: 4px; $(_MUTED)")
end

"""
Build the whole page body for the current state. Menus mutate `st` and call
`rebuild!()`; sliders mutate `st.values` and refresh the figure in place.
"""
function _selector_body(st::_ViewState, rebuild!::Function, set_url::Function)
    m = PARAM_MODELS[st.model]
    set_url(m.key)

    # --- domain and model menus
    domains = collect(DOMAINS)
    idomain = something(findfirst(d -> first(d) == m.domain, domains), 1)
    domain_menu = _menu(last.(domains), idomain, i -> begin
        i == idomain && return
        _select_model!(st, first(_models_in(first(domains[i]))))
        rebuild!()
    end)
    in_domain = _models_in(m.domain)
    model_menu = _menu([PARAM_MODELS[i].label for i in in_domain], findfirst(==(st.model), in_domain), j -> begin
        in_domain[j] == st.model && return
        _select_model!(st, in_domain[j])
        rebuild!()
    end)

    # --- axis and response menus
    in_labels = ["$(v.symbol) — $(v.name)" for v in m.inputs]
    x_menu = _menu(in_labels, st.ix, i -> begin
        i == st.ix && return
        i == st.iy && (st.iy = st.ix)
        st.ix = i
        rebuild!()
    end)
    y_menu = _menu(in_labels, st.iy, i -> begin
        i == st.iy && return
        i == st.ix && (st.ix = st.iy)
        st.iy = i
        rebuild!()
    end)
    z_menu = _menu(["$(o.symbol) — $(o.name)" for o in m.outputs], st.iz, i -> begin
        i == st.iz && return
        st.iz = i
        rebuild!()
    end)
    swap = Bonito.Button("⇄ swap x/y"; style = _BUTTON_STYLE)
    on(swap.value) do _
        st.ix, st.iy = st.iy, st.ix
        rebuild!()
    end

    # --- unit menus
    unit_widgets = map(menus_for(m)) do title
        menu = UNIT_MENUS[findfirst(u -> u.title == title, UNIT_MENUS)]
        labels = vcat("default", unit_label.(menu.choices))
        current = haskey(st.units, title) ?
            1 + something(findfirst(==(st.units[title]), menu.choices), 0) : 1
        dd = _menu(labels, current, i -> begin
            i == current && return
            i == 1 ? delete!(st.units, title) : (st.units[title] = menu.choices[i - 1])
            rebuild!()
        end; small = true)
        _labelled(title, dd)
    end

    # --- figure and sliders
    dus = [display_unit(v, st.units) for v in m.inputs]
    duz = display_unit(m.outputs[st.iz], st.units)
    fig, refresh!, fit! = _figure_panel(m, st, dus, duz)

    o = m.outputs[st.iz]
    z_now = Observable(evaluate_output(m, _current_values(m, st), o.key))
    others = [(oo, display_unit(oo, st.units)) for oo in m.outputs if oo.key != o.key]
    other_vals = Observable(evaluate(m, _current_values(m, st)))
    function on_slider(key, si)
        st.values[key] = si
        refresh!(key)
        z_now[] = evaluate_output(m, _current_values(m, st), o.key)
        isempty(others) || (other_vals[] = evaluate(m, _current_values(m, st)))
        return
    end

    order = vcat(st.ix, st.iy, [i for i in eachindex(m.inputs) if i ∉ (st.ix, st.iy)])
    sliders = map(order) do i
        v = m.inputs[i]
        tag = i == st.ix ? "x" : i == st.iy ? "y" : ""
        _input_slider(v, dus[i], st.values[v.key], si -> on_slider(v.key, si); tag)
    end

    fit_button = Bonito.Button("Fit z-axis"; style = _BUTTON_STYLE)
    on(_ -> fit!(), fit_button.value)
    reset_button = Bonito.Button("Reset inputs"; style = _BUTTON_STYLE)
    on(reset_button.value) do _
        st.values = Dict(v.key => v.default for v in m.inputs)
        rebuild!()
    end

    az, bz = converter(o.unit, duz)
    zu = unit_label(duz)
    readout = DOM.div(
        DOM.div(
            DOM.span("$(o.name), "), DOM.span(o.symbol; style = "font-style: italic;"), " = ",
            map(z -> fmt(az * z + bz), z_now), zu == "–" ? "" : " $zu";
            style = "font-size: 1.25rem; font-weight: 700;",
        ),
        isempty(others) ? DOM.span() : DOM.div(
            map(other_vals) do r
                join([
                    begin
                        a, b = converter(oo.unit, du)
                        ul = unit_label(du)
                        "$(oo.symbol) = $(fmt(a * r[oo.key] + b))" * (ul == "–" ? "" : " $ul")
                    end for (oo, du) in others
                ], "   ·   ")
            end;
            style = "font-size: 0.9rem; margin-top: 2px; $(_MUTED)",
        ),
    )

    header = DOM.div(
        DOM.div(
            _labelled("Domain", domain_menu),
            _labelled("Parameterisation", model_menu);
            style = "display: flex; flex-wrap: wrap; align-items: center;",
        ),
        DOM.div(_rich_text(m.description)...; style = "margin-top: 6px; max-width: 70rem;"),
        _equations_dom(m.equations),
        _source_dom(m.source),
        isempty(m.provenance) ? DOM.span() :
            DOM.div(m.provenance; style = "font-size: 0.8rem; margin-top: 2px; color: #2f7d32;");
        style = _CARD,
    )
    controls = DOM.div(
        DOM.div(
            _labelled("x axis", x_menu), _labelled("y axis", y_menu), swap,
            _labelled("Response (z)", z_menu);
            style = "display: flex; flex-wrap: wrap; align-items: center;",
        ),
        isempty(unit_widgets) ? DOM.span() : DOM.div(
            DOM.span("Units:"; style = "font-weight: 700; margin-right: 10px;"), unit_widgets...;
            style = "display: flex; flex-wrap: wrap; align-items: center; margin-top: 4px; padding-top: 6px; border-top: 1px solid #eee;",
        );
        style = _CARD,
    )
    inputs_card = DOM.div(
        DOM.div(
            DOM.span("Inputs"; style = "font-weight: 700; font-size: 1.05rem;"),
            DOM.span(reset_button);
            style = "display: flex; justify-content: space-between; align-items: center;",
        ),
        DOM.div("Drag to change a value. x and y set where the red and blue cross-sections are taken.";
            style = "font-size: 0.8rem; margin-bottom: 6px; $(_MUTED)"),
        sliders...;
        style = _CARD * "width: 24rem; min-width: 18rem; flex: 0 1 24rem;",
    )
    figure_card = DOM.div(
        DOM.div(readout, fit_button; style = "display: flex; justify-content: space-between; align-items: flex-start;"),
        fig;
        style = _CARD * "flex: 1 1 820px; min-width: 0;",
    )
    return DOM.div(
        header, controls,
        DOM.div(inputs_card, figure_card; style = "display: flex; flex-wrap: wrap; align-items: flex-start;"),
    )
end

"""
    paramviz_app(initial::Int = 1)

A Bonito `App` with menus to pick a domain and a parameterisation from
`PARAM_MODELS`, the inputs on the x and y axes, the response, and display
units. `initial` is the index of the model shown first; a `?model=<key>` query
in the URL overrides it.
"""
function paramviz_app(initial::Int = 1)
    return App(; title = "ParamViz — CliMA parameterisations") do session, request
        i0 = initial
        q = match(r"[?&]model=([A-Za-z0-9_]+)", string(request.target))
        if !isnothing(q)
            j = findfirst(mm -> mm.key == q[1], PARAM_MODELS)
            isnothing(j) || (i0 = j)
        end
        st = _ViewState(i0)
        version = Observable(0)
        rebuild!() = (version[] += 1; nothing)
        set_url(key) = Bonito.evaljs(session, js"""
            try {
                const u = new URL(window.location.href);
                u.searchParams.set("model", $(key));
                window.history.replaceState(null, "", u.toString());
            } catch (e) {}
        """)
        body = map(_ -> _selector_body(st, rebuild!, set_url), version)
        title = DOM.div(
            DOM.span("ParamViz"; style = "font-size: 1.5rem; font-weight: 800; margin-right: 10px;"),
            DOM.span("Explore CliMA land and atmosphere parameterisations: pick two inputs as axes, move the others.";
                style = _MUTED);
            style = "margin: 6px;",
        )
        # border-box and no body margin: the page is exactly one screen tall when
        # the content is shorter, so there is no stray scrollbar (also inside iframes)
        return DOM.div(DOM.style("body { margin: 0; }"), title, body;
            style = "box-sizing: border-box; padding: 8px 12px; background: #f6f7f9; min-height: 100vh; $(_FONT)")
    end
end

"""
    warmup_paramviz()

Build every model's page once (no browser needed) so the first visitor does
not wait for compilation. Returns the number of models that failed to build
(each failure is logged).
"""
function warmup_paramviz()
    nfail = 0
    for i in eachindex(PARAM_MODELS)
        try
            _selector_body(_ViewState(i), () -> nothing, _ -> nothing)
        catch err
            nfail += 1
            @warn "ParamViz: model $(PARAM_MODELS[i].key) failed to build" exception = (err, catch_backtrace())
        end
    end
    return nfail
end

function ClimaViz.dashboard_paramviz(
    model_name::String = first(PARAM_MODELS).key;
    ip::String = "127.0.0.1",
    port::Int = 9384,
    proxy_url::String = "",
    warmup::Bool = true,
)
    keys = [m.key for m in PARAM_MODELS]
    initial = findfirst(==(model_name), keys)
    isnothing(initial) &&
        error("Unknown model: $(repr(model_name)). Available: $(keys)")
    if warmup
        println("ParamViz: warming up $(length(PARAM_MODELS)) parameterisations…")
        t = @elapsed warmup_paramviz()
        println("ParamViz: ready in $(round(t; digits = 1)) s")
    end
    server = Bonito.Server(ip, port; proxy_url)
    Bonito.route!(server, "/" => paramviz_app(initial))
    println("ParamViz dashboard running at http://$ip:$port")
    return server
end
