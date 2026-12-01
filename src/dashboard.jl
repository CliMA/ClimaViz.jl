# Internal test/debug hook: when set, called with the live widget bundle at the
# end of each dashboard session setup so integration tests can drive the menus
# server-side. Stays `nothing` in normal use.
const _DASHBOARD_HOOK = Ref{Any}(nothing)

"""
    dashboard(path::String; HPC=false, obs=default_obs())

Launch an interactive web dashboard for visualizing climate simulation outputs
and benchmarking against gridded observations when available.

Features:
- Variable / reduction / period menus driven by `ClimaAnalysis.SimDir`.
- Temporal aggregation (Monthly / Seasonal / Annual) re-binning the time axis
  on the fly — choices are restricted to levels at least as coarse as the
  native data resolution.
- Variable menu listing long names, coloured green for 3D variables and blue
  for variables with an observational benchmark (short names stay searchable).
- 2D map (model) with click-to-select location. Click-and-drag on a map draws
  a transect: the time-series and profile panels are replaced by a
  distance × height/depth heatmap along the line (value vs distance for 2D
  variables, with the observation overlaid), animated by ▶. A plain click
  returns to the point view.
- Bias map (model − observation) when an observation is registered for the
  selected variable; otherwise hidden. Observation products are shown by name
  (ERA5, CarbonTracker, GOSIF, …) in the legend, bias panel and metrics table.
- Time-series mode menu: Local (the clicked map location) or Global (area-
  weighted mean, the same convention as the metrics table). The spatial mask
  for "global" follows the component: ocean-masked land mean for ClimaLand
  output (and plain runs), the full globe for atmos, land-masked ocean mean
  for ocean/seaice. Clicking a map switches back to Local at that location.
- Vertical profile when the variable has a `z` / `z_reference` dimension;
  otherwise replaced by a benchmark metrics table (Sim mean, Obs mean, Bias,
  RMSE, Spatial r, Amplitude ratio, Phase shift across All-time / Selected /
  DJF / MAM / JJA / SON).
- Time-series at the selected location (or global land mean), with the
  observation overlaid when available.

# Arguments
- `path::String`: simulation output directory (readable by `SimDir`).
- `HPC::Bool = false`: serve on `0.0.0.0:8080` for HPC port-forwarding.
- `obs::Dict{String,Function} = default_obs()`: maps variable short_names
  to obs loaders. Each loader receives the sim's start_date and returns a
  `ClimaAnalysis.OutputVar`. The default registers ERA5 monthly fluxes for
  `lhf`, `shf`, `lwu`, `swu` and inversion-derived carbon fluxes for `nee`,
  `gpp`, `er`, `hr` via ClimaViz LazyArtifacts.
- `cache::Bool = true`: read/write the persistent benchmark cache in
  `<path>/.climaviz_cache`. On a hit, the bias map, colorbar limits and metrics
  for the selected variable are served from disk instead of recomputed
  (regridding + ocean-masked RMSE/bias), which is the slow part of a variable
  switch. Raw fields are always read lazily. Falls back to live computation on a
  miss, so this is purely a responsiveness optimization. See
  [`precompute_dashboard_cache`](@ref) to warm it up front.
- `precompute::Bool = false`: before serving, run
  [`precompute_dashboard_cache`](@ref) (per component in coupled mode) and warm
  the model-summary cache, so every benchmark panel and the first "Model
  summary" click are instant. Slow on a cold cache (regridding + metrics for
  all variables), near-instant if already warm. Useful for long-lived
  deployments; ignored when `cache = false`.
- `run_title::String = ""`: optional caption shown in the menu, just below the
  play button (e.g. `"ClimaLand long run, #4836"`). Empty string hides it.
- `coupled::Bool = false`: treat `path` as a ClimaCoupler output directory
  holding one subfolder per component (`clima_atmos`, `clima_land`,
  `clima_ocean`, `clima_seaice`) instead of a single flat output. Adds a
  "Component:" menu that swaps the active component at runtime; components
  whose folder is missing or empty are skipped. The atmos component is
  restricted to its monthly (`_1M_`) native-grid diagnostics, and components
  whose files lack a `start_date` attribute (possible for land) inherit the
  atmos one. All components are assumed to share the diagnostic lon/lat grid
  (ClimaCoupler regrids them onto one). The benchmark cache lives per
  component folder.

A "Model summary" button opens an overlay with the global RMSE (and bias) of
every benchmarked variable over the whole simulation period, per season —
computed once per component (persisted via the cache) on first open.

# Example
```julia
using ClimaViz
dashboard("path/to/output/")

# Warm the cache once, then everything is instant:
precompute_dashboard_cache("path/to/output/")
dashboard("path/to/output/")

# ClimaCoupler AMIP run (clima_atmos/, clima_land/, … subfolders):
dashboard("path/to/coupler_output/"; coupled = true)
```
"""
function dashboard(path; HPC = false, obs = default_obs(), cache = true, precompute = false, run_title = "", coupled = false)
    if coupled
        components_found = discover_components(path)
        isempty(components_found) && error(
            "ClimaViz: no ClimaCoupler component output found under $path " *
            "(expected non-empty clima_atmos/, clima_land/, … subfolders)",
        )
        components = Dict(
            c.label => (
                simdir = c.simdir,
                bench_cache = cache ? BenchmarkCache(c.path) : nothing,
                var_entries = var_menu_entries(c.simdir, keys(obs)),
            )
            for c in components_found
        )
        component_labels = [c.label for c in components_found]
        coupled_fallback_start_date = "atmos" in component_labels ?
            _component_start_date(components["atmos"].simdir) : nothing
        if precompute && cache
            for c in components_found
                kind = component_mask_kind(c.label)
                # Pass the component's SimDir (pruned, read from output_active)
                # so precompute covers exactly what the UI serves and its
                # fingerprints match the runtime lookups.
                precompute_dashboard_cache(c.path; obs = obs, mask_kind = kind, simdir = c.simdir)
                precompute_summary!(
                    c.simdir, components[c.label].bench_cache, obs;
                    fallback_start_date = coupled_fallback_start_date, mask_kind = kind,
                )
            end
        end
    else
        single_bench_cache = cache ? BenchmarkCache(path) : nothing
        if precompute && cache
            precompute_dashboard_cache(path; obs = obs)
            precompute_summary!(ClimaAnalysis.SimDir(path), single_bench_cache, obs)
        end
    end
    app = Bonito.App(title = "CliMA dashboard") do session
        if coupled
            initial_component = first(component_labels)
            simdir = components[initial_component].simdir
            bench_cache = components[initial_component].bench_cache
            var_entries = components[initial_component].var_entries
            # Components without their own start_date (possible for land)
            # inherit the atmos one.
            fallback_start_date = coupled_fallback_start_date
            mask_kind = component_mask_kind(initial_component)
        else
            simdir = ClimaAnalysis.SimDir(path)
            bench_cache = single_bench_cache
            var_entries = var_menu_entries(simdir, keys(obs))
            fallback_start_date = nothing
            mask_kind = :land
        end

        # Dark mode (default on)
        checkbox_style = Bonito.Styles(
            "width" => "18px", "height" => "18px", "cursor" => "pointer",
            "accent-color" => "#2196F3", "margin" => "0", "transform" => "scale(1.1)",
        )
        dark_mode_checkbox = Bonito.Checkbox(true; style = checkbox_style)
        dark_mode = dark_mode_checkbox.value

        # UI styling
        var_menu_style = map(dark_mode) do is_dark
            Bonito.Styles(
                "font-size" => "0.95rem", "font-weight" => "bold",
                "padding" => "6px 8px", "border-radius" => "4px",
                "cursor" => "pointer", "min-width" => "220px", "max-width" => "290px",
                "color" => "black",
            )
        end
        dropdown_style = Bonito.Styles(
            "font-size" => "0.95rem", "padding" => "6px 8px",
            "border-radius" => "4px", "cursor" => "pointer",
            "min-width" => "80px", "max-width" => "180px",
        )

        # Component (coupled mode only)
        if coupled
            component_menu = Bonito.Dropdown(component_labels; style = dropdown_style)
            component_menu.value[] = initial_component
            component_label = component_menu.value
        else
            component_menu = nothing
            component_label = Observable("")
        end

        # Variable / reduction / period. The menu shows long names, coloured
        # green (3D) / blue (benchmarked); its value is the short name.
        var_menu = VarMenu(var_entries; style = var_menu_style)
        var_selected = var_menu.value

        available_reductions = collect(keys(simdir.vars[var_selected[]]))
        reduction_menu = Bonito.Dropdown(available_reductions; style = dropdown_style)
        reduction_menu.value[] = first(available_reductions)

        available_periods = collect(keys(simdir.vars[var_selected[]][first(available_reductions)]))
        period_menu = Bonito.Dropdown(available_periods; style = dropdown_style)
        period_menu.value[] = first(available_periods)

        # Initial variable
        initial_var = load_sim_var(simdir, var_selected[], reduction_menu.value[], period_menu.value[]; fallback_start_date)
        lon = initial_var.dims["lon"]
        lat = initial_var.dims["lat"]
        times = initial_var.dims["time"]
        dates_array = ClimaAnalysis.dates(initial_var)

        # Aggregation menu
        levels = available_levels(initial_var)
        agg_labels = [aggregation_label(initial_var, l) for l in levels]
        aggregation_menu = Bonito.Dropdown(agg_labels; style = dropdown_style)
        aggregation_menu.value[] = first(agg_labels)
        aggregation_level = Observable(:native)

        # Time-series mode: local (clicked point) or global mean (the label
        # and mask follow the component — land mean / full globe / ocean mean)
        ts_mode_menu = Bonito.Dropdown(ts_mode_labels(mask_kind); style = dropdown_style)
        timeseries_mode = Observable(:local)

        # Observable for the current variable + aggregated form. Use Any-typed
        # observables because we swap between 3D and 4D OutputVars at runtime.
        var = Observable{Any}(initial_var)
        sim_agg = Observable{Any}(initial_var)  # :native — same object
        # Obs bundle (driven by sim's start_date if present in attributes)
        sim_start = try
            Dates.DateTime(initial_var.attributes["start_date"])
        catch
            dates_array[1]
        end
        obs_bundle = ObsBundle(obs; start_date = sim_start)

        initial_obs = get_obs(obs_bundle, ClimaAnalysis.short_name(initial_var))
        initial_obs_agg = aggregate_obs(initial_obs, initial_var, :native)
        obs_agg = Observable{Any}(initial_obs_agg)
        show_bias = Observable(!isnothing(initial_obs_agg) && _has_lonlat_only(initial_var))
        obs_name = Observable(obs_source_name(isnothing(initial_obs_agg) ? initial_obs : initial_obs_agg))

        # Sliders
        time_slider = Bonito.StylableSlider(1:length(times))
        time_selected = time_slider.value

        heights = has_height(initial_var) ? initial_var.dims[get_height_dim_name(initial_var)] : Float64[]
        height_slider = Bonito.StylableSlider(1:max(1, length(heights)))
        height_slider.value[] = max(1, length(heights))
        height_selected = height_slider.value

        speed_slider = Bonito.StylableSlider(range(0.0, 0.3, length = 31))
        speed_slider.value[] = 0.1
        speed_selected = speed_slider.value

        # Play button
        button_style = Bonito.Styles(
            "padding" => "8px", "font-size" => "1.2rem", "font-weight" => "bold",
            "border-radius" => "4px", "border" => "2px solid #888888",
            "background-color" => "#888888", "color" => "white", "cursor" => "pointer",
            "width" => "40px", "height" => "40px",
            "display" => "flex", "align-items" => "center", "justify-content" => "center",
        )
        is_playing = Observable(false)
        button_label = Observable("▶")
        play_button = Bonito.Button(button_label; style = button_style)

        show_height = Observable(has_height(initial_var))

        # Text labels
        value_style = Bonito.Styles("font-size" => "0.9rem", "color" => "white")
        time_value_text = Observable(format_date_for_level(dates_array[time_selected[]], aggregation_level[]))
        time_value_label = Bonito.DOM.h1(time_value_text; style = value_style)

        height_value_text = Observable(has_height(initial_var) ? string(round(heights[height_selected[]], digits = 1), " m") : "N/A")
        height_value_label = Bonito.DOM.h1(height_value_text; style = value_style)

        speed_value_text = Observable(string(round(speed_selected[], digits = 2), " s"))
        speed_value_label = Bonito.DOM.h1(speed_value_text; style = value_style)

        # Main 2D map observables
        var_sliced = Observable(var_slice(initial_var, time_selected[]; height_selected = height_selected[]))
        limits = Observable(get_limits(initial_var, time_selected[]; height_selected = height_selected[]))

        # Bias observables
        bias_sliced = Observable(fill(NaN, length(lon), length(lat)))
        bias_limits = Observable((-1.0, 1.0))
        bias_title = Observable(show_bias[] ? bias_title_string(initial_var, dates_array, time_selected[], aggregation_level[], obs_name[]) : "no observation available")

        # Metrics observable + scope dropdown selection
        metrics = Observable(MetricsTable(ClimaAnalysis.units(initial_var)))
        metrics_scope = Observable(:all_time)

        # Loading bar state
        is_loading = Observable(false)
        loading_status = Observable("")

        # Profile / location
        lon_profile = Observable(-118.25)
        lat_profile = Observable(34.05)

        if has_height(initial_var)
            profile = Observable(get_profile(initial_var, lon_profile[], lat_profile[], time_selected[]))
            profile_limits = Observable(get_limits(initial_var, time_selected[]; height_selected = height_selected[], low_q = 0.0, high_q = 1.0))
            current_height = Observable(heights[height_selected[]])
        else
            profile = Observable([0.0])
            profile_limits = Observable((0.0, 1.0))
            current_height = Observable(0.0)
        end

        timeseries = Observable(get_timeseries(initial_var, lon_profile[], lat_profile[]; height_selected = height_selected[]))
        timeseries_obs = Observable(get_obs_timeseries(initial_obs_agg, lon_profile[], lat_profile[], length(timeseries[])))
        show_obs_line = Observable(!isnothing(initial_obs_agg))

        profile_title = Observable(profile_title_string(initial_var, dates_array, time_selected[], lon_profile[], lat_profile[], aggregation_level[]))
        timeseries_title = Observable(timeseries_title_string(initial_var, heights, height_selected[], lon_profile[], lat_profile[]))

        # Earth image (still used as background fallback in main figure)
        earth_img_path = joinpath(@__DIR__, "..", "assets", "Blue_Marble.jpg")
        earth_img = FileIO.load(earth_img_path)

        # Figures
        fig, ax, title, coastlines_plot, cbar, surface_plot_colormap, earth_surface, colorbar_label =
            create_main_figure(var, var_sliced, limits, lon, lat, lon_profile, lat_profile, :black, earth_img)

        fig_bias, ax_bias, coastlines_plot_bias, cbar_bias, surface_plot_bias, colorbar_label_bias =
            create_bias_figure(var, bias_sliced, bias_limits, bias_title, lon, lat, lon_profile, lat_profile, :black, obs_name)

        fig_profile, ax_profile, profile_xlabel, profile_lines, profile_hlines, heights_obs, profile_box =
            create_profile_figure(var, heights, profile, profile_limits, current_height, profile_title, time_selected, :black, show_height)

        # Initial profile decoration visibility
        initial_has_height = show_height[]
        for prop in (:xticksvisible, :yticksvisible, :xticklabelsvisible, :yticklabelsvisible,
                     :xlabelvisible, :ylabelvisible, :titlevisible,
                     :leftspinevisible, :rightspinevisible, :topspinevisible, :bottomspinevisible)
            setproperty!(ax_profile, prop, initial_has_height)
        end

        fig_timeseries, ax_timeseries, timeseries_ylabel, current_time_index, n_ticks,
            timeseries_lines, timeseries_obs_lines =
            create_timeseries_figure(
                var, dates_array, timeseries, timeseries_obs, show_obs_line,
                timeseries_title, time_selected, :black,
            )

        # Click-and-drag transect view (replaces time series + profile while shown)
        transect = TransectState(:black, current_height)
        add_transect_line!(ax, transect.line)
        add_transect_line!(ax_bias, transect.line)

        bias_limits_cache = Dict{Tuple{String, String, String, Symbol}, Tuple{Float64, Float64}}()
        obs_resampled_cache = Dict{Tuple{String, String, String, Symbol}, Any}()
        metrics_cache = Dict{Tuple{String, String, String, Symbol, Int}, Any}()
        limits_cache = Dict{Tuple{String, String, String, Symbol, Int}, Tuple{Float64, Float64}}()
        limits_cache[(ClimaAnalysis.short_name(initial_var), reduction_menu.value[], period_menu.value[], :native, height_selected[])] = limits[]

        state = AppState(
            simdir, var, obs_bundle, dates_array, collect(heights), times,
            aggregation_level, sim_agg, obs_agg,
            var_sliced, limits, title,
            show_bias, bias_sliced, bias_limits, bias_title,
            metrics, metrics_scope,
            lon_profile, lat_profile, profile, profile_limits, current_height, profile_title, profile_xlabel,
            heights_obs,
            timeseries, timeseries_obs, show_obs_line, timeseries_mode, obs_name, timeseries_title, timeseries_ylabel, current_time_index,
            time_selected, height_selected, speed_selected,
            time_value_text, height_value_text, speed_value_text,
            dark_mode, show_height, is_playing, is_loading, loading_status,
            ax, ax_bias, ax_profile, ax_timeseries,
            profile_lines, profile_hlines, timeseries_lines, timeseries_obs_lines, nothing,  # legend built below
            coastlines_plot, coastlines_plot_bias,
            cbar, cbar_bias, colorbar_label, colorbar_label_bias,
            profile_box, surface_plot_colormap, surface_plot_bias,
            earth_surface, earth_img,
            lon, lat,
            fig, fig_bias, fig_profile, fig_timeseries,
            bias_limits_cache, obs_resampled_cache, metrics_cache, limits_cache,
            bench_cache, reduction_menu.value[], period_menu.value[], fallback_start_date, mask_kind,
            transect,
            n_ticks, false,
        )

        if has_height(var[])
            update_title_with_height(state, time_selected[], heights[height_selected[]])
        else
            update_title(state, time_selected[])
        end

        # Model summary button + modal overlay
        summary_button, summary_overlay, show_summary, summary_content = summary_ui(component_label)

        # Wire up handlers
        coupled && setup_component_handler(component_menu, var_menu, ts_mode_menu, state, components)
        setup_summary_handler(summary_button, show_summary, summary_content, state, component_label)
        setup_mouse_click_handler(fig, state, ts_mode_menu)
        setup_variable_handler(var_menu, reduction_menu, period_menu, height_slider, time_slider, aggregation_menu, state)
        setup_reduction_handler(reduction_menu, period_menu, time_slider, aggregation_menu, state)
        setup_period_handler(period_menu, reduction_menu, time_slider, aggregation_menu, state)
        setup_aggregation_handler(aggregation_menu, time_slider, state)
        setup_timeseries_mode_handler(ts_mode_menu, state)
        setup_time_handler(time_slider, state)
        setup_height_handler(height_slider, state)
        setup_speed_handler(speed_slider, state)
        setup_play_handler(play_button, time_slider, state, button_label)
        setup_dark_mode_handler(state, session)

        # Toggle profile_box and axis decoration visibility on show_height change
        on(show_height) do has_h
            profile_box.visible = !has_h
            for prop in (:xticksvisible, :yticksvisible, :xticklabelsvisible, :yticklabelsvisible,
                         :xlabelvisible, :ylabelvisible, :titlevisible,
                         :leftspinevisible, :rightspinevisible, :topspinevisible, :bottomspinevisible)
                setproperty!(ax_profile, prop, has_h)
            end
        end

        # Initial benchmark computation
        recompute_benchmark!(state)

        # Build the time-series legend (model + obs product name), then apply
        # the initial dark-mode styling — the dark_mode handler covers every
        # Makie element, so one notify suffices.
        _refresh_timeseries_legend!(state)
        notify(dark_mode)

        isnothing(_DASHBOARD_HOOK[]) || _DASHBOARD_HOOK[]((;
            state, var_menu, component_menu, reduction_menu, period_menu,
            aggregation_menu, ts_mode_menu, time_slider, summary_button, show_summary, summary_content,
        ))

        return layout(
            var_menu, reduction_menu, period_menu, aggregation_menu, ts_mode_menu,
            time_slider, height_slider, play_button, speed_slider,
            fig, fig_bias, fig_profile, fig_timeseries, transect.fig, transect.active,
            show_height, show_bias, metrics, time_value_text,
            time_value_label, height_value_label, speed_value_label,
            dark_mode_checkbox,
            is_loading, loading_status, obs_name;
            run_title = run_title,
            component_menu = component_menu,
            summary_button = summary_button,
            summary_overlay = summary_overlay,
        )
    end

    if HPC == true
        IP = "0.0.0.0"
        port = 8080
        global server = Bonito.Server(IP, port; proxy_url = "http://localhost:$port")
        Bonito.route!(server, "/" => app)
        print_startup_message(port)
    end

    return app
end
