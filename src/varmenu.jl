# ─── Variable menu ───────────────────────────────────────────────────────────
# The variable picker lists variables by their (cleaned) NetCDF `long_name`
# instead of the terse `short_name`, colour-coded: green for 3D variables (with
# a `z` / `z_reference` dimension), blue for variables with a registered
# observational benchmark. The `short_name` stays the menu *value* (everything
# downstream keys on it) and remains searchable in the Choices.js search box.

# NCDatasets is a dependency of ClimaAnalysis, not of ClimaViz; reach it through
# ClimaAnalysis instead of adding a direct dependency.
const NCDatasets = ClimaAnalysis.Var.NCDatasets

"""
    VarInfo

One entry of the variable menu: `short_name` (the menu value), `label` (what is
shown — the cleaned long name), whether the variable is 3D (`is3d`) and whether
it has an observational benchmark (`benchmarked`).
"""
struct VarInfo
    short_name::String
    label::String
    is3d::Bool
    benchmarked::Bool
end

# CSS class applied to a menu entry (via Choices.js `labelClass`).
var_label_class(v::VarInfo) =
    v.is3d ? "climaviz-var-3d" : v.benchmarked ? "climaviz-var-bench" : "climaviz-var-plain"

# Drop the reduction suffix ClimaDiagnostics appends to every long name
# (", average within 1 Month", ", min within 1 Month", ", Instantaneous").
clean_long_name(s::AbstractString) =
    String(strip(replace(s, r",\s*(average|min|max|sum|instantaneous)\b.*$"i => "")))

# (long_name, is3d) read from the NetCDF header of the variable's first file —
# no data is loaded. Memoized per (file, mtime), so new sessions are free.
const _VAR_HEADER_CACHE = Dict{Tuple{String, Float64}, Tuple{String, Bool}}()
const _VAR_HEADER_LOCK = ReentrantLock()

function _var_header(simdir, short_name)
    file = try
        by_reduction = simdir.variable_paths[short_name]
        by_period = by_reduction[first(sort!(collect(keys(by_reduction))))]
        by_coord = by_period[first(sort!(collect(keys(by_period))))]
        first(first(values(by_coord)))
    catch
        return (short_name, false)
    end
    key = (file, mtime(file))
    lock(_VAR_HEADER_LOCK) do
        get!(_VAR_HEADER_CACHE, key) do
            try
                NCDatasets.NCDataset(file) do ds
                    v = ds[short_name]
                    long_name = string(Base.get(v.attrib, "long_name", short_name))
                    dims = NCDatasets.dimnames(v)
                    (long_name, "z" in dims || "z_reference" in dims)
                end
            catch
                (short_name, false)
            end
        end
    end
end

"""
    var_menu_entries(simdir, benchmarked_names) -> Vector{VarInfo}

Menu entries for every variable of `simdir`, sorted by label. A variable is
flagged benchmarked when its short name is in `benchmarked_names` and it is 2D
(the bias map and metrics only exist for lon/lat fields). Long names shared by
several variables get the short name appended so entries stay distinguishable.
"""
function var_menu_entries(simdir, benchmarked_names)
    raw = map(collect(String, keys(simdir.vars))) do s
        long_name, is3d = _var_header(simdir, s)
        label = clean_long_name(long_name)
        isempty(label) && (label = s)
        (s, label, is3d)
    end
    counts = Dict{String, Int}()
    for (_, label, _) in raw
        counts[lowercase(label)] = Base.get(counts, lowercase(label), 0) + 1
    end
    entries = map(raw) do (s, label, is3d)
        shown = counts[lowercase(label)] > 1 ? string(label, " (", s, ")") : label
        VarInfo(s, shown, is3d, !is3d && s in benchmarked_names)
    end
    return sort!(entries; by = e -> (lowercase(e.label), e.short_name))
end

"""
    VarMenu(entries; style)

Searchable variable picker (Choices.js, as `Bonito.ChoicesBox`) whose options
show `VarInfo.label` and carry `VarInfo.short_name` as value. `value` is an
`Observable{Union{Nothing,String}}` of the selected short name; replacing
`entries[]` swaps the option list (e.g. on a coupler component switch).
"""
struct VarMenu
    entries::Observable{Vector{VarInfo}}
    value::Observable{Union{Nothing, String}}
    attributes::Dict{Symbol, Any}
end

function VarMenu(entries::Vector{VarInfo}; attributes...)
    value = Observable{Union{Nothing, String}}(isempty(entries) ? nothing : first(entries).short_name)
    return VarMenu(Observable(entries), value, Dict{Symbol, Any}(attributes))
end

const VAR_MENU_CSS = """
.climaviz-var-3d { color: #1e8e3e !important; }
.climaviz-var-bench { color: #1a73e8 !important; }
.climaviz-var-menu .choices__list--dropdown .choices__item,
.climaviz-var-menu .choices__list[aria-expanded] .choices__item { font-size: 0.85rem; }
"""

_choice_dict(e::VarInfo) =
    Dict("value" => e.short_name, "label" => e.label, "labelClass" => var_label_class(e))

function Bonito.jsrender(session::Bonito.Session, menu::VarMenu)
    options = map(menu.entries[]) do e
        Bonito.DOM.option(e.label; value = e.short_name, var"data-label-class" = var_label_class(e))
    end
    select = Bonito.DOM.select(options...; class = "choicesbox")
    choices_data = map(es -> map(_choice_dict, es), session, menu.entries)
    script = Bonito.js"""
    function initChoices(selectElement) {
        if (typeof Choices === 'undefined') {
            setTimeout(() => initChoices(selectElement), 100);
            return;
        }
        const choices = new Choices(selectElement, {
            searchEnabled: true,
            searchResultLimit: 10,
            searchFields: ['label', 'value'],
            shouldSort: false,
            itemSelectText: '',
            allowHTML: false,
        });
        selectElement.addEventListener('change', function (event) {
            $(menu.value).notify(event.detail.value || event.target.value);
        });
        $(choices_data).on(function (newChoices) {
            choices.clearStore();
            choices.setChoices(newChoices, 'value', 'label', true);
        });
        $(menu.value).on(function (newValue) {
            if (newValue !== null && choices.getValue(true) !== newValue) {
                choices.setChoiceByValue(newValue);
            }
        });
        const initial = $(menu.value[]);
        if (initial !== null) { choices.setChoiceByValue(initial); }
    }
    initChoices($(select));
    """
    return Bonito.jsrender(
        session,
        Bonito.DOM.div(
            Bonito.ChoicesJS, Bonito.ChoicesCSS, Bonito.DOM.style(VAR_MENU_CSS),
            select, script;
            class = "climaviz-var-menu", menu.attributes...,
        ),
    )
end

# Small colour key shown under the variable menu.
function var_menu_legend()
    # Colour via the classes (whose CSS is `!important`) so the dark-mode
    # script, which recolours every span inline, doesn't override it.
    item(class, text) = Bonito.DOM.span(
        Bonito.DOM.span("■ "; class = class),
        text;
        style = Bonito.Styles("margin-right" => "12px"),
    )
    return Bonito.DOM.div(
        item("climaviz-var-3d", "3D"),
        item("climaviz-var-bench", "benchmarked");
        style = Bonito.Styles("font-size" => "0.8rem", "padding" => "0 0 4px 0", "color" => "#aaa"),
    )
end
