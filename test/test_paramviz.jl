using Test
using ClimaViz
import Unitful, UnitfulMoles
using Unitful: @u_str, NoUnits

const PV = Base.get_extension(ClimaViz, :ParamVizExt)

# All inputs at the low (bit = 0) or high (bit = 1) end of their range.
function _corner(m, c)
    vals = Tuple(
        ((c >> (i - 1)) & 1 == 1 ? v.range[2] : v.range[1]) for (i, v) in enumerate(m.inputs)
    )
    return NamedTuple{Tuple(v.key for v in m.inputs)}(vals)
end

@testset "ParamViz" begin
    @test !isnothing(PV)
    models = PV.PARAM_MODELS

    @testset "registry" begin
        keys = [m.key for m in models]
        @test allunique(keys)
        # keys used in links and in `dashboard_paramviz(model_name)`
        @test "damm_model" in keys
        @test "beer" in keys
        @test "leaf_an_ci" in keys
        for (domain, _) in PV.DOMAINS
            @test !isempty(PV._models_in(domain))
        end
        @test all(m -> m.domain in first.(PV.DOMAINS), models)
        @test_throws ErrorException ClimaViz.dashboard_paramviz("no_such_model")
    end

    for m in models
        @testset "$(m.key)" begin
            @test length(m.inputs) >= 2
            @test !isempty(m.outputs)
            @test allunique(v.key for v in m.inputs)
            @test allunique(o.key for o in m.outputs)
            @test !isempty(m.description)
            @test !isempty(m.source)

            # LaTeX (typeset by KaTeX in the browser): inline `$…$` must pair up,
            # every model shows its equations, and no string lost its backslashes
            # to escape sequences (`\theta` in a non-raw string is a tab + "heta").
            @test iseven(count(==('$'), m.description))
            @test !isempty(m.equations)
            for s in vcat(m.description, m.equations)
                @test !any(c -> iscntrl(c), s)
                @test count(==('{'), s) == count(==('}'), s)
            end

            # finite at the defaults
            d = PV.defaults(m)
            r = m.f(; d...)
            @test r isa NamedTuple
            for o in m.outputs
                @test haskey(r, o.key)
                @test isfinite(r[o.key])
            end

            # never throws at the corners of the input box
            n = length(m.inputs)
            failures = String[]
            for c in 0:(2^n - 1)
                try
                    m.f(; _corner(m, c)...)
                catch err
                    push!(failures, sprint(showerror, err))
                end
            end
            @test isempty(failures)

            # every output responds to at least one input over its range, and
            # the default response is not flat over the default axes
            ix, iy = PV.default_axes(m)
            kx, ky = m.inputs[ix].key, m.inputs[iy].key
            xs, ys = PV._si_grid(m.inputs[ix], 9), PV._si_grid(m.inputs[iy], 9)
            z = [PV.evaluate_output(m, merge(d, NamedTuple{(kx, ky)}((x, y))), m.outputs[1].key) for x in xs, y in ys]
            fz = filter(isfinite, z)
            @test !isempty(fz)
            @test maximum(fz) > minimum(fz)
            # ... and it varies along each default axis through the defaults
            zx = [PV.evaluate_output(m, merge(d, NamedTuple{(kx,)}((x,))), m.outputs[1].key) for x in xs]
            zy = [PV.evaluate_output(m, merge(d, NamedTuple{(ky,)}((y,))), m.outputs[1].key) for y in ys]
            @test length(unique(filter(isfinite, zx))) > 1
            @test length(unique(filter(isfinite, zy))) > 1

            # units: display units convert, labels render
            for v in vcat(m.inputs, m.outputs)
                a, b = PV.converter(v.unit, v.display)
                @test isfinite(a) && a > 0 && isfinite(b)
                @test !isempty(PV.unit_label(v.display))
            end
        end
    end

    @testset "units" begin
        A = PV.inp(:A, "A", "A", u"mol/m^2/s", 1e-5, (0, 1e-4); display = u"μmol/m^2/s")
        T = PV.inp(:T, "T", "T", u"K", 300, (250, 320); display = u"°C")
        ΔT = PV.inp(:ΔT, "ΔT", "ΔT", u"K", 1, (-5, 5); fixed_unit = true)
        ci = PV.inp(:ci, "cᵢ", "cᵢ", NoUnits, 4e-4, (0, 1e-3); display = u"μmol/mol")
        cp = PV.inp(:cp, "c", "c", u"J/kg/K", 1000, (500, 2000))
        none = Dict{String, Any}()
        @test PV.display_unit(A, none) == u"μmol/m^2/s"
        @test PV.unit_label(PV.display_unit(A, Dict{String, Any}("Time" => u"d"))) == "μmol m⁻² d⁻¹"
        @test PV.display_unit(T, Dict{String, Any}("Temperature" => u"K")) == u"K"
        @test PV.display_unit(ΔT, Dict{String, Any}("Temperature" => u"°C")) == u"K"
        @test PV.display_unit(ci, Dict{String, Any}("Amount" => u"mol")) == u"μmol/mol"
        @test PV.unit_label(u"μmol/mol") == "ppm"
        # K inside a compound unit is never swapped for an affine unit
        @test PV.display_unit(cp, Dict{String, Any}("Temperature" => u"°C", "Energy" => u"kJ")) == u"kJ/kg/K"
        a, b = PV.converter(u"K", u"°C")
        @test a ≈ 1 && b ≈ -273.15
        @test PV.fmt(1.234e-5) == "1.23×10⁻⁵"
        @test PV.fmt(25.0) == "25"
    end

    @testset "figure builds" begin
        for m in models
            st = PV._ViewState(findfirst(==(m), models))
            dus = [PV.display_unit(v, st.units) for v in m.inputs]
            duz = PV.display_unit(m.outputs[1], st.units)
            fig, refresh!, fit! = PV._figure_panel(m, st, dus, duz)
            @test fig isa ClimaViz.WGLMakie.Figure
            refresh!(nothing)
        end
        @test PV.paramviz_app(1) isa ClimaViz.Bonito.App
    end
end
