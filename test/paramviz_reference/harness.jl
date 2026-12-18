# Reference check for the ParamViz parameterisations.
#
# The models in ext/ParamVizExt/models_*.jl are self-contained transcriptions.
# This harness loads them (schema + models only, no Makie/Bonito) and compares
# each one with "reference" functions that call the real CliMA packages, so a
# change upstream (a formula, a default, a signature) shows up as a failure.
#
# Usage, from a runtests.jl next to a Project.toml that has the packages:
#
#     include(joinpath(@__DIR__, "..", "harness.jl"))
#     REFERENCES = Dict("damm_model" => ref_damm, ...)   # key => reference
#     run_reference_checks(PV.LAND_MODELS, REFERENCES)
#
# A reference is called like the model, `ref(; inputs...)`, and returns a
# NamedTuple with any subset of the model's outputs. To compare at inputs the
# model cannot take directly, pass `Reference(ref; prepare)` where
# `prepare(rng, x) -> (x, extra)` adjusts the drawn inputs and returns an extra
# argument passed as `ref(extra; x...)`.

using Test, Random, Printf

module PV
using Unitful
const _EXT = joinpath(@__DIR__, "..", "..", "ext", "ParamVizExt")
include(joinpath(_EXT, "schema.jl"))
include(joinpath(_EXT, "models_land.jl"))
include(joinpath(_EXT, "models_atmos.jl"))
end

struct Reference
    f::Function
    prepare::Union{Nothing, Function}
end
Reference(f::Function; prepare = nothing) = Reference(f, prepare)

_draw(rng, v) =
    v.log ? exp(log(v.range[1]) + rand(rng) * (log(v.range[2]) - log(v.range[1]))) :
    v.range[1] + rand(rng) * (v.range[2] - v.range[1])

function _call(ref::Reference, rng, x)
    isnothing(ref.prepare) && return x, ref.f(; x...)
    x2, extra = ref.prepare(rng, x)
    return x2, ref.f(extra; x2...)
end
_call(ref::Function, rng, x) = (x, ref(; x...))

"""
    compare(m, ref; n = 200, seed = 1) -> Dict(output => max relative error)

Evaluate model `m` and its reference at the defaults and `n` random points of
the input box (log-uniform on log inputs). The relative error of an output
uses `max(|ref|, 1e-12 · max|ref|)` as denominator, so values that are zero up
to round-off do not blow it up.
"""
function compare(m, ref; n = 200, seed = 1)
    rng = Random.MersenneTwister(seed)
    keys_in = Tuple(v.key for v in m.inputs)
    points = vcat([PV.defaults(m)], [NamedTuple{keys_in}(Tuple(_draw(rng, v) for v in m.inputs)) for _ in 1:n])
    samples = map(points) do x
        x, r = _call(ref, rng, x)
        (m.f(; x...), r)
    end
    errs = Dict{Symbol, Float64}()
    for k in keys(last(first(samples)))
        scale = maximum(abs(s[2][k]) for s in samples)
        errs[k] = maximum(samples) do (y, r)
            a, b = y[k], r[k]
            (a == b || (isnan(a) && isnan(b))) ? 0.0 :
                abs(a - b) / max(abs(b), 1e-12 * scale, floatmin())
        end
    end
    return errs
end

"""
    run_reference_checks(models, references; rtol = 1e-8, n = 200)

One testset per model in `references`: every output the reference returns must
match the model to `rtol` (relative). Models without a reference are listed.
"""
function run_reference_checks(models, references; rtol = 1e-8, n = 200)
    @testset "ParamViz reference checks" begin
        for m in models
            haskey(references, m.key) || continue
            @testset "$(m.key)" begin
                errs = try
                    compare(m, references[m.key]; n)
                catch err
                    @error "reference for $(m.key) failed to run" exception = (err, catch_backtrace())
                    nothing
                end
                @test !isnothing(errs)
                for (k, e) in sort(collect(something(errs, Dict{Symbol, Float64}())); by = first)
                    @printf("%-28s %-14s max rel err %.1e\n", m.key, k, e)
                    @test e <= rtol
                end
            end
        end
        missing = [m.key for m in models if !haskey(references, m.key)]
        isempty(missing) || @info "No reference (checked by re-reading the source)" missing
    end
end
