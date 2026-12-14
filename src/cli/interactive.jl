# interactive.jl
# The REPL interface: short functions that take a parameter set (a preset
# name, a parameter file or a loaded config) plus keyword changes, run one
# analysis, save its files in results/ as the make commands do, show the
# figures, and return everything in a `Run`.
#
#   using NextGenExplorer
#   p = load_params("thesis_fig4_3")      # preset, file name or path
#   r = bif(p; etaE = 1.5)                # bifurcation diagram, figure shown
#   r.hopfs                               # fields of the result
#   sim(p; kappavE = 1.2, t_end = 3000)   # [simulate] t_end found by name
#
# The make commands call the same run_* functions (cli/commands.jl).

# ---------------------------------------------------------------------------
# Recording what a run saves

"Collects the folders and figures of the run in progress (see `_record`)."
const _RECORDER = Ref{Any}(nothing)

"""
    save_figure(fig, path)

`savefig(fig, path)`, and remember the figure for the [`Run`](@ref) returned
by the interactive functions. Every analysis saves its plots through this.
"""
function save_figure(fig, path)
    savefig(fig, path)
    rec = _RECORDER[]
    isnothing(rec) || push!(rec.figures, basename(path) => fig)
    return path
end

"Remember a results folder for the [`Run`](@ref) in progress (called by `results_dir`)."
function _record_dir(dir)
    rec = _RECORDER[]
    isnothing(rec) || dir in rec.dirs || push!(rec.dirs, dir)
    return dir
end

"Run `f()` while recording the folders and figures it saves."
function _record(f)
    rec = (dirs = String[], figures = Pair{String,Any}[])
    old = _RECORDER[]
    _RECORDER[] = rec
    try
        return f(), rec
    finally
        _RECORDER[] = old
    end
end

# ---------------------------------------------------------------------------
# The result of an interactive run

"""
    Run

What the interactive functions ([`bif`](@ref), [`sim`](@ref), …) return.

- `r.kind`: which analysis ran (`"bif"`, `"sim"`, …)
- `r.result`: what the analysis returned (e.g. the continuation results, the ODE solution)
- `r.params`: the full parameter set used (a config Dict; pass it to another run)
- `r.dirs`: the results folders written
- `r.figures`: `file name => plot` for each saved figure; `figure(r)` gives the first

Fields of the result can be read straight off the run: `bif(p).hopfs` is
`bif(p).result.hopfs`. A run whose result is a tuple can be unpacked:
`events, onset = field(p)`.
"""
struct Run
    kind::String
    result::Any
    params::Dict{String,Any}
    dirs::Vector{String}
    figures::Vector{Pair{String,Any}}
end

function Base.getproperty(r::Run, s::Symbol)
    s in fieldnames(Run) && return getfield(r, s)
    res = getfield(r, :result)
    hasproperty(res, s) && return getproperty(res, s)
    error("A '$(getfield(r, :kind))' run has no field '$s'. Fields: kind, result, params, dirs, figures" *
          (res isa NamedTuple ? ", " * join(keys(res), ", ") : ""))
end

Base.propertynames(r::Run) = (fieldnames(Run)..., (getfield(r, :result) isa NamedTuple ? keys(getfield(r, :result)) : ())...)

function Base.iterate(r::Run, state...)
    res = getfield(r, :result)
    res isa Tuple || error("This '$(getfield(r, :kind))' run returns one result: use r.result")
    return iterate(res, state...)
end

function Base.show(io::IO, ::MIME"text/plain", r::Run)
    print(io, "Run: ", r.kind)
    src = get(r.params, "_preset", nothing)
    print(io, "  (", isnothing(src) ? basename(r.params["_source"]) : "preset " * src["name"])
    ovs = r.params["_overrides"]
    print(io, isempty(ovs) ? ")" : ", " * join(ovs, " ") * ")")
    for d in r.dirs
        print(io, "\n  saved in ", relpath(d, PROJECT_ROOT))
    end
    if !isempty(r.figures)
        print(io, "\n  figures: ", join(first.(r.figures), ", "), "   (figure(r, i) to show one)")
    end
    res = r.result
    if res isa NamedTuple
        print(io, "\n  fields: ", join(keys(res), ", "))
    elseif res isa Tuple
        print(io, "\n  result: a tuple of ", length(res), " (unpack with a, b = …)")
    end
end
Base.show(io::IO, r::Run) = print(io, "Run(", r.kind, ")")

"""
    figure(r::Run, i = 1)

The `i`-th figure the run saved (a Plots plot): display it, change it with
`plot!`, or save it elsewhere with `savefig`. `i` can also be the file name,
e.g. `figure(r, "onset_map.png")`.
"""
figure(r::Run, i::Integer = 1) = r.figures[i].second
function figure(r::Run, name::AbstractString)
    i = findfirst(x -> x.first == name || splitext(x.first)[1] == name, r.figures)
    isnothing(i) && error("No figure '$name'. Figures: $(join(first.(r.figures), ", "))")
    return r.figures[i].second
end

# ---------------------------------------------------------------------------
# Parameters

"""
    load_params(source = "default"; kw...)

Load a parameter set and apply changes. `source` is

- a preset name from params/presets.toml, e.g. `"thesis_fig4_10"` (see [`list_presets`](@ref)),
- a parameter file name in params/, with or without `.toml`, e.g. `"shunting"`,
- a path to any parameter file, or
- a config already loaded (it is copied, never changed).

Keyword arguments change parameters:

- a model parameter or the model: `etaI = -14`, `variant = "gap-all"`;
- any other setting, by its name if only one section has it (`t_end`, `c`,
  `kernel`, `n`); where several do (`t_end` is in [simulate] and
  [simulate_field]), the analysis you run decides, or name the section;
- a whole section as a named tuple: `explore = (param1 = "etaI", range1 = [-20, 0])`,
  `simulate_field = (t_end = 800,)`.

The changes are recorded, and the results folder is named after them, as
with `make … SET="…"`. Returns the config (a Dict) that every interactive
function accepts.
"""
function load_params(source = "default"; prefer = String[], kw...)
    cfg = _load_source(source)
    isempty(kw) || apply_overrides!(cfg, _overrides_from_keywords(cfg, kw; prefer))
    return cfg
end

function _load_source(source::AbstractDict)
    haskey(source, "_source") || error("Not a parameter set: use load_params(\"name\") or load_config(path)")
    return deepcopy(source)
end

function _load_source(source::Union{AbstractString,Symbol})
    s = String(source)
    haskey(presets(), s) && return load_preset(s)
    isfile(s) && return load_config(s)
    for path in (joinpath(PROJECT_ROOT, "params", s), joinpath(PROJECT_ROOT, "params", s * ".toml"))
        isfile(path) && endswith(path, ".toml") && basename(path) != "presets.toml" && return load_config(path)
    end
    files = [splitext(f)[1] for f in readdir(joinpath(PROJECT_ROOT, "params")) if endswith(f, ".toml") && f != "presets.toml"]
    error("No preset or parameter file '$s'.\n  Files in params/: $(join(files, ", "))\n" *
          "  Presets: $(join(sort(collect(keys(presets()))), ", "))")
end

"A value in TOML syntax, for an override string."
_toml(v::Bool) = string(v)
_toml(v::Integer) = string(v)
_toml(v::Real) = isnan(v) ? "nan" : isinf(v) ? (v > 0 ? "inf" : "-inf") : repr(Float64(v))
_toml(v::Union{AbstractString,Symbol}) = repr(String(v))
_toml(v::Union{AbstractVector,Tuple}) = "[" * join(_toml.(v), ", ") * "]"
_toml(v::Union{NamedTuple,AbstractDict}) = "{" * join(("$k = $(_toml(x))" for (k, x) in pairs(v)), ", ") * "}"

"`key=value` override strings (see [`apply_overrides!`](@ref)) for keyword arguments."
function _overrides_from_keywords(cfg, kw; prefer = String[])
    out = String[]
    for (k, v) in pairs(kw)
        name = String(k)
        if v isa NamedTuple && (name == "potassium" || (haskey(cfg, name) && cfg[name] isa AbstractDict))
            append!(out, ["$name.$k2=$(_toml(v2))" for (k2, v2) in pairs(v)])
        elseif Symbol(name) in MODEL_KEYS || name in ("variant", "synapses")
            push!(out, "$name=$(_toml(v))")
        else
            push!(out, "$(_section_of(cfg, name, prefer)).$name=$(_toml(v))")
        end
    end
    return out
end

"The config section that holds setting `name` (the first of `prefer` if several do)."
function _section_of(cfg, name, prefer)
    secs = sort([s for (s, t) in cfg if t isa AbstractDict && !startswith(s, "_") && haskey(t, name)])
    # potassium parameters may be absent from the file but still valid
    isempty(secs) && haskey(cfg, "potassium") && return "potassium"
    isempty(secs) && error("Unknown setting '$name'. Use a model parameter ($(join(MODEL_KEYS, ", "))), " *
                           "or name the section, e.g. simulate = (t_end = 500,)")
    length(secs) == 1 && return secs[1]
    i = findfirst(in(secs), prefer)
    isnothing(i) && error("'$name' is in several sections ($(join(secs, ", "))): name one, e.g. $(secs[1]) = ($name = …,)")
    return prefer[i]
end

# ---------------------------------------------------------------------------
# One function per analysis

"Load `source` with `kw` changes, run `f`, record and show what it saved."
function _interactive(kind, f, source, kw; prefer, show)
    cfg = load_params(source; prefer, kw...)
    result, rec = _record(() -> f(cfg))
    run = Run(kind, result, cfg, rec.dirs, rec.figures)
    show && foreach(x -> Base.display(x.second), rec.figures)
    return run
end

const _SHOW_DOC = "`show = isinteractive()`: display the figures (off when run as a script)."

"""
    check(p = "default"; kw...)

Steady states of the point model and the leading eigenvalue of each
(instant). `p` and `kw` as in [`load_params`](@ref). `r.result` is the
list of steady states. Same as `make analyse`.
"""
check(p = "default"; show = isinteractive(), kw...) =
    _interactive("check", run_check, p, kw; prefer = ["model"], show)

"""
    bif(p = "default"; kw...)

Automatic bifurcation diagram of the point model along `explore.param1`
(with fold/Hopf curves in `param2`): steady-state branches, folds, Hopfs,
periodic orbits. Saves summary.txt and atlas.png in
results/<name>/bif_mass/ and shows the atlas. The run has the fields of
[`explore_point_model`](@ref): `r.hopfs`, `r.folds`, `r.equilibria`, ….
Same as `make analyse MODE=bif`.

Set the parameter range with `param1`/`range1` (and `param2`/`range2`):
`bif(p; param1 = "etaE", range1 = [0, 10])`. $_SHOW_DOC
"""
bif(p = "default"; show = isinteractive(), kw...) =
    _interactive("bif", run_bifurcation, p, kw; prefer = ["explore"], show)

"""
    field(p = "default"; kw...)

Instabilities of the homogeneous state of the field model along
`explore.param1` (bulk Hopf, Turing, Turing–Hopf, …), dispersion curves
just past each, and the onset map over `param2`. Saves events.csv,
dispersion.png, onset_map.csv and onset_map.png in results/<name>/field/.
Unpack as `events, onset = field(p)`. Same as `make analyse MODE=field`.
$_SHOW_DOC
"""
field(p = "default"; show = isinteractive(), kw...) =
    _interactive("field", run_field, p, kw; prefer = ["field", "field_scan", "explore"], show)

"""
    potassium(p = "potassium"; kw...)

Fast–slow picture for a model with extracellular K⁺: steady states of the
neural part as K is held fixed, with the K nullcline. Saves fast_slow.png.
Same as `make analyse MODE=potassium`. $_SHOW_DOC
"""
potassium(p = "potassium"; show = isinteractive(), kw...) =
    _interactive("potassium", run_potassium, p, kw; prefer = ["potassium", "explore"], show)

"""
    sim(p = "default"; kw...)

Time simulation of the point model from a perturbed steady state, with the
[simulate] settings (`t_end`, `which_state`, `perturb`, `amplitude`, …).
Saves timeseries.png and timeseries.csv in results/<name>/sim_mass/.
`r.result` is the ODE solution (`r.t`, `r.u`). Same as `make sim`.
$_SHOW_DOC
"""
sim(p = "default"; show = isinteractive(), kw...) =
    _interactive("sim", run_simulation, p, kw; prefer = ["simulate"], show)

"""
    simfield(p = "default"; kw...)

Field simulation on a ring, kicked along the critical mode, with the
[simulate_field] settings (`t_end`, `k`, `perturb`, `amplitude`, `n_x`, …).
Saves spacetime.png, spacetime_RE.csv and summary.txt in
results/<name>/sim_field/. Unpack as `res, summary = simfield(p)`;
`summary.label` says what the field did (waves, static pattern, …).
Same as `make sim FIELD=1`. $_SHOW_DOC
"""
simfield(p = "default"; show = isinteractive(), kw...) =
    _interactive("simfield", run_field_simulation, p, kw; prefer = ["simulate_field", "field"], show)

"""
    sample(p = "default"; kw...)

Sample parameter space ([sample] `n`, `method`, `ranges`) and label each
point's regime (stable, hopf, turing, turing_hopf, …). Saves samples.csv and
plots in results/<name>/sample/. Unpack as `names, X, results = sample(p)`.
Change the ranges with `ranges = (etaE = [0, 10], etaI = [-30, 10])`.
Same as `make explore`. $_SHOW_DOC
"""
sample(p = "default"; show = isinteractive(), kw...) =
    _interactive("sample", run_sample, p, kw; prefer = ["sample"], show)

"""
    sweep(p = "default"; kw...)

Two-parameter bifurcation curves (`explore.param1`, `param2`) for each value
of [sweep] `param3`. Saves curves.png and codim2_points.png. Same as
`make explore MODE=sweep`. $_SHOW_DOC
"""
sweep(p = "default"; show = isinteractive(), kw...) =
    _interactive("sweep", run_sweep, p, kw; prefer = ["sweep", "explore"], show)

"""
    sensitivity(p = "default"; kw...)

How far a small change in each parameter moves each bifurcation along
`explore.param1` ([sensitivity] `level`, `parameters`, `rel_step`). Unpack
as `events, table = sensitivity(p)`. Same as `make explore MODE=sensitivity`.
(`sensitivity(p, lens, range)` with model parameters is the underlying
function.) $_SHOW_DOC
"""
sensitivity(p::Union{AbstractString,Symbol,AbstractDict} = "default"; show = isinteractive(), kw...) =
    _interactive("sensitivity", run_sensitivity, p, kw; prefer = ["sensitivity", "explore"], show)

"""
    autoexplore(p = "default"; stage = "all", kw...)

The whole chain: sample parameter sets, find the bifurcations near each,
simulate just past each one. `stage = "select"`, `"events"` or `"simpast"`
runs one stage. Same as `make pipeline [STAGE=…]` (not called `pipeline`,
which is a Base Julia function). $_SHOW_DOC
"""
function autoexplore(p = "default"; stage = "all", show = isinteractive(), kw...)
    modes = COMMANDS["pipeline"][2]
    haskey(modes, stage) || error("Unknown stage '$stage'. Stages: $(join(sort(collect(keys(modes))), ", "))")
    return _interactive(stage == "all" ? "pipeline" : stage, modes[stage][1], p, kw;
                        prefer = ["pipeline", "sample", "simulate_field"], show)
end

"""
    reproduce(name; plots = true, kw...)
    reproduce()

Check a thesis preset against the numbers in the thesis and redraw its
figure (`plots = false`: numbers only). With no name, check every preset
(no plots). See [`list_presets`](@ref). Same as `make reproduce [PRESET=…]`.
$_SHOW_DOC
"""
reproduce(name; plots = true, show = isinteractive(), kw...) =
    _interactive("reproduce", cfg -> run_reproduce(cfg; plots), name, kw;
                 prefer = ["explore", "simulate", "simulate_field", "field"], show)
reproduce() = reproduce_all()
