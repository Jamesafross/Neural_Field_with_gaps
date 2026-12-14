# sample.jl
# Sample many parameters at once and label each sample by its regime
# (`make explore MODE=sample`): where in parameter space are static patterns, waves,
# bulk oscillations, bistability…?

"""
    latin_hypercube(n, d; rng)

`n` points in [0, 1]^d, one in each of n equal slices of every axis
(spreads samples much more evenly than plain random sampling).
"""
function latin_hypercube(n, d; rng = Random.default_rng())
    X = zeros(n, d)
    for j in 1:d
        X[:, j] .= (randperm(rng, n) .- 1 .+ rand(rng, n)) ./ n
    end
    return X
end

# Field settings with c or a sigma changed (these live in [field], not [model]).
function _set_field(f, name, v)
    name == "c" && return merge(f, (c = v,))
    if startswith(name, "sigma")
        j = findfirst(c -> "sigma" * String(c[1]) == name, CONNECTIONS)
        isnothing(j) && error("Unknown field parameter '$name'")
        return merge(f, (sigmas = Tuple(i == j ? v : f.sigmas[i] for i in 1:4),))
    end
    error("Unknown parameter '$name'")
end

"""
    sample_regimes(p, f, ranges; n = 500, method = "lhs", seed = 1)

Draw `n` parameter sets (Latin hypercube or uniform random) from `ranges`
(a Dict name => (lo, hi); names are [model] parameters, or `c` /
`sigmaXY` for the field), classify each with [`regime`](@ref) (field level
if `f` is not `nothing`), and return `(names, X, results)` with `X` the
n×d matrix of parameter values.
"""
function sample_regimes(p, f, ranges; n = 500, method = "lhs", seed = 1)
    names = sort(collect(keys(ranges)))
    d = length(names)
    rng = Random.MersenneTwister(seed)
    U = method == "lhs" ? latin_hypercube(n, d; rng) : rand(rng, n, d)
    X = similar(U)
    for (j, nm) in enumerate(names)
        lo, hi = ranges[nm]
        X[:, j] .= lo .+ U[:, j] .* (hi - lo)
    end
    results = Vector{Any}(undef, n)
    Threads.@threads for i in 1:n
        pi_, fi = p, f
        for (j, nm) in enumerate(names)
            if is_model_param(nm)
                pi_ = set(pi_, PropertyLens{Symbol(nm)}(), X[i, j])
            else
                isnothing(fi) && error("'$nm' is a field parameter but sampling is at mass level")
                fi = _set_field(fi, nm, X[i, j])
            end
        end
        results[i] = try
            regime(pi_; f = fi)
        catch err
            (n_states = -1, n_stable = -1, label = "error", growth = NaN, ω = NaN, k = NaN)
        end
    end
    return names, X, results
end

"""
    run_sample(cfg)

Parameter-space sampling using `[model]`, `[field]` and `[sample]`:
`n`, `method` ("lhs" or "random"), `seed`, `level` ("field" or "mass"),
and `[sample.ranges]` with `name = [lo, hi]` for each sampled parameter.
Saves samples.csv, regimes.png (every pair of parameters, coloured by
regime) and label counts in results/<name>/sample/.
Runs on several threads if Julia is started with `-t auto`.
"""
function run_sample(cfg)
    p = model_params(cfg)
    sc = cfg["sample"]
    level = get(sc, "level", "field")
    f = level == "field" ? field_params(cfg) : nothing
    ranges = Dict(String(k) => Tuple(Float64.(v)) for (k, v) in sc["ranges"])
    free = free_params(p)
    for nm in collect(keys(ranges))
        if is_model_param(nm) && !(Symbol(nm) in free)
            println("Skipping '$nm': not a parameter of model \"$(p.variant)\"")
            delete!(ranges, nm)
        end
    end
    isempty(ranges) && error("No [sample.ranges] parameter belongs to model \"$(p.variant)\"")
    n = Int(get(sc, "n", 500))
    println("Sampling $n parameter sets over $(join(sort(collect(keys(ranges))), ", ")) at $level level …")
    names, X, res = sample_regimes(p, f, ranges; n, method = get(sc, "method", "lhs"),
                                   seed = Int(get(sc, "seed", 1)))
    labels = [r.label for r in res]
    counts = sort([(l, count(==(l), labels)) for l in unique(labels)], by = x -> -x[2])
    println("\nRegimes found:")
    for (l, c) in counts
        @printf("  %-24s %5d  (%.1f%%)\n", l, c, 100c / n)
    end

    dir = results_dir(cfg, "sample")
    open(joinpath(dir, "samples.csv"), "w") do io
        println(io, join(names, ","), ",label,n_states,n_stable,growth,omega,k")
        for i in 1:n
            r = res[i]
            println(io, join((@sprintf("%.8g", x) for x in X[i, :]), ","), ",", r.label, ",",
                    r.n_states, ",", r.n_stable, ",", @sprintf("%.6g,%.6g,%.6g", r.growth, r.ω, r.k))
        end
    end
    open(joinpath(dir, "regime_counts.txt"), "w") do io
        for (l, c) in counts
            @printf(io, "%-24s %5d  (%.1f%%)\n", l, c, 100c / n)
        end
    end

    # pairwise scatter plots (upper triangle), coloured by label
    d = length(names)
    ulabels = first.(counts)
    palette = distinguishable_colors_safe(length(ulabels))
    panels = Any[]
    for a in 1:d, b in a+1:d
        pl = plot(xlabel = names[a], ylabel = names[b], legend = false, titlefontsize = 8)
        for (li, l) in enumerate(ulabels)
            idx = findall(==(l), labels)
            scatter!(pl, X[idx, a], X[idx, b], ms = 2, msw = 0, color = palette[li])
        end
        push!(panels, pl)
    end
    leg = plot(legend = :left, framestyle = :none, grid = false)
    for (li, l) in enumerate(ulabels)
        scatter!(leg, [NaN], [NaN], color = palette[li], label = l)
    end
    push!(panels, leg)
    nc = min(3, length(panels))
    save_figure(plot(panels..., layout = length(panels), size = (380 * nc, 330 * cld(length(panels), nc))),
            joinpath(dir, "regimes.png"))
    println("Saved results in ", dir)
    return names, X, res
end

# A fixed, readable colour list (avoids an extra Colors dependency).
distinguishable_colors_safe(n) = [(:black, :red, :blue, :purple, :orange, :green, :brown, :magenta,
                                   :cyan, :gray, :olive, :navy)[mod1(i, 12)] for i in 1:n]
