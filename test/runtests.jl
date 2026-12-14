# Fast checks of the model building blocks (no continuation, no plots).
#   make test     or     julia --project=. -e 'using Pkg; Pkg.test()'
using Test, LinearAlgebra
using NextGenExplorer

const ROOT = dirname(@__DIR__)

@testset "NextGenExplorer" begin
    for file in ("default.toml", "shunting.toml", "potassium.toml", "potassium_thesis.toml")
        @testset "$file" begin
            cfg = load_config(joinpath(ROOT, "params", file))
            p = model_params(cfg)
            eqs = find_equilibria(p)
            @test !isempty(eqs)
            n = 12 + (p.ecs === :k ? 1 : p.ecs === :thesis ? 4 : 0)
            for u in eqs
                @test length(u) == n
                @test u[1] > 0 && u[3] > 0                    # rates positive
                @test norm(point_rhs(u, p), Inf) < 1e-5       # really a steady state
                J = point_jacobian(u, p)
                @test size(J) == (n, n)
                @test all(isfinite, J)
            end
        end
    end

    @testset "overrides" begin
        path = joinpath(ROOT, "params", "default.toml")
        p0 = model_params(load_config(path))
        p1 = model_params(load_config(path; overrides = ["kappavI=$(p0.kappavI + 0.25)"]))
        @test p1.kappavI ≈ p0.kappavI + 0.25
    end

    # Values below were computed independently in Python.
    @testset "mass Hopf (default.toml)" begin
        p = model_params(load_config(joinpath(ROOT, "params", "default.toml")))
        evs = locate_events(p, param_lens("etaI"), (-20.0, -10.0); n = 60)
        h = filter(e -> e.type == :hopf, evs)
        @test length(h) == 1
        @test h[1].param ≈ -14.0206 atol = 1e-3
        @test h[1].ω ≈ 3.9914 atol = 1e-2
    end

    @testset "field spectrum" begin
        cfg = load_config(joinpath(ROOT, "params", "default.toml"); overrides = ["field.c=inf"])
        p, f = model_params(cfg), field_params(cfg)
        u = field_steady_states(p, f)[1]
        # k = 0 without delays: same eigenvalues as the point model
        λf = sort(eigvals(field_matrix(u, p, f, 0.0)), by = real, rev = true)[1]
        λp = sort(eigvals(point_jacobian(u, p)), by = real, rev = true)[1]
        @test λf ≈ λp atol = 1e-6
    end

    @testset "Turing–Hopf (shunting.toml)" begin
        cfg = load_config(joinpath(ROOT, "params", "shunting.toml"))
        p, f = model_params(cfg), field_params(cfg)
        evs = locate_events(p, param_lens("etaE"), (0.0, 0.6); level = field_level(f), n = 30)
        @test !isempty(evs)
        @test evs[1].type == :turing_hopf
        @test evs[1].param ≈ 0.3126 atol = 5e-3
        @test evs[1].k ≈ 1.5 atol = 0.2
        @test evs[1].ω ≈ 0.141 atol = 5e-3
    end

    @testset "thesis K+ model (potassium_thesis.toml)" begin
        path = joinpath(ROOT, "params", "potassium_thesis.toml")
        p1 = model_params(load_config(path; overrides = ["potassium.A1=1.0"]))
        @test p1.potassium
        @test length(find_equilibria(p1)) == 1
        p2 = model_params(load_config(path; overrides = ["potassium.A1=2.0"]))
        eqs = sort(find_equilibria(p2), by = u -> u[13])
        @test length(eqs) == 3
        @test [u[13] for u in eqs] ≈ [0.1706, 1.0644, 1.3178] atol = 2e-3
        for u in eqs
            @test length(u) == 16
            @test norm(point_rhs(u, p2), Inf) < 1e-5
        end
    end

    @testset "named models" begin
        for file in ("default.toml", "shunting.toml"), name in keys(MODELS)
            cfg = load_config(joinpath(ROOT, "params", file); overrides = ["variant=$name"])
            p = model_params(cfg)
            @test p.variant == name
            spec = MODELS[name]
            spec.gaps === :none && @test p.kappavI == 0 && p.kappavE == 0 && p.kappavEI == 0
            spec.gaps === :ii && @test p.kappavE == 0 && p.kappavEI == 0
            # explore params that the variant lacks are replaced
            @test Symbol(cfg["explore"]["param2"]) in free_params(p)
            spec.ecs === :thesis && continue          # thesis defaults: tested below
            eqs = find_equilibria(p)
            @test !isempty(eqs)
            for u in eqs
                @test norm(point_rhs(u, p), Inf) < 1e-5
            end
        end
    end

    # Values below were computed independently in Python (brute-force fsolve).
    @testset "E–I gap junctions (gap-all)" begin
        path = joinpath(ROOT, "params", "shunting.toml")
        for kv in (0.2, 0.5, 1.0)
            p = model_params(load_config(path; overrides = ["variant=gap-all", "kappavE=0.1", "kappavEI=$kv"]))
            eqs = find_equilibria(p)
            @test length(eqs) == 1
            @test norm(point_rhs(eqs[1], p), Inf) < 1e-8
        end
        p = model_params(load_config(path; overrides = ["variant=gap-all", "kappavE=0.1", "kappavEI=1.0"]))
        u = find_equilibria(p)[1]
        @test u[1] ≈ 0.0356 atol = 2e-4
        @test u[3] ≈ 0.02809 atol = 2e-4
    end

    @testset "analytical K+ model (potassium.toml)" begin
        path = joinpath(ROOT, "params", "potassium.toml")
        lead(p) = (u = find_equilibria(p)[1]; λ = eigvals(point_jacobian(u, p));
                   λ[argmax(real.(λ))])
        p = model_params(load_config(path))
        @test p.ecs === :k
        eqs = find_equilibria(p)
        @test length(eqs) == 1
        u = eqs[1]
        @test u[13] ≈ 1 + p.gammaK * (u[1] + u[3]) / p.deltaK    # K balance
        @test u[13] ≈ 1.507 atol = 2e-3
        @test real(lead(p)) > 0                                  # oscillating (gamma ~22 Hz)
        @test abs(imag(lead(p))) ≈ 0.1403 atol = 2e-3
        p0 = model_params(load_config(path; overrides = ["potassium.gammaK=0.0"]))
        @test real(lead(p0)) < 0                                 # no K feedback: rest
        p40 = model_params(load_config(path; overrides = ["potassium.gammaK=40.0"]))
        @test real(lead(p40)) < 0                                # strong K: stable again
        # field: K diffusion only damps the K row
        cfg = load_config(path; overrides = ["field.c=inf"])
        p, f = model_params(cfg), field_params(cfg)
        u = field_steady_states(p, f)[1]
        λf = sort(eigvals(field_matrix(u, p, f, 0.0)), by = real, rev = true)[1]
        λp = sort(eigvals(point_jacobian(u, p)), by = real, rev = true)[1]
        @test λf ≈ λp atol = 1e-6
    end

    @testset "initial conditions" begin
        p = model_params(load_config(joinpath(ROOT, "params", "default.toml")))
        eqs = find_equilibria(p)
        u0 = initial_state(p, Dict("perturb" => "none"))
        @test u0 ≈ eqs[1]
        a = 1e-4
        u1 = initial_state(p, Dict("perturb" => "eigenvector", "amplitude" => a))
        λ, v = leading_mode(point_jacobian(eqs[1], p))
        @test u1 ≈ eqs[1] .+ a .* real.(v)
        @test pick_state(eqs, [NextGenExplorer.mass_probe(u, p) for u in eqs], "lowest") == 1
    end

    # The ring simulation must linearise to exactly field_matrix at each mode.
    @testset "field simulation matches the dispersion relation" begin
        for c in ("1.0", "inf")
            cfg = load_config(joinpath(ROOT, "params", "shunting.toml"); overrides = ["field.c=$c", "etaE=0.33"])
            p, f = model_params(cfg), field_params(cfg)
            u = field_steady_states(p, f)[1]
            L, N, m = 4 * 2π / 1.5, 32, 4
            g = RingGrid(L, N)
            F = field_rhs(p, f, g)
            y = homogeneous_field_state(F, u)
            du = zeros(length(y))
            F(du, y, nothing, 0.0)
            @test maximum(abs, du) < 1e-8                      # homogeneous state is steady
            λ, v = leading_mode(field_matrix(u, p, f, 2π * m / L))
            # J·Re(v e^{ikx}) = Re(λ v e^{ikx}): directional derivative along the mode
            h = 1e-6
            yp = add_field_mode!(copy(y), F, v, m, h)
            dup = zeros(length(y)); F(dup, yp, nothing, 0.0)
            Jv = (dup .- du) ./ h
            target = add_field_mode!(zeros(length(y)), F, λ .* v, m, 1.0)
            @test maximum(abs, Jv .- target) < 1e-4 * (1 + maximum(abs, target))
        end
    end

    @testset "thesis presets" begin
        names = collect(keys(presets()))
        @test length(names) >= 15
        for n in names
            cfg = load_preset(n)                       # every preset loads and builds parameters
            @test model_params(cfg) isa NamedTuple
        end
        cfg = load_preset("thesis_fig4_5b")
        ok, _, found = check_expectation(cfg, presets()["thesis_fig4_5b"]["check"][1], "mass")
        @test ok                                       # Hopf at etaI ≈ 3 (thesis Fig 4.5b)
        cfg = load_preset("thesis_fig4_18")            # tie: all gap strengths move together
        q = NextGenExplorer.set(model_params(cfg), NextGenExplorer.explore_lens(cfg), 0.3)
        @test q.kappavE == q.kappavI == q.kappavEI == 0.3
    end
    @testset "interactive functions" begin
        # sources: file name, file path, preset, loaded config (copied)
        p = load_params("default")
        @test model_params(p).etaI == model_params(load_config(joinpath(ROOT, "params", "default.toml"))).etaI
        @test load_params("shunting.toml")["model"]["synapses"] == "conductance"
        @test haskey(load_params("thesis_fig4_3"), "_preset")
        q = load_params(p; etaI = -14, variant = "gap-all")
        @test model_params(q).etaI == -14 && model_params(q).variant == "gap-all"
        @test model_params(p).etaI != -14                  # original untouched
        # settings found by name; ambiguous ones resolved by the analysis
        q = load_params(p; param1 = "etaE", range1 = [0, 10], c = Inf, kernel = "wizard_hat")
        @test q["explore"]["param1"] == "etaE" && q["explore"]["range1"] == [0, 10]
        @test q["field"]["c"] == Inf && q["field"]["kernel"] == "wizard_hat"
        @test_throws ErrorException load_params(p; t_end = 10.0)
        @test load_params(p; prefer = ["simulate"], t_end = 10.0)["simulate"]["t_end"] == 10.0
        @test load_params(p; simulate_field = (t_end = 7.0, perturb = "cos"))["simulate_field"]["t_end"] == 7.0
        q = load_params(p; ranges = (etaE = [0.0, 1.0],))
        @test q["sample"]["ranges"] == Dict("etaE" => [0.0, 1.0])
        @test load_params("thesis_fig6_3"; A1 = 2.0)["potassium"]["A1"] == 2.0
        @test_throws ErrorException load_params(p; not_a_setting = 1)
        @test_throws ErrorException load_params("no_such_preset")
        # a run: result, parameters, folder and figures recorded
        r = check(p; show = false)
        @test r isa Run && r.result isa Vector && !isempty(r.result)
        r = sim(p; t_end = 20.0, t_plot = 10.0, show = false)
        @test r.t[end] ≈ 20.0
        @test length(r.figures) == 1 && first(r.figures[1]) == "timeseries.png"
        @test isfile(joinpath(r.dirs[1], "timeseries.png")) && figure(r) === figure(r, "timeseries")
        @test r.params["simulate"]["t_end"] == 20.0
    end
end
