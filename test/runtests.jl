# Fast checks of the model building blocks (no continuation, no plots).
#   make test     or     julia --project=. -e 'using Pkg; Pkg.test()'
using Test, LinearAlgebra
using NextGenExplorer

const ROOT = dirname(@__DIR__)

@testset "NextGenExplorer" begin
    for file in ("default.toml", "shunting.toml")
        @testset "$file" begin
            cfg = load_config(joinpath(ROOT, "params", file))
            p = model_params(cfg)
            eqs = find_equilibria(p)
            @test !isempty(eqs)
            for u in eqs
                @test length(u) == 12
                @test u[1] > 0 && u[3] > 0                    # rates positive
                @test norm(point_rhs(u, p), Inf) < 1e-5       # really a steady state
                J = point_jacobian(u, p)
                @test size(J) == (12, 12)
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
end
