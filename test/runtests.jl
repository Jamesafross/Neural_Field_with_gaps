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
end
