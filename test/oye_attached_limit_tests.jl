using Test, DynamicStallModels

struct OyeTestSolution
    t::Vector{Float64}
    states::Matrix{Float64}
end
Base.Array(solution::OyeTestSolution) = solution.states

@testset "Øye fully attached lift limit" begin
    DSM = DynamicStallModels
    model = Oye(Discrete(), 1, 1, 4.0)
    incidence = collect(-0.3:0.05:0.3)
    polar = hcat(incidence, 6 .* incidence, zeros(length(incidence), 2))
    base = DSM.make_airfoil(polar, model; sfun=DSM.RSP())
    fit = DSM.update_airfoil(base; dcldalpha=6.0, alpha0=0.0, alphasep=[-0.25, 0.25])
    p = [1.0]

    for alpha in (-0.125, 0.0, 0.125)
        y = [30.0, 0.0, alpha, 0.0]
        @test DSM.separationpoint(fit, alpha) ≈ 1.0
        @test DSM.cl_fullysep_hansen(fit, alpha) ≈ 3alpha
        @test first(DSM.get_loads(model, fit, [1.0], y, p)) ≈ 6alpha
        @test first(DSM.get_loads(model, fit, [0.0], y, p)) ≈ 3alpha
        states, loads, _ = DSM.initialize(model, fit, [0.0, 0.1], y, p)
        @test only(states) == 1.0
        @test loads[1] ≈ 6alpha
    end

    alpha = 0.29
    @test DSM.separationpoint(fit, alpha) == 0.0
    @test DSM.cl_fullysep_hansen(fit, alpha) == fit.cl(alpha)
    @test DSM.oye_separated_lift(1.2, 1.6, 0.5) ≈ 0.8
    @test DSM.oye_separated_lift(1.0, 1.0, 1 - eps()) ≈ 1.0
    @test isnan(DSM.oye_separated_lift(NaN, 1.0, 1.0))

    continuous = Oye(Continuous(), 1, 1, 4.0)
    fit_continuous = DSM.update_airfoil(fit; dsmodel=continuous)
    environments = (t -> 30.0, t -> 0.0, t -> t, t -> 0.0)
    solution = OyeTestSolution([-0.125, 0.0, 0.125], [0.5 0.5 0.5])
    parsed = DSM.parsesolution(continuous, fit_continuous, solution, environments, p)
    @test parsed[1, :] == solution.t
    @test parsed[2, :] ≈ 4.5 .* solution.t
end
