using Test, DynamicStallModels

struct OyeTestSolution
    t::Vector{Float64}
    states::Matrix{Float64}
end
Base.Array(solution::OyeTestSolution) = solution.states

@testset "Øye coupled static lift reconstruction" begin
    DSM = DynamicStallModels
    discrete = Oye(Discrete(), 1, 1, 4.0)
    continuous = Oye(Continuous(), 1, 1, 4.0)
    polar = hcat(collect(-0.5:0.1:0.5), zeros(11, 3))
    function fixture(model, lift; strategy=DSM.RSP(), bounds=[-0.3, 0.3])
        return Airfoil(model, polar, lift, lift, lift, lift, lift,
                       6.0, 6.0, 0.0, bounds, [-0.6, 0.6], 0.01, strategy)
    end
    near(a) = 6a * (1 - 4e-12*a)
    fixture_near = fixture(discrete, near)
    a = 0.2
    l, s = 6a, near(a)
    expected = setprecision(256) do
        q = sqrt(BigFloat(s) / BigFloat(l))
        Float64(BigFloat(l) * (3 - inv(q)) / 4)
    end
    @test 0 < DSM.separationpoint(fixture_near, a) < 1
    @test DSM.cl_fullysep_hansen(fixture_near, a) ≈ expected atol=2eps(expected)
    @test DSM.ForwardDiff.derivative(x -> DSM.cl_fullysep_hansen(fixture_near, x), a) ≈ 3.0 atol=1e-10
    linear = fixture(discrete, x -> 6x)
    @test DSM.cl_fullysep_hansen(linear, 0.0) == 0.0
    @test DSM.ForwardDiff.derivative(x -> DSM.cl_fullysep_hansen(linear, x), 0.0) ≈ 3.0
    @test DSM.ForwardDiff.derivative(x -> DSM.cl_fullysep_hansen(linear, x), -0.2) ≈ 3.0
    inconsistent = fixture(discrete, x -> 7x)
    @test DSM.separationpoint(inconsistent, a) == 1.0
    @test DSM.cl_fullysep_hansen(inconsistent, a) ≈ 7a / 2
    @test first(DSM.get_loads(discrete, inconsistent, [1.0], (1.0, 0.0, a, 0.0), (1.0,))) ≈ 6a
    opposing = fixture(discrete, x -> -3x)
    f = DSM.separationpoint(opposing, a)
    @test DSM.cl_fullysep_hansen(opposing, a) ≈ (-3a - 6a*f)/(1-f)
    removed_by_cutoff = fixture(discrete, x -> 3x; bounds=[-0.1, 0.1])
    @test DSM.cl_fullysep_hansen(removed_by_cutoff, a) ≈ 3a
    custom = fixture(continuous, x -> 3x; strategy=x -> 0.4)
    @test DSM.cl_fullysep_hansen(custom, a) ≈ (3a - 6a*0.4)/(1-0.4)
    p = (1.0,)
    env = (t -> 1.0, t -> 0.0, identity, t -> 0.0)
    sol = OyeTestSolution([-0.2, 0.0, 0.2], [0.2 0.4 0.6])
    for foil in (custom, fixture(continuous, x -> 3x; bounds=[-0.1,0.1]),
                 fixture(Oye(Continuous(), 1, 2, 4.0), x -> 3x; strategy=x -> 0.4))
        loads = [first(DSM.get_loads(foil.model, foil, [sol.states[1,i]], (1.0,0.0,t,0.0), p))
                 for (i,t) in enumerate(sol.t)]
        @test DSM.parsesolution(foil.model, foil, sol, env, p)[2,:] == loads
    end
    normal = Oye(Continuous(), 2, 1, 4.0)
    @test_throws ArgumentError DSM.parsesolution(normal, fixture(normal, x -> 6x), sol, env, p)
end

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
