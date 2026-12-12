using DynamicStallModels, DelimitedFiles, FLOWMath, ForwardDiff, Statistics, Test

const DSM = DynamicStallModels
const HERE = @__DIR__
const INPUT = joinpath(HERE, "inputs")
const OUT = mkpath(get(ENV, "OYE_RESULTS_DIRECTORY", joinpath(HERE, "results")))
const POLAR = readdlm(joinpath(HERE, "..", "..", "data", "NACA_0015_Faber.csv"), ',')
const ANGLES = POLAR[:, 1]
const REPO = Akima(ANGLES, POLAR[:, 2])
const BASE_MODEL = Oye(Discrete(), 1, 1, 4.0)
const BASE_AIRFOIL = DSM.make_airfoil(POLAR, BASE_MODEL; sfun=DSM.RSP())
const ROOT = BASE_AIRFOIL.alpha0
const SLOPE = BASE_AIRFOIL.dcldalpha
const K = 0.051
const CHORD = 0.55
const SPEED = 0.11 * 343

function cutoff(polar, side; slope=SLOPE, root=ROOT)
    ratio(alpha) = polar(alpha) / (slope * (alpha - root))
    lower = root + side * deg2rad(0.125)
    for upper in range(root + side * deg2rad(0.25), root + side * deg2rad(70); step=side * deg2rad(0.25))
        if ratio(lower) > 0.25 >= ratio(upper)
            for _ in 1:50
                middle = (lower + upper) / 2
                if ratio(middle) > 0.25
                    lower = middle
                else
                    upper = middle
                end
            end
            return (lower + upper) / 2
        end
        lower = upper
    end
    error("No full-separation crossing on side $side")
end

function static_map(method, polar, bounds, alpha; slope=SLOPE, root=ROOT)
    attached = slope * (alpha - root)
    steady = polar(alpha)
    if alpha <= bounds[1] || alpha >= bounds[2]
        return zero(alpha), steady
    end
    if alpha == root
        return one(alpha), zero(alpha)
    end
    if method === :Hansen
        ratio = steady / attached
        if ratio >= 1
            # Explicit attached continuation for a fit that locally exceeds its reference line.
            return one(alpha), attached / 2
        elseif ratio <= 0.25
            return zero(alpha), steady
        end
        s = sqrt(ratio)
        return (2s - 1)^2, attached * (3s - 1) / (4s)
    end
    boundary = alpha > root ? bounds[2] : bounds[1]
    width = boundary - root
    t = (alpha - root) / width
    d1 = polar(boundary)
    if method === :Faber
        separated = t * (width * slope / 2 * (1 + t * (7 * (t - 1) / 6 - 1)) +
                         d1 * t * (1 - 2 * (t - 1)))
    else
        separated = width * slope / 2 * t + (d1 - width * slope / 2) * t^2
    end
    return (steady - separated) / (attached - separated), separated
end

function baseline_map(airfoil, alpha)
    f = DSM.separationpoint(airfoil, alpha)
    attached = airfoil.dcldalpha * (alpha - airfoil.alpha0)
    separated = DSM.cl_fullysep_hansen(airfoil, alpha)
    return f, separated, attached
end

function run_cycle(map, mean_alpha, amplitude, steps; k=K, a=4.0,
                   steps_method=:midpoint, periods=2, initial=nothing, cap=false)
    omega = 2k * SPEED / CHORD
    phase_step = 2pi / steps
    decay_exponent = phase_step / (2k * a)
    phase = range(0, periods * 2pi; length=periods * steps + 1)
    motion(theta) = deg2rad(mean_alpha - amplitude * cos(theta))
    f = isnothing(initial) ? first(map(motion(0.0))) : initial
    rows = Matrix{Float64}(undef, steps + 1, 5)
    for (i, theta) in enumerate(phase)
        alpha = motion(theta)
        target, separated, attached = map(alpha)
        if i > 1
            forcing = steps_method === :endpoint ? target :
                      first(map((alpha + motion(theta - phase_step)) / 2))
            if steps_method === :euler
                f += decay_exponent * (forcing - f)
            else
                f += -expm1(-decay_exponent) * (forcing - f)
            end
            cap && (f = min(1.0, f))
        end
        if i > (periods - 1) * steps
            index = i - (periods - 1) * steps
            rows[index, :] = [(index - 1) * phase_step / omega, rad2deg(alpha),
                              f, f * attached + (1 - f) * separated, target]
        end
    end
    return rows
end

function csv(path, header, rows)
    open(joinpath(OUT, path), "w") do io
        println(io, join(header, ','))
        writedlm(io, rows, ',')
    end
end

function area(rows)
    sum((rows[i+1, 1] - rows[i, 1]) * (rows[i, 2] + rows[i+1, 2]) / 2
        for i in 1:size(rows, 1)-1)
end

function interpolate(x, y, point)
    index = clamp(searchsortedlast(x, point), 1, length(x)-1)
    return y[index] + (point - x[index]) * (y[index+1] - y[index]) / (x[index+1] - x[index])
end

function ordered_branch(rows)
    xs = sort!(unique(rows[:, 1]))
    ys = [mean(rows[rows[:, 1] .== x, 2]) for x in xs]
    return hcat(xs, ys)
end

function scores(cycle, reference_up, reference_down)
    midpoint = (size(cycle, 1) + 1) ÷ 2
    up = cycle[1:midpoint, [2, 4]]
    down = reverse(cycle[midpoint:end, [2, 4]]; dims=1)
    lo = max(up[1, 1], minimum(reference_up[:, 1]), minimum(reference_down[:, 1]))
    hi = min(up[end, 1], maximum(reference_up[:, 1]), maximum(reference_down[:, 1]))
    errors(data, sim) = [interpolate(sim[:, 1], sim[:, 2], a) - lift
                         for (a, lift) in eachrow(data) if lo <= a <= hi]
    e_up, e_down = errors(reference_up, up), errors(reference_down, down)
    all_errors = vcat(e_up, e_down)
    rmse(x) = sqrt(mean(abs2, x))
    grid = range(lo, hi; length=1001)
    branch_area(data) = let branch = ordered_branch(data)
        area(hcat(grid, [interpolate(branch[:, 1], branch[:, 2], x) for x in grid]))
    end
    area_error = branch_area(up) - branch_area(down) -
                 branch_area(reference_up) + branch_area(reference_down)
    peak_error = maximum(cycle[:, 4]) - maximum(vcat(reference_up[:, 2], reference_down[:, 2]))
    return [length(e_up), length(e_down), size(reference_up, 1), size(reference_down, 1),
            lo, hi, rmse(all_errors), rmse(e_up), rmse(e_down), mean(abs, all_errors),
            maximum(abs, all_errors), peak_error, area_error]
end

function main()
    static_input = readdlm(joinpath(INPUT, "figure_4_6a_steady_trace.csv"), ','; skipstart=1)
    trace_angles = static_input[:, 1]
    trace_lift = static_input[:, 2]
    function traced(alpha)
        angle = rad2deg(alpha)
        if trace_angles[1] <= angle <= trace_angles[end]
            return interpolate(trace_angles, trace_lift, angle)
        end
        # Blend over two degrees outside the traced interval, so the polar remains continuous.
        edge = angle < trace_angles[1] ? 1 : length(trace_angles)
        weight = max(0.0, 1 - abs(trace_angles[edge] - angle) / 2)
        return weight * trace_lift[edge] + (1 - weight) * REPO(alpha)
    end

    function create_map(method, polar; slope=SLOPE, root=ROOT)
        bounds = Tuple(cutoff(polar, side; slope, root) for side in (-1, 1))
        function coefficients(alpha)
            f, separated = static_map(method, polar, bounds, alpha; slope, root)
            return f, separated, slope * (alpha - root)
        end
        return coefficients, bounds
    end
    faber, bounds = create_map(:Faber, REPO)
    hansen, _ = create_map(:Hansen, REPO)
    quadratic, _ = create_map(:Quadratic, REPO)
    faber_trace, trace_bounds = create_map(:Faber, traced)
    hansen_trace, _ = create_map(:Hansen, traced)
    baseline(alpha) = baseline_map(BASE_AIRFOIL, alpha)
    # Hold slope and zero fixed while changing only the Hansen cutoff.
    peak = Tuple(BASE_AIRFOIL.alphasep)
    early_cutoff(alpha) = (static_map(:Hansen, REPO, peak, alpha)..., SLOPE * (alpha - ROOT))
    polarized = [("Hansen", hansen), ("Faber", faber), ("Quadratic", quadratic),
                 ("HansenEarlyCutoff", early_cutoff), ("BYUBaseline", baseline),
                 ("FaberTrace", faber_trace), ("HansenTrace", hansen_trace)]
    println("reference slope per radian: ", SLOPE, " BYU slope: ", BASE_AIRFOIL.dcldalpha)
    println("root: ", ROOT, " BYU root: ", BASE_AIRFOIL.alpha0)
    println("crossings deg: ", rad2deg.(bounds), " trace: ", rad2deg.(trace_bounds),
            " BYU configured: ", rad2deg.(peak))

    static_rows = Any[]
    for (name, map) in polarized, angle in range(-50, 50; length=501)
        alpha = deg2rad(angle)
        f, d, l = map(alpha)
        s = endswith(name, "Trace") ? traced(alpha) : REPO(alpha)
        push!(static_rows, [name, angle, s, l, f, d, f*l+(1-f)*d-s, f-first(hansen(alpha))])
    end
    csv("static.csv", ["model","angle_deg","static_lift","attached_lift","f_static",
        "separated_lift","steady_error","f_difference_from_hansen"], reduce(vcat, permutedims.(static_rows)))

    refs = [
        ("published_oye", readdlm(joinpath(INPUT,"faber_oye_up.csv"), ','), readdlm(joinpath(INPUT,"faber_oye_down.csv"), ','))
    ]
    data = readdlm(joinpath(INPUT,"Faber2018_Fig4_3a_experimental_CL.csv"), ','; skipstart=1)
    data_up = Float64.(data[data[:,1] .== "increasing", 3:4])
    data_down = Float64.(data[data[:,1] .== "decreasing", 3:4])
    push!(refs, ("digitized_experiment", data_up, data_down))
    angle_min = min(minimum(data_up[:,1]), minimum(data_down[:,1]))
    angle_max = max(maximum(data_up[:,1]), maximum(data_down[:,1]))
    cases = Tuple[(name, map, 10.0, 6.0, :midpoint, 4.0, 2, nothing) for (name,map) in polarized]
    append!(cases, [
        ("FaberEndpoint", faber, 10.0, 6.0, :endpoint, 4.0, 2, nothing),
        ("FaberEULER", faber, 10.0, 6.0, :euler, 4.0, 2, nothing),
        ("FaberA5", faber, 10.0, 6.0, :midpoint, 5.0, 2, nothing),
        ("FaberColdStart", faber, 10.0, 6.0, :midpoint, 4.0, 2, 0.0),
        ("FaberObservedExtrema", faber, (angle_min+angle_max)/2, (angle_max-angle_min)/2, :midpoint, 4.0, 2, nothing),
        ("FaberTraceObservedExtrema", faber_trace, (angle_min+angle_max)/2, (angle_max-angle_min)/2, :midpoint, 4.0, 2, nothing)
    ])
    cases[5] = ("BYUMapMatchedIntegrator", baseline, 10.0, 6.0, :midpoint, 4.0, 2, nothing)
    push!(cases, ("BYUDiscrete", baseline, 10.0, 6.0, :endpoint, 4.0, 2, nothing))
    dynamics = Any[]
    metrics = Any[]
    for (name, map, mean_alpha, amplitude, integrator, a, periods, init) in cases
        cycle = run_cycle(map, mean_alpha, amplitude, 400; steps_method=integrator, a, periods,
                          initial=init, cap=name == "BYUDiscrete")
        append!(dynamics, [[name, row...] for row in eachrow(cycle)])
        for (reference, up, down) in refs
            push!(metrics, [name, reference, scores(cycle, up, down)...])
        end
    end
    csv("cycles.csv", ["model","time_s","angle_deg","f_dynamic","lift","f_static"], reduce(vcat, permutedims.(dynamics)))
    csv("metrics.csv", ["model","reference","n_up","n_down","total_up","total_down","lo_deg","hi_deg",
        "rmse","rmse_up","rmse_down","mae","max_abs","peak_error","area_error"], reduce(vcat, permutedims.(metrics)))

    convergence = Any[]
    for (name, map) in polarized[1:3], method in (:midpoint, :endpoint, :euler)
        reference = run_cycle(map, 10.0, 6.0, 12800)
        for n in (50,100,200,400,800)
            cycle = run_cycle(map, 10.0, 6.0, n; steps_method=method)
            error = sqrt(mean(abs2, cycle[:,4] - reference[1:12800÷n:end,4]))
            push!(convergence, [name, String(method), n, error])
        end
    end
    csv("convergence.csv", ["model","integrator","steps","lift_rmse"], reduce(vcat, permutedims.(convergence)))

    edge = Any[]
    locations = [ROOT, bounds..., peak...]
    for (name,map) in polarized[1:5], center in locations,
        offset in (0.0, -1e-4, 1e-4, -1e-6, 1e-6, -1e-8, 1e-8, -1e-10, 1e-10)
        alpha = center + offset
        f,d,l = map(alpha)
        push!(edge, [name,rad2deg(center),offset,f,d,f*l+(1-f)*d-REPO(alpha)])
    end
    csv("boundaries.csv", ["model","center_deg","offset_rad","f_static","separated_lift","steady_error"],
        reduce(vcat, permutedims.(edge)))

    stress = Any[]
    @testset "Research invariants" begin
        @test bounds[1] < 0 < bounds[2]
        for boundary in bounds
            @test REPO(boundary) / (SLOPE * (boundary - ROOT)) ≈ 0.25
        end
        @test all(isfinite, hansen(ROOT))
        @test all(isfinite, faber(ROOT))
        @test all(isfinite, quadratic(ROOT))
        @test all(isfinite, (ForwardDiff.derivative(a -> first(map(a)), 0.20)
                            for map in (hansen, faber, quadratic)))
        for (name,map) in polarized[1:5], k in (0.01,0.051,0.2), (mean_alpha, amp) in
            ((rad2deg(ROOT),0.0),(0.0,0.1),(10.0,6.0),(0.0,40.0),(35.0,0.0),(-35.0,0.0))
            cycle = run_cycle(map, mean_alpha, amp, 400; k)
            nan_count = count(x -> !isfinite(x), cycle[:,4])
            push!(stress, [name,k,mean_alpha,amp,nan_count,minimum(cycle[:,3]),
                           maximum(cycle[:,3]), maximum(abs.(cycle[:,4]-REPO.(deg2rad.(cycle[:,2]))))])
            if name != "BYUBaseline"
                @test nan_count == 0
            end
        end
        for stride in (1,2,4)
            sparse = Akima(ANGLES[1:stride:end], POLAR[1:stride:end,2])
            map, _ = create_map(:Faber, sparse)
            cycle = run_cycle(map, 10.0, 6.0, 400)
            @test all(isfinite, cycle)
            push!(stress, ["FaberStride$stride",K,10.0,6.0,0,minimum(cycle[:,3]),maximum(cycle[:,3]),
                           maximum(abs.(cycle[:,4]-sparse.(deg2rad.(cycle[:,2]))))])
        end
        @test (2sqrt(abs(-0.5))-1)^2 > 0
        @test_throws DomainError sqrt(-0.5)
    end
    csv("stress.csv", ["model","k","mean_deg","amp_deg","nonfinite_lift","min_f","max_f","max_delta_from_steady"],
        reduce(vcat, permutedims.(stress)))
end

main()
