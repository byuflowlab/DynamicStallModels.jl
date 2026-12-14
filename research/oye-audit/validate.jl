using DynamicStallModels, DelimitedFiles, ForwardDiff, Statistics
const DSM = DynamicStallModels
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUT = mkpath(get(ENV, "OYE_AUDIT_OUTPUT", joinpath(@__DIR__, "results")))
const INPUT = joinpath(@__DIR__, "inputs")

writecsv(name, header, rows) = open(joinpath(OUT, name), "w") do io
    println(io, join(header, ','))
    foreach(row -> println(io, join(row, ',')), rows)
end

function boundary(af, side)
    zero_angle, slope = af.alpha0, af.dcldalpha
    residual(a) = af.cl(a) / (slope * (a - zero_angle)) - 0.25
    edge = side == 1 ? maximum(af.polar[:,1]) : minimum(af.polar[:,1])
    edge = zero_angle + side * min(abs(edge-zero_angle), deg2rad(80))
    lo = zero_angle + side * 1e-5
    side * (edge-lo) > 0 || return NaN
    for hi in range(lo, edge; length=3201)
        if residual(lo) > 0 >= residual(hi)
            for _ in 1:48
                mid = (lo + hi) / 2
                if residual(mid) > 0
                    lo = mid
                else
                    hi = mid
                end
            end
            return (lo + hi) / 2
        end
        lo = hi
    end
    return NaN
end

function reference(af, a, bounds, closure)
    l, s = af.dcldalpha*(a-af.alpha0), af.cl(a)
    b = bounds[a < af.alpha0 ? 1 : 2]
    if isfinite(b) && (a < af.alpha0 ? a <= b : a >= b)
        return (0.0, s, l)
    end
    if iszero(l)
        slope = ForwardDiff.derivative(af.cl, af.alpha0)
        r = slope/af.dcldalpha
        return (closure == :hansen ? (2sqrt(clamp(r,0.25,1.0))-1)^2 : 2r-1, s/2, l)
    end
    r = s/l
    if closure == :hansen
        r <= 0.25 && return (0.0,s,l)
        r >= 1 && return (1.0,s/2,l)
        q = sqrt(r)
        return ((2q-1)^2, l*(3q-1)/(4q), l)
    end
    # Insufficient angle coverage is explicit, with no extrapolated endpoint.
    isfinite(b) || return (NaN,NaN,l)
    w = b-af.alpha0
    t = (a-af.alpha0)/w
    v = af.cl(b)
    d = closure == :cubic ?
        t*(w*af.dcldalpha/2*(1+t*(7*(t-1)/6-1)) + v*t*(3-2t)) :
        l/2 + (v-w*af.dcldalpha/2)*t^2
    return ((s-d)/(l-d), d, l)
end

function withfit(af, model; bounds=af.alphasep, strategy=af.sfun, slope=af.dcldalpha,
                 root=af.alpha0)
    DSM.Airfoil(model,af.polar,af.cl,af.cd,af.cm,af.cn,af.cc,
                slope,af.dcndalpha,root,collect(bounds),af.alphacut,af.cutrad,strategy)
end

function package_map(af, a)
    f = DSM.separationpoint(af,a)
    l = af.dcldalpha*(a-af.alpha0)
    return (f, DSM.cl_fullysep_hansen(af,a), l)
end

function signed_legacy(af,a)
    l, s = af.dcldalpha*(a-af.alpha0), af.cl(a)
    if iszero(l) || s/l >= 0
        return package_map(af,a)
    end
    return (0.0, s, l)
end

struct Sol
    t::Vector{Float64}
    x::Matrix{Float64}
end
Base.Array(s::Sol) = s.x

function simulate(map, mean_deg, amplitude, k; n=400, speed=1.0, chord=1.0, A=4.0)
    period = pi*chord/(k*speed)
    dt = period/n
    motion(i) = deg2rad(mean_deg-amplitude*cospi(2i/n))
    x = first(map(motion(0)))
    data = zeros(n+1,4)
    for i in 0:3n
        a = motion(i)
        if i>0
            target = first(map(motion(i-0.5)))
            x += -expm1(-dt*speed/(A*chord))*(target-x)
        end
        if i>=2n
            _,d,l = map(a)
            data[i-2n+1,:] .= ((i-2n)*dt,rad2deg(a),x,x*l+(1-x)*d)
        end
    end
    return data
end

function actual(af, mean_deg, amplitude, k, n)
    dt = pi/(k*n)
    m = af.model
    a(t) = deg2rad(mean_deg-amplitude*cos(2k*t))
    flow = (t->1., t->0., a, t->0.)
    p = (1.,0.)
    input(t) = (1.,0.,a(t),0.)
    old,_,_ = DSM.initialize(m,af,[0.,dt],input(0.),p)
    new, times = similar(old), collect(range(0.,3n*dt;length=3n+1))
    x, loads = zeros(length(times)), zeros(length(times))
    for i in eachindex(times)
        if i>1
            DSM.update_states!(m,af,old,new,input(times[i]),p,dt)
            old,new = new,old
        end
        x[i] = only(old)
        loads[i] = first(DSM.get_loads(m,af,old,input(times[i]),p))
    end
    c = Oye(Continuous(),1,1,m.A)
    ac = withfit(af,c)
    # RK4 through the actual package state-rate API, using identical equilibrium initial state.
    y = [x[1]]
    dx = similar(y)
    function rate(x,t)
        DSM.state_rates!(c,ac,dx,[x],flow,p,t)
        return only(dx)
    end
    cx = similar(x)
    cx[1] = only(y)
    for i in 2:length(times)
        t, z = times[i-1], cx[i-1]
        k1 = rate(z,t)
        k2 = rate(z+dt*k1/2,t+dt/2)
        k3 = rate(z+dt*k2/2,t+dt/2)
        k4 = rate(z+dt*k3,t+dt)
        cx[i] = z+dt*(k1+2k2+2k3+k4)/6
    end
    sol = Sol(times, reshape(cx,1,:))
    parsed = DSM.parsesolution(c,ac,sol,flow,p)[2,:]
    shared = [first(DSM.get_loads(c,ac,[z],input(t),p)) for (z,t) in zip(cx,times)]
    w = (2n+1):(3n+1)
    return hcat(times[w],rad2deg.(a.(times[w])),x[w],loads[w],cx[w],parsed[w],shared[w])
end

area(a,l) = sum(diff(a).*(l[2:end]+l[1:end-1])/2)
function branchsplit(d; duplicate_peak=true)
    i=argmax(d[:,1])
    return (d[1:i,:], d[(duplicate_peak ? i : i+1):end,:])
end

function interp(x,y,a)
    i=clamp(searchsortedlast(x,a),1,length(x)-1)
    return y[i]+(y[i+1]-y[i])*(a-x[i])/(x[i+1]-x[i])
end

function score(prediction, reference)
    function prepared(rows)
        x=sort!(unique(rows[:,1]))
        return (x,[mean(rows[rows[:,1].==a,2]) for a in x])
    end
    sim=prepared.(branchsplit(prediction))
    allerr=Float64[]
    counts=Int[]
    rms=Float64[]
    areadifference=0.
    for (direction,(x,y),branch) in zip((1,-1),sim,reference)
        lo,hi=max(first(x),minimum(branch[:,1])),min(last(x),maximum(branch[:,1]))
        points=[interp(x,y,a)-l for (a,l) in eachrow(branch) if lo<=a<=hi]
        push!(counts,length(points))
        push!(rms,isempty(points) ? NaN : sqrt(mean(abs2,points)))
        append!(allerr,points)
        if hi>lo
            xu,yu=prepared(branch)
            grid=range(lo,hi;length=801)
            res=[interp(x,y,a)-interp(xu,yu,a) for a in grid]
            areadifference+=direction*area(grid,res)
        end
    end
    isempty(allerr) && return (counts...,NaN,NaN,NaN,NaN,NaN,NaN,NaN)
    peak=maximum(prediction[:,2])-maximum(maximum(branch[:,2]) for branch in reference)
    return (counts...,sqrt(mean(abs2,allerr)),rms...,mean(abs,allerr),maximum(abs,allerr),peak,areadifference)
end

function run()
    afs=Dict()
    cutoff_rows,static_rows,cycle_rows,metric_rows,solver_rows,uncertainty_rows=Any[],Any[],Any[],Any[],Any[],Any[]
    model=Oye(Discrete(),1,1,4.)
    for (name,file) in (("0015","NACA_0015_Faber.csv"),("0030","Extended_NACA_0030.csv"),
                        ("4415","NACA_4415_Faber.csv"),("Vertol","Larsen_Vertol_Polar.csv"))
        polar=readdlm(joinpath(ROOT,"data",file),',',Float64)
        sort_indices=sortperm(polar[:,1])
        af=DSM.make_airfoil(polar[sort_indices,:],model;sfun=DSM.RSP())
        bounds=boundary.(Ref(af),(-1,1))
        afs[name]=(af,bounds)
        for side in (1,2)
            cut=af.alphasep[side]
            inward=cut+(side==1 ? 1e-8 : -1e-8)
            f,d,l=package_map(af,inward)
            push!(cutoff_rows,(name,side,rad2deg(af.alpha0),af.dcldalpha,
                              rad2deg(cut),rad2deg(bounds[side]),f,d-af.cl(cut),af.cl(inward)/l))
        end
        points=range(max(first(af.polar[:,1]),deg2rad(-60)),min(last(af.polar[:,1]),deg2rad(60));length=1601)
        for a in points
            s=af.cl(a)
            l=af.dcldalpha*(a-af.alpha0)
            for (method,map) in (("BYU", a->package_map(af,a)), ("SignGuard",a->signed_legacy(af,a)),
                         ("Hansen",a->reference(af,a,bounds,:hansen)),("Cubic",a->reference(af,a,bounds,:cubic)),
                         ("Quadratic",a->reference(af,a,bounds,:quadratic)))
                f,d,_=map(a)
                push!(static_rows,(name,method,rad2deg(a),s/l,s,l,f,d,f*l+(1-f)*d-s))
            end
        end
    end

    experimental=readdlm(joinpath(INPUT,"experimental_data.csv"),',';skipstart=1)
    exp51=Tuple(Float64.(experimental[experimental[:,2].==direction,3:4])
                for direction in ("increasing","decreasing"))
    pathref(file)=branchsplit(readdlm(joinpath(ROOT,"data",file),',',Float64); duplicate_peak=false)
    function vectorref(file)
        d=readdlm(joinpath(INPUT,file),',';skipstart=1)
        split=argmin(d[:,1])
        return branchsplit(vcat(d[split:end,:],d[1:split-1,:]); duplicate_peak=false)
    end
    thesis43=Tuple(readdlm(joinpath(ROOT,"research","oye-formulation","inputs","faber_oye_"*d*".csv"),',',Float64)
                   for d in ("up","down"))
    cases=(("0015_light","0015",10.,6.,0.051,(("experimental51",exp51),("thesis43",thesis43),
                ("experiment43_vector",vectorref("faber43_experiment.csv")),
                ("thesis43_vector",vectorref("faber43_oye.csv")))),
           ("0015_moderate","0015",10.,10.,0.051,(("experiment46",pathref("Faber_Experimental_Moderate_Stall_0015.csv")),
                ("experiment46_vector",vectorref("faber46_experiment.csv")),
                ("thesis46_vector",vectorref("faber46_oye.csv")))),
           ("0030_repo_case","0030",10.305,9.325,0.153,(("thesis_repo_pitch",pathref("Faber_0030_0.153_Results.csv")),)),
           ("0030_nominal","0030",10.,10.,0.153,(("experiment414_vector",vectorref("faber414_experiment.csv")),
                ("thesis414_vector",vectorref("faber414_oye.csv")))),
           ("4415_nominal","4415",14.,10.,0.039,(("thesis_repo_pitch",pathref("NACA_4415_Faber_Oye_Results.csv")),
                ("experiment411_vector",vectorref("faber411_experiment.csv")),
                ("thesis411_vector",vectorref("faber411_oye.csv")))),
           ("Vertol","Vertol",14.92,4.85,0.062,(("experiment",pathref("Larsen_Vertol_Experimental.csv")),)),
           ("0015_negative","0015",-10.,8.,0.051,()),("0030_negative","0030",-10.,8.,0.153,()),
           ("0015_root_crossing","0015",0.0,1.0,0.051,()))
    for (case,name,mean_deg,amp,k,references) in cases
        af,bounds=afs[name]
        if case=="0015_root_crossing"
            shifted=withfit(af,model;root=af.alpha0+deg2rad(0.5))
            shifted_base=simulate(a->package_map(shifted,a),mean_deg,amp,k)
            guarded=simulate(a->signed_legacy(shifted,a),mean_deg,amp,k)
            for (label,d) in (("ShiftedRootAbs",shifted_base),("ShiftedRootSignGuard",guarded))
                foreach(row->push!(cycle_rows,(case,label,row...)),eachrow(d))
                push!(solver_rows,(case,label,maximum(abs,d[:,3]-shifted_base[:,3]),
                                   maximum(abs,d[:,4]-shifted_base[:,4]),maximum(d[:,4]),
                                   area(d[:,2],d[:,4]),count(!isfinite,d[:,4])))
            end
        end
        cutoffonly = withfit(af,model;bounds=[isfinite(bounds[i]) ? bounds[i] : af.alphasep[i] for i in 1:2])
        repository_map(a)=package_map(af,a)
        exact_cutoffs(a)=package_map(cutoffonly,a)
        maps=(("BYU",repository_map),("CutoffOnly",exact_cutoffs),("SignGuard",a->signed_legacy(af,a)),
              ("Hansen",a->reference(af,a,bounds,:hansen)),("Cubic",a->reference(af,a,bounds,:cubic)),
              ("Quadratic",a->reference(af,a,bounds,:quadratic)))
        if case=="0015_light"
            steady=readdlm(joinpath(INPUT,"figure_steady_cl.csv"),',';skipstart=1)
            fit(a)=begin
                x=rad2deg(a)
                steady[1,1] <= x <= steady[end,1] ? interp(steady[:,1],steady[:,2],x) : af.cl(a)
            end
            trace=DSM.Airfoil(model,af.polar,fit,fit,fit,fit,fit,af.dcldalpha,
                             af.dcndalpha,af.alpha0,af.alphasep,af.alphacut,af.cutrad,af.sfun)
            maps=(maps...,("FaberFigure43Steady",a->reference(trace,a,bounds,:cubic)))
        end
        if name=="0015" && mean_deg==10
            steady=readdlm(joinpath(INPUT,"faber46_steady.csv"),',';skipstart=1)
            function figure46(a)
                x=rad2deg(a)
                steady[1,1] <= x <= steady[end,1] && return interp(steady[:,1],steady[:,2],x)
                i=x<steady[1,1] ? 1 : size(steady,1)
                weight=max(0.,1-abs(x-steady[i,1])/2)
                return weight*steady[i,2]+(1-weight)*af.cl(a)
            end
            trace=DSM.Airfoil(model,af.polar,figure46,figure46,figure46,figure46,figure46,
                             af.dcldalpha,af.dcndalpha,af.alpha0,af.alphasep,af.alphacut,af.cutrad,af.sfun)
            maps=(maps...,("FaberFigure46Steady",a->reference(trace,a,bounds,:cubic)))
        end
        byu=simulate(repository_map,mean_deg,amp,k)
        for (label,map) in maps
            d=simulate(map,mean_deg,amp,k)
            foreach(row->push!(cycle_rows,(case,label,row...)),eachrow(d))
            p=d[:,[2,4]]
            push!(solver_rows,(case,label,maximum(abs,d[:,3]-byu[:,3]),maximum(abs,d[:,4]-byu[:,4]),
                               maximum(d[:,4]),area(d[:,2],d[:,4]),count(!isfinite,d[:,4])))
            all(isfinite,d[:,4]) || continue
            for (ref,series) in references
                push!(metric_rows,(case,label,ref,score(p,series)...))
                if case=="0015_light" && ref=="experimental51"
                    scalar=[score(p,Tuple(hcat(b[:,1].+dx,b[:,2].+dy) for b in series))[3]
                            for dx in (-.03775856,0.,.03775856),dy in (-.00441943,0.,.00441943)]
                    push!(uncertainty_rows,(label,minimum(scalar),maximum(scalar)))
                end
            end
        end
        if case=="0015_light"
            cubic(a)=reference(af,a,bounds,:cubic)
            for scale in (3.,5.)
                d=simulate(cubic,mean_deg,amp,k;A=scale)
                tag="CubicA"*string(Int(scale))
                for (ref,series) in references
                    push!(metric_rows,(case,tag,ref,score(d[:,[2,4]],series)...))
                end
            end
        end
        if case in ("0015_light","0015_root_crossing","0030_repo_case")
            for n in (100,400,1600)
                d=actual(af,mean_deg,amp,k,n)
                rms(x)=sqrt(mean(abs2,x))
                push!(solver_rows,(case,"package_n"*string(n),rms(d[:,3]-d[:,5]),rms(d[:,4]-d[:,7]),
                                   rms(d[:,6]-d[:,7]),area(d[:,2],d[:,7]),count(!isfinite,d[:,6])))
            end
        end
    end
    writecsv("cutoffs.csv",["airfoil","side","root_deg","slope_per_rad","byu_deg","quarter_deg","jump_f","inside_separated_minus_steady","inside_ratio"],cutoff_rows)
    writecsv("static.csv",["airfoil","method","angle_deg","ratio","steady","attached","f","separated","steady_error"],static_rows)
    writecsv("cycles.csv",["case","method","time","angle_deg","f","lift"],cycle_rows)
    writecsv("metrics.csv",["case","method","reference","n_up","n_down","rmse","up_rmse","down_rmse","mae","max","peak_error","area_error"],metric_rows)
    writecsv("differences.csv",["case","method","delta_f","delta_lift","peak_or_parse_rmse","area","nonfinite"],solver_rows)
    writecsv("digitization_sensitivity.csv",["method","min_rmse","max_rmse"],uncertainty_rows)
end

run()
