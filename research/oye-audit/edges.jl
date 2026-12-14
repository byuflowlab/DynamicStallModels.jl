using DynamicStallModels, ForwardDiff, DelimitedFiles

const DSM = DynamicStallModels
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const OUT = mkpath(get(ENV, "OYE_AUDIT_OUTPUT", joinpath(@__DIR__, "results")))

function edge_audit()
    open(joinpath(OUT,"cancellation.csv"),"w") do io
        println(io,"relative_delta,rounded_f,quotient,stable,reference,quotient_error,stable_error")
        for n in (4,8,12,14,15,16)
            l, s = 1.21, 1.21*(1-10.0^-n)
            r = s/l
            f = (2sqrt(r)-1)^2
            reference = setprecision(256) do
                q = sqrt(BigFloat(s)/BigFloat(l))
                Float64(BigFloat(l)*(3q-1)/(4q))
            end
            quotient=DSM.oye_separated_lift(s,l,f)
            q=sqrt(r)
            stable=l*(3q-1)/(4q)
            println(io,join((1-r,f,quotient,stable,reference,abs(quotient-reference),abs(stable-reference)),','))
        end
    end
    data=readdlm(joinpath(ROOT,"data","NACA_0015_Faber.csv"),',',Float64)
    open(joinpath(OUT,"root_neighborhood.csv"),"w") do io
        println(io,"airfoil,offset_rad,angle_deg,static,attached,ratio,f,opposite_sign_inside")
        for (name, file) in (("0015","NACA_0015_Faber.csv"),("0030","Extended_NACA_0030.csv"),
                              ("4415","NACA_4415_Faber.csv"),("Vertol","Larsen_Vertol_Polar.csv"))
            polar=readdlm(joinpath(ROOT,"data",file),',',Float64)
            af=DSM.make_airfoil(polar[sortperm(polar[:,1]),:],Oye(Discrete(),1,1,4.);sfun=DSM.RSP())
            root=af.alpha0
            for a in (root-1e-4,root-1e-8,root-1e-12,prevfloat(root),root,
                      nextfloat(root),root+1e-12,root+1e-8,root+1e-4)
                s,l=af.cl(a),af.dcldalpha*(a-root)
                active=first(af.alphasep)<a<last(af.alphasep)
                println(io,join((name,a-root,rad2deg(a),s,l,s/l,
                                 DSM.separationpoint(af,a),active && s*l<0),','))
            end
        end
    end
    open(joinpath(OUT,"flags.csv"),"w") do io
        println(io,"version,strategy,angle_deg,f,steady,attached,load,error")
        for version in (1,2), strategy in (DSM.RSP(),DSM.LSP(),DSM.OSP(),a->0.4)
            model=Oye(Discrete(),1,version,4.)
            af=DSM.make_airfoil(data,model;sfun=strategy)
            label=strategy isa Function ? "custom" : string(typeof(strategy))
            for a in deg2rad.((-20.,-1.,0.,5.,10.,13.75,16.,25.,32.,35.))
                s,l=af.cl(a),af.dcldalpha*(a-af.alpha0)
                f,load=NaN,NaN
                error=""
                try
                    f=DSM.separationpoint(af,a)
                    load=first(DSM.get_loads(model,af,[f],(1.,0.,a,0.),(1.,0.)))
                catch e
                    error=string(typeof(e))
                end
                println(io,join((version,label,rad2deg(a),f,s,l,load,error),','))
            end
        end
    end
end

edge_audit()
