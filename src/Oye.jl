#=
The Oye model, as given by ???. 

Indicial States
1 - f

Environmental Parameters (y)
U, alpha

=#
export Oye

"""
    Oye(detype::DEType, n::Int, airfoils::Array{Airfoil, 1})

The Øye model struct. It stores airfoil data for every section to be simulated. It can be used as a method to return updated states or state rates depending on it's DEType. 

### Inputs
- detype - The type of model it is, Continuous() or Discrete().
- cflag::Int - Use 1 for lift. Normal-force load reconstruction (2) is unsupported.
- version::Int - Fully separated lift reconstruction: 1 uses Hansen (2004)'s lift decomposition, 2 uses the existing positive-side Hermite curve from Faber (2018). The airfoil's separation strategy supplies the forcing independently of this flag.
- A::Float - Dynamic stall coefficient. 
"""
struct Oye{TI, TF} <: DSModel
    detype::DEType 
    cflag::TI 
    version::TI
    A::TF

    function Oye{TI, TF}(detype::DEType, cflag::TI, version::TI, A::TF) where {TI, TF}
        if cflag>2
            error("Øye: the cflag only accepts flags of 1 or 2.")
        elseif version>2
            error("Øye: the version only accepts values of 1 or 2.")
        end
        return new{TI, TF}(detype, cflag, version, A)
    end

    Oye(detype::DEType, cflag::TI, version::TI, A::TF) where {TI, TF} = Oye{TI, TF}(detype, cflag, version, A)
end

# function Oye(detype::DEType; cflag=1, version=1, A=4.0)
#     return Oye(detype, cflag, version, A)
# end


function numberofstates(dsmodel::Oye)
    return 1
end

function numberofparams(dsmodel::Oye)
    return 2
end

function get_cn(airfoil, alpha)
    if airfoil.model.cflag == 2
        return airfoil.cn(alpha) #Static normal force
    else
        return airfoil.cl(alpha)
    end
end

function get_dcndalpha(airfoil)
    if airfoil.model.cflag == 2
        return airfoil.dcndalpha #Static normal force
    else
        return airfoil.dcldalpha
    end
end



function initialize(dsmodel::Oye, airfoil::Airfoil, tvec, y, p)
    if isa(dsmodel.detype, Continuous)
        @warn("Oye Continuous implementation isn't prepared yet. - initialize()")
    else #Model is Discrete

        # _, _, alpha, _, _ = y
        alpha = y[3]

        fst = separationpoint(airfoil, alpha)

        if fst>1
            fst = 1.0
        end
        
        states = [fst]

        loads = zeros(3)
        get_loads!(dsmodel::Oye, airfoil, states, loads, y, p)
        
        return states, loads, y
    end
end






######## Indicial code
function update_states(dsmodel::Oye, airfoil::Airfoil, oldstate, y, p, dt)
    newstate = zero(oldstate)
    update_states!(dsmodel, airfoil, oldstate, newstate, y, p, dt)
end

#=
In-place version. 
=#
function update_states!(dsmodel::Oye, airfoil::Airfoil, oldstate, newstate, y, p, dt)
    ### Unpack 
    U, _, alpha, _ = y
    c = p[1] #Extract the chord length from the parameters
    fold = oldstate[1]


    fst = separationpoint(airfoil, alpha) #Current static degree of attachment (separation point)  

    tau = dsmodel.A*c/U #Time constant - From Hansen's 2008 paper (all other constants will need to be converted to Hansen's format)

    f = fst + (fold - fst)*exp(-dt/tau) #Delay on separation point 

    if f>1
        f = 1.0
    end

    newstate[1] = f
end

function get_loads(dsmodel::Oye, airfoil::Airfoil, states, y, p)
    dsmodel.cflag == 1 || throw(ArgumentError("Øye load reconstruction supports lift only (cflag=1)."))
    f = states[1]
    alpha = y[3]
    attached_lift = airfoil.dcldalpha * (alpha - airfoil.alpha0)
    separated_lift = dsmodel.version == 2 ? cl_fullysep_faber(airfoil, alpha) :
                     cl_fullysep_hansen(airfoil, alpha)
    lift = f * attached_lift + (1 - f) * separated_lift
    return lift, zero(lift), zero(lift)
end

function get_loads!(dsmodel::Oye, airfoil::Airfoil, states, loads, y, p)
    loads .= get_loads(dsmodel, airfoil, states, y, p)
end

function cl_fullysep_hansen(airfoil, alpha) #Todo: Move to Hansen's file
    cn = get_cn(airfoil, alpha) #Static lift
    dcndalpha = get_dcndalpha(airfoil)

    cn_inv = dcndalpha*(alpha-airfoil.alpha0) #Hansen 2004 EQ 19, inviscid lift
    
    # fst = (2*sqrt(abs(cn/cn_inv)) - 1)^2 #Hansen 2004 EQ 15.
    fst = separationpoint(airfoil, alpha)
    lower, upper = airfoil.alphasep
    if airfoil.sfun isa RSP && lower < ForwardDiff.value(alpha) < upper &&
       !iszero(ForwardDiff.value(cn_inv))
        ratio = cn / cn_inv
        if 1/4 <= ForwardDiff.value(ratio) <= 1
            # Substitute Eq. (15) into (18) before evaluation. This identity
            # requires the signed Kirchhoff branch and the coupled RSP fraction.
            root = sqrt(ratio)
            return cn_inv * (3 - inv(root)) / 4
        end
    end
    return oye_separated_lift(cn, cn_inv, fst)
end

function oye_separated_lift(static_lift, attached_lift, static_attachment)
    # Equation (19) requires the static and attached curves to coincide.
    # Keep the legacy finite continuation when a supplied strategy or clamp
    # returns one off that branch. No separated lift can restore equilibrium there.
    if isone(ForwardDiff.value(static_attachment))
        return static_lift / 2
    end
    return (static_lift - attached_lift * static_attachment) / (1 - static_attachment)
end

#=
Larsen's fully separated lift coefficient from Faber's 2018 masters thesis. 
=#
function cl_fullysep_faber(airfoil, alpha) #Todo: Move to Larsen's file
    alpha0 = airfoil.alpha0
    alpha_sep = airfoil.alphasep[2]

    cn = get_cn(airfoil, alpha)
    cn_sep = get_cn(airfoil, alpha_sep)
    dcndalpha = get_dcndalpha(airfoil)

    if alpha0 < alpha < alpha_sep
        #Hermite Interpolation as in Faber 2018
        #TODO: Needs to be extended to work for angles less than alpha0, it should have a reflection to what is done here. 
        t0 = (alpha - alpha0)/(alpha_sep - alpha0) #Faber 2018 EQ A.1a
        #As alpha -> alpha_sep this will diverge. So... what keeps it from diverging? 
        t1 = (alpha - alpha_sep)/(alpha_sep - alpha0) #Faber 2018 EQ A.1b
        term1 = (alpha_sep - alpha0)*dcndalpha*(1 + t0*(7*t1/6 - 1))/2
        term2 = cn_sep*t0*(1-( 2*t1))
        clfs = t0*(term1+term2) #Faber 2018 EQ A.4

        return clfs
    else
        return cn
    end
end


"""
    state_rates!(model::Oye, airfoil::Airfoil, dx, x, y, t)

Calculate the state rates of the Øye model. 

**Arguments**
- model::DSModel: The model to be used.
- airfoil::Airfoil: The airfoil to be used.
- dx::Vector: The vector to be filled with the state rates.
- x::Vector: The current state.
- y::Vector: The current input.
- t::Float64: The current time.
"""
function state_rates!(model::Oye, airfoil::Airfoil, dx, x, y, p, t)
    
    ### Evaluate environmental functions
    U, _, alpha, _ = evaluate_environment(y, t)

    c = p[1] #Extract the chord length from the parameters
    f = x[1] #Current state (degree of attachment)
    
    ### Prepare time constant
    A = model.A
    T_f = U/(A*c)

    ### Fetch static separation point
    fst = separationpoint(airfoil, alpha)

    ### Calculate state rate
    dx[1] = -T_f*(f-fst) 
end

export parsesolution


function parsesolution(model::Oye, airfoil::Airfoil, sol, y, p)
    angles = map(y[3], sol.t)
    states = Array(sol)
    lift = [first(get_loads(model, airfoil, view(states, :, i),
                            (nothing, nothing, alpha, nothing), p))
            for (i, alpha) in enumerate(angles)]
    return permutedims(hcat(angles, lift))
end
