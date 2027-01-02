# Load each solver once per Julia session; qualify its API to avoid conflicting exports.
if !isdefined(@__MODULE__, :TokamakField)
    include(joinpath(@__DIR__,"..","..","src","TokamakField.jl"))
end
if !isdefined(@__MODULE__, :ThermalEnsemble)
    include(joinpath(@__DIR__,"..","..","src","ThermalEnsemble.jl"))
end

# Normalized units; select and evaluate in VSCodium.
R0=3.; a=1.; B0=1.; r0=.5; q0=1.; qa=3.; vth=.018
N=384; h=.5; n=4000; stride=40; seed=2027; batches=8; ntracks=8
# Reference collisionality at v=vth. A constant-frequency control isolates energy dependence.
configurations=[(0.,:coulomb),(1.,:coulomb),(10.,:coulomb),(10.,:constant)]
parallel=true; mirror=true; gradB=true; curvature=true
B=TokamakField.tokamak_field(R0,a,B0,q0,qa); qs=TokamakField.safety_factor(r0,a,q0,qa); epsilon=r0/R0
edges=[0.,.5,1.,2.,4.,Inf]
out=joinpath(@__DIR__,"..","..","data","simulated","thermal"); mkpath(out)

json(x::Nothing)="null"
json(x::Bool)=string(x)
json(x::Real)=isfinite(x) ? string(x) : "null"
json(x::AbstractString)="\""*replace(x,"\\"=>"\\\\","\""=>"\\\"","\n"=>"\\n")*"\""
json(x::AbstractVector)="["*join(json.(x),",")*"]"
json(x::NamedTuple)="{"*join([json(string(k))*":"*json(v) for (k,v) in pairs(x)],",")*"}"
csv(x)=x===nothing ? "" : string(x)
cases=NamedTuple[]
open(joinpath(out,"energy_bins.csv"),"w") do io
    println(io,"nu_star,model,E_over_T_lower,E_over_T_upper,N,particle_fraction,energy_fraction,mean_E_over_T,mean_nu,D,D_se,V,tmin,tmax")
    open(joinpath(out,"thermal_moments.csv"),"w") do mfile
        println(mfile,"nu_star,model,L0,L1,L2,D_energy,particle_temperature,energy_temperature,tmin,tmax,first_exit_time")
        for (i,(nu_star,model)) in enumerate(configurations)
            println("Thermal case ",i,"/",length(configurations),": ",nu_star," ",model," on ",Threads.nthreads()," threads")
            nu_th=nu_star*epsilon^1.5*vth/(qs*R0)
            th=ThermalEnsemble.thermal_ensemble(B;vth=vth,nu_th=nu_th,N=N,seed=seed,batches=batches,edges=edges,model=model,
                R0=R0,r0=r0,a=a,h=h,n=n,stride=stride,ntracks=ntracks,
                parallel=parallel,mirror=mirror,gradB=gradB,curvature=curvature)
            s=th.ensemble; tmin=s.t[end]/2; tmax=s.t[end]
            f=ThermalEnsemble.thermal_moments(s.t,th.groups,tmin,tmax)
            for g in f.groups
                fits=g.fit===nothing ? fill(nothing,5) : [g.fit.D,g.fit.D_se,g.fit.V,g.fit.tmin,g.fit.tmax]
                println(io,join(csv.([nu_star,model,g.lo,g.hi,g.N,g.fraction,g.energy_fraction,g.mean_x,g.nu,fits...]),","))
            end
            ms=f.moments===nothing ? fill(nothing,6) : collect(f.moments)
            println(mfile,join(csv.([nu_star,model,ms...,tmin,tmax,s.first_exit_time]),","))
            push!(cases,(nu_star=nu_star,model=String(model),nu_th=nu_th,t=s.t,groups=th.groups,
                tracks=[[collect(s.tracks[k,p,:]) for p in axes(s.tracks,2)] for k in axes(s.tracks,1)],
                track_energy=th.track_energy,mean_x=th.mean_x,mean_x2=th.mean_x2,
                energy_error=s.energy_error,first_exit_time=s.first_exit_time,n_exited=s.n_exited,
                requested_time=s.requested_time,max_substeps=s.max_substeps))
        end
    end
end
data=(source="Julia thermal guiding-centre ensemble",R0=R0,a=a,B0=B0,r0=r0,q_safety=qs,
    speed=vth,N=N,seed=seed,edges=[isfinite(x) ? x : nothing for x in edges],cases=cases,
    parallel=parallel,mirror=mirror,gradB=gradB,curvature=curvature)
open(joinpath(out,"thermal_ensemble.json"),"w") do io
    print(io,json(data))
end
println("Load ",joinpath(out,"thermal_ensemble.json")," in laboratory/01_particle_dynamics/thermal_transport.html")
