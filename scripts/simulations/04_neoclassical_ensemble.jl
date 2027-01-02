# Load each solver once per Julia session; qualify its API to avoid conflicting exports.
if !isdefined(@__MODULE__, :TokamakField)
    include(joinpath(@__DIR__,"..","..","src","TokamakField.jl"))
end
if !isdefined(@__MODULE__, :CollisionalEnsemble)
    include(joinpath(@__DIR__,"..","..","src","CollisionalEnsemble.jl"))
end

# Normalised units: edit in VSCodium; this deliberately modest run screens, not validates, the regimes.
R0=3.; a=1.; B0=1.; r0=.5; q0=1.; qa=3.; speed=.025
N=256; h=.5; n=4000; stride=40; seed=42; batches=8; ntracks=12
parallel=true; mirror=true; gradB=true; curvature=true
B=TokamakField.tokamak_field(R0,a,B0,q0,qa)
q_safety=TokamakField.safety_factor(r0,a,q0,qa); epsilon=r0/R0
nu_stars=[0.,.01,.1,1.,10.,30.]
out=joinpath(@__DIR__,"..","..","data","simulated","neoclassical"); mkpath(out)

# Dependency-free JSON serialization for numeric output and fixed diagnostic strings.
json(x::Nothing)="null"
json(x::Bool)=string(x)
json(x::Real)=isfinite(x) ? string(x) : "null"
json(x::AbstractString)="\""*replace(x,"\\"=>"\\\\","\""=>"\\\"","\n"=>"\\n")*"\""
json(x::AbstractVector)="["*join(json.(x),",")*"]"
json(x::NamedTuple)="{"*join([json(string(k))*":"*json(v) for (k,v) in pairs(x)],",")*"}"

cases=NamedTuple[]
open(joinpath(out,"coefficients.csv"),"w") do io
    println(io,"nu_star,nu,D,D_se,V,R2,early_D,late_D,tmin,tmax,bounce_scales,detrapping_scales,local_ratio,energy_error,first_exit_time,n_exited,warnings")
    for (j,nu_star) in enumerate(nu_stars)
        nu=nu_star*epsilon^1.5*speed/(q_safety*R0)
        hj=nu==0 ? h : min(h,.05/nu)
        println("Collisionality ",j,"/",length(nu_stars),": ",nu_star,"; ",Threads.nthreads()," threads")
        s=CollisionalEnsemble.ensemble(B;R0=R0,a=a,N=N,speed=speed,r0=r0,h=hj,n=ceil(Int,n*h/hj),stride=stride,
            nu=nu,seed=seed,batches=batches,ntracks=ntracks,parallel=parallel,mirror=mirror,gradB=gradB,curvature=curvature)
        fit=length(s.t)>=11 ? CollisionalEnsemble.transport_diagnostics(s,s.t[end]/2,s.t[end];nu=nu,epsilon=epsilon,q_safety=q_safety,R0=R0,speed=speed,r0=r0,a=a) : nothing
        base=[nu_star,nu]
        metrics=fit===nothing ? fill("",11) : [fit.D,fit.D_se,fit.V,fit.R2,fit.early_D,fit.late_D,fit.tmin,fit.tmax,fit.bounce_scales,fit.detrapping_scales,fit.local_ratio]
        println(io,join(vcat(base,metrics,[s.energy_error,s.first_exit_time,s.n_exited,fit===nothing ? "insufficient samples" : join(fit.warnings,"; ")]),","))
        open(joinpath(out,"moments_"*string(j)*".csv"),"w") do f
            println(f,"t,mean_dr,variance,msd")
            for k in eachindex(s.t)
                println(f,join([s.t[k],s.mean_dr[k],s.variance[k],s.msd[k]],","))
            end
        end
        push!(cases,(nu_star=nu_star,nu=nu,h=hj,t=s.t,mean_dr=s.mean_dr,variance=s.variance,msd=s.msd,
            batch_variance=[s.batch_variance[:,k] for k in axes(s.batch_variance,2)],
            tracks=[[collect(s.tracks[k,p,:]) for p in axes(s.tracks,2)] for k in axes(s.tracks,1)],
            first_exit_time=s.first_exit_time,n_exited=s.n_exited,energy_error=s.energy_error,requested_time=s.requested_time,fit=fit))
    end
end
dataset=(source="Julia guiding-centre ensemble",R0=R0,a=a,B0=B0,r0=r0,q_safety=q_safety,speed=speed,N=N,
         seed=seed,parallel=parallel,mirror=mirror,gradB=gradB,curvature=curvature,cases=cases)
open(joinpath(out,"ensemble.json"),"w") do io
    print(io,json(dataset))
end
println("Open laboratory/01_particle_dynamics/ensemble_transport.html and load ",joinpath(out,"ensemble.json"))
