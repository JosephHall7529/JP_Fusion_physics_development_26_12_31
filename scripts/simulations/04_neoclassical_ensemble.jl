include(joinpath(@__DIR__,"..","..","src","TokamakField.jl"))
include(joinpath(@__DIR__,"..","..","src","CollisionalEnsemble.jl"))
using .TokamakField,.CollisionalEnsemble
B=tokamak_field(3.,1.,1.,1.,3.)
# Normalised units. Change these settings interactively in VSCodium.
N=256; speed=.025; r0=.5; h=.5; n=2000
q_safety=safety_factor(r0,1.,1.,3.); epsilon=r0/3
nu_stars=[0.,.01,.1,1.,10.]
out=joinpath(@__DIR__,"..","..","data","simulated","neoclassical"); mkpath(out)
open(joinpath(out,"coefficients.csv"),"w") do io
    println(io,"nu_star,nu,D,D_se,V,energy_error")
    for (j,nu_star) in enumerate(nu_stars)
        nu=nu_star*epsilon^1.5*speed/(q_safety*3)
        println("Collisionality ",j,"/",length(nu_stars),": ",nu_star)
        s=ensemble(B;N=N,speed=speed,r0=r0,h=h,n=n,nu=nu)
        fit=transport_fit(s,s.t[end]/2,s.t[end])
        println(io,join([nu_star,nu,fit.D,fit.D_se,fit.V,s.energy_error],","))
        open(joinpath(out,"moments_"*string(j)*".csv"),"w") do f
            println(f,"t,mean_dr,variance,msd")
            for k in eachindex(s.t)
                println(f,join([s.t[k],s.mean_dr[k],s.variance[k],s.msd[k]],","))
            end
        end
    end
end
