using JPFusionPhysics: NTM
p=NTM.Parameters(rs=0.35,eta=1e-7,delta=-5.,A=0.5,wd=0.02)
ntm_results=[NTM.evolve(w,p;dt=0.001,steps=10000) for w in (0.001,0.02,0.15)]
ntm_output=joinpath(@__DIR__,"..","..","data","simulated","ntm.csv")
mkpath(dirname(ntm_output))
open(ntm_output,"w") do io
    println(io,"case,time_s,width_m")
    for (i,s) in enumerate(ntm_results), j in eachindex(s.t)
        println(io,i,",",s.t[j],",",s.w[j])
    end
end
