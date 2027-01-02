# Edit at top level in VSCodium; package namespace is deliberately not flattened.
if !isdefined(@__MODULE__, :LinearMHD)
    include(joinpath(@__DIR__, "..", "..", "src", "LinearMHD.jl"))
end

mhd_model=LinearMHD.MHDModel(cs=.7,va=1.5,theta=45.)
mhd_harmonic=3
mhd_amplitudes=(fast=.04,slow=.025,alfven=.025)
mhd_launch=:right
mhd_modes=[LinearMHD.MHDMode(mhd_harmonic,LinearMHD.initial_state(mhd_model;
    mhd_amplitudes...,launch=mhd_launch))]
mhd_omega_max=LinearMHD.wavenumber(mhd_model,mhd_harmonic)*LinearMHD.speeds(mhd_model).fast
mhd_duration=4*2π/mhd_omega_max
mhd_output=joinpath(@__DIR__,"..","..","data","simulated","linear_mhd")
mkpath(mhd_output)
mhd_results=Dict{Symbol,Any}()
for (name,amp) in [(:combined,mhd_amplitudes),(:fast,(fast=.04,slow=0.,alfven=0.)),
    (:slow,(fast=0.,slow=.04,alfven=0.)),(:alfven,(fast=0.,slow=0.,alfven=.04))]
    modes=[LinearMHD.MHDMode(mhd_harmonic,LinearMHD.initial_state(mhd_model;amp...,launch=mhd_launch))]
    sol=LinearMHD.solve_modes(mhd_model,modes;tmax=mhd_duration,nsteps=480)
    mhd_results[name]=sol
    LinearMHD.write_mhd_csv(joinpath(mhd_output,string(name)*".csv"),sol)
    exact=LinearMHD.exact_state(mhd_model,modes,mhd_duration)
    E0=LinearMHD.energy(sol.y[:,:,1])
    println(name,": final modal error=",maximum(abs,sol.y[:,:,end]-exact),
        " relative energy error=",E0==0 ? 0. : (LinearMHD.energy(sol.y[:,:,end])-E0)/E0)
end

# Convergence at fixed physical end time; same arbitrary multimode state.
open(joinpath(mhd_output,"convergence.csv"),"w") do io
    println(io,"nsteps,omega_dt,max_final_error,relative_energy_error")
    duration=2π/mhd_omega_max
    reference=LinearMHD.exact_state(mhd_model,mhd_modes,duration)
    E0=LinearMHD.energy(LinearMHD.exact_state(mhd_model,mhd_modes,0.))
    for n in (32,64,128,256)
        sol=LinearMHD.solve_modes(mhd_model,mhd_modes;tmax=duration,nsteps=n)
        err=maximum(abs,sol.y[:,:,end]-reference)
        drift=E0==0 ? 0. : (LinearMHD.energy(sol.y[:,:,end])-E0)/E0
        println(io,join((n,sol.omega_dt,err,drift),','))
    end
end
println("MHD wave CSVs: ",mhd_output)
