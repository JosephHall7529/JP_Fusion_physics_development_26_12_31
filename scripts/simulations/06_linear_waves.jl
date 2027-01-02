# Edit these top-level parameters and evaluate the sections from VSCodium.
if !isdefined(@__MODULE__, :LinearWaves)
    include(joinpath(@__DIR__, "..", "..", "src", "LinearWaves.jl"))
end

## 1. Normalized uniform periodic wave cases (no global toroidal equilibrium).
wave_cases = [
    LinearWaves.WaveModel(:acoustic; c=.6),
    LinearWaves.WaveModel(:langmuir; c=.35, omega_p=8.),
    LinearWaves.WaveModel(:alfven; c=1.5)
]
wave_harmonic = 3
wave_amplitude = .04
wave_launch = :right
wave_neighbor = true
wave_periods = 3.
wave_steps_per_fast_period = 120

## 2. Integrate and export Julia trajectories, maintaining distinct named results.
wave_output = joinpath(@__DIR__, "..", "..", "data", "simulated", "linear_waves")
mkpath(wave_output)
wave_results = Dict{Symbol,Any}()
for model in wave_cases
    modes = LinearWaves.initial_modes(model,wave_harmonic;
        amplitude=wave_amplitude,launch=wave_launch,neighbor=wave_neighbor)
    tmax = wave_periods*2π/LinearWaves.frequency(model,wave_harmonic)
    omega_max = maximum(LinearWaves.frequency(model,m.harmonic) for m in modes)
    nsteps = ceil(Int,tmax*omega_max/(2π)*wave_steps_per_fast_period)
    sol = LinearWaves.solve_modes(model,modes;tmax=tmax,nsteps=nsteps)
    wave_results[model.kind]=sol
    LinearWaves.write_wave_csv(joinpath(wave_output,string(model.kind)*".csv"),sol)
    yexact=LinearWaves.exact_state(model,modes,tmax)
    E0=LinearWaves.energy(model,modes,sol.y[:,:,1])
    Eend=LinearWaves.energy(model,modes,sol.y[:,:,end])
    println(model.kind, ": dt*omega_max=",sol.omega_dt,
        " final modal error=",maximum(abs,sol.y[:,:,end]-yexact),
        " relative energy error=",E0==0 ? 0. : (Eend-E0)/E0)
end

## 3. Fixed-duration RK4 convergence against the analytical propagator.
open(joinpath(wave_output,"convergence.csv"),"w") do io
    println(io,"model,nsteps,omega_dt,max_final_error,relative_energy_error")
    for model in wave_cases
        modes=LinearWaves.initial_modes(model,wave_harmonic;
            amplitude=wave_amplitude,launch=:standing,neighbor=true)
        tmax=2π/LinearWaves.frequency(model,wave_harmonic)
        exact=LinearWaves.exact_state(model,modes,tmax)
        E0=LinearWaves.energy(model,modes,LinearWaves.exact_state(model,modes,0.))
        for n in (32,64,128,256)
            sol=LinearWaves.solve_modes(model,modes;tmax=tmax,nsteps=n)
            err=maximum(abs,sol.y[:,:,end]-exact)
            drift=E0==0 ? 0. : (LinearWaves.energy(model,modes,sol.y[:,:,end])-E0)/E0
            println(io,join((model.kind,n,sol.omega_dt,err,drift),','))
        end
    end
end
println("Wave CSVs: ",wave_output)
