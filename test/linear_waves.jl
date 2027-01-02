using Test
if !isdefined(@__MODULE__, :LinearWaves)
    include(joinpath(@__DIR__, "..", "src", "LinearWaves.jl"))
end
const LW = LinearWaves

@testset "Periodic linear fluid and Alfvén waves" begin
    ac=LW.WaveModel(:acoustic;c=.6)
    la=LW.WaveModel(:langmuir;c=.35,omega_p=8.)
    al=LW.WaveModel(:alfven;c=1.5)
    @test LW.frequency(ac,3) ≈ 1.8
    @test LW.frequency(la,3) ≈ sqrt(8^2+(3*.35)^2)
    @test LW.frequency(al,3) ≈ 4.5
    @test LW.group_speed(ac,3) ≈ ac.c
    @test LW.group_speed(LW.WaveModel(:langmuir;c=0.,omega_p=8.),2)==0.
    @test_throws ArgumentError LW.WaveModel(:acoustic;c=0)
    @test_throws ArgumentError LW.WaveModel(:langmuir;c=.2)
    @test_throws ArgumentError LW.wavenumber(ac,0)
    for model in (ac,la,al)
        m=LW.initial_modes(model,3;amplitude=.04,launch=:right)
        t=.37; x=.8; k=LW.wavenumber(model,3); w=LW.frequency(model,3)
        f=LW.field_values(model,m,LW.exact_state(model,m,t),x)
        sign=model.kind===:alfven ? -1 : 1
        @test f.perturbation ≈ sign*.04*cos(k*x-w*t)
        @test f.velocity ≈ .04*w/k*cos(k*x-w*t)
        @test f.displacement ≈ -.04/k*sin(k*x-w*t)
        left=LW.initial_modes(model,3;amplitude=.04,launch=:left)
        @test LW.field_values(model,left,LW.exact_state(model,left,t),x).perturbation ≈ sign*.04*cos(k*x+w*t)
        standing=LW.initial_modes(model,3;launch=:standing,neighbor=true)
        E=LW.energy(model,standing,LW.exact_state(model,standing,0.))
        @test LW.energy(model,standing,LW.exact_state(model,standing,t)) ≈ E
        T=2π/w
        ref=LW.exact_state(model,standing,T)
        errs=Float64[]
        for n in (32,64,128)
            sol=LW.solve_modes(model,standing;tmax=T,nsteps=n)
            push!(errs,maximum(abs,sol.y[:,:,end]-ref))
            @test sol.t[end]≈T
        end
        @test 12 < errs[1]/errs[2] < 20
        @test 12 < errs[2]/errs[3] < 20
        @test_throws ArgumentError LW.solve_modes(model,standing;tmax=T,nsteps=1)
        mktempdir() do folder
            sol=LW.solve_modes(model,m;tmax=T,nsteps=32)
            p=LW.write_wave_csv(joinpath(folder,"wave.csv"),sol;stride=5)
            @test startswith(readline(p),"model,c,omega_p,L,t,harmonic")
            @test length(readlines(p))==9 # t indices 1,6,11,16,21,26,31,33 + header
        end
    end
end
