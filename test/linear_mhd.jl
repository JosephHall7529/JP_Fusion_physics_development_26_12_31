using Test, LinearAlgebra
if !isdefined(@__MODULE__, :LinearMHD)
    include(joinpath(@__DIR__,"..","src","LinearMHD.jl"))
end
const LM=LinearMHD

@testset "Oblique linear ideal MHD" begin
    for theta in (0.,0.001,30.,45.,89.999,90.), (cs,va) in ((.7,1.5),(1.5,.7),(1.,1.))
        model=LM.MHDModel(cs=cs,va=va,theta=theta)
        A=LM.matrix(model); sp=LM.speeds(model)
        @test issymmetric(A)
        @test eigvals(Symmetric(A)) ≈ sort([sp.fast,-sp.fast,sp.slow,-sp.slow,sp.alfven,-sp.alfven]) atol=1e-12
        pairs=[LM.eigenmode(model,b,d) for b in (:fast,:slow,:alfven) for d in (1,-1)]
        V=hcat([p.vector for p in pairs]...)
        @test V'*V ≈ Matrix{Float64}(I,6,6) atol=1e-12
        for p in pairs
            @test A*p.vector ≈ p.lambda*p.vector atol=1e-12
        end
        @test LM.eigenmode(model,:alfven).vector[1]==0
        @test LM.eigenmode(model,:alfven).vector[2]==0
        if theta==90
            @test sp.slow==sp.alfven==0.
            @test sp.fast≈hypot(cs,va)
        end
    end
    m=LM.MHDModel(theta=47.)
    modes=[LM.MHDMode(3,LM.initial_state(m;fast=.04,slow=.02,alfven=.01)),
           LM.MHDMode(5,LM.initial_state(m;fast=.03,launch=:standing))]
    T=2π/(LM.wavenumber(m,5)*LM.speeds(m).fast)
    ref=LM.exact_state(m,modes,T)
    E0=LM.energy(LM.exact_state(m,modes,0.))
    @test LM.energy(ref)≈E0
    errs=[maximum(abs,LM.solve_modes(m,modes;tmax=T,nsteps=n).y[:,:,end]-ref) for n in (32,64,128)]
    @test 12<errs[1]/errs[2]<20
    @test 12<errs[2]/errs[3]<20
    @test_throws ArgumentError LM.solve_modes(m,modes;tmax=T,nsteps=1)
    f=LM.field_values(m,modes,ref,1.)
    @test f.magnetic[1]==0.
    mktempdir() do folder
        sol=LM.solve_modes(m,modes;tmax=T,nsteps=8)
        out=LM.write_mhd_csv(joinpath(folder,"run.csv"),sol;stride=3)
        @test length(readlines(out))==9 # 4 times × 2 harmonics + header
    end
end
