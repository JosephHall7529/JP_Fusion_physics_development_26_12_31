using Test
using JPFusionPhysics: NTM
@testset "Dimensional NTM" begin
    p=NTM.Parameters(rs=0.35,eta=1e-7,delta=-5.,A=0.5,wd=0.02)
    lo,hi=NTM.equilibria(p)
    @test NTM.rate(lo,p) ≈ 0 atol=1e-12
    @test NTM.rate(hi,p) ≈ 0 atol=1e-12
    @test NTM.rate(0.02,p)>0
    @test NTM.evolve(0.001,p;steps=1000).w[end]==0
    @test NTM.fit_saturation([hi],p.wd) ≈ 0.1
    @test NTM.resonances([0.,1.],[1.,2.],3,2)==[0.5]
    @test NTM.flattening_width(16.,1.,1.,1.) ≈ 2
end
