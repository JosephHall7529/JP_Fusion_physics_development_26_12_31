using Test, LinearAlgebra
if !isdefined(@__MODULE__, :TokamakField)
    include(joinpath(@__DIR__,"..","src","TokamakField.jl"))
end
@testset "Circular tokamak field" begin
 B=TokamakField.tokamak_field(3.,1.,2.,1.,3.)
 x=[3.5,0.,.2]; b=B(x,0.)
 @test abs(dot(b,[.5,0.,.2]))<1e-12
 h=1e-5
 div=sum((B(x+h*[i==j ? 1. : 0. for i in 1:3],0.)[j]-B(x-h*[i==j ? 1. : 0. for i in 1:3],0.)[j])/(2h) for j in 1:3)
 @test abs(div)<1e-8
 l=TokamakField.fieldline(3.,.5,1.5,range(0,2π,length=1001))
 @test l.phi[end]≈3π
 @test maximum(abs.(hypot.(hypot.(l.r[1,:],l.r[2,:]).-3,l.r[3,:]).-.5))<1e-12
end
