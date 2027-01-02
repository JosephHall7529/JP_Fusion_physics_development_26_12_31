using Test, LinearAlgebra
if !isdefined(@__MODULE__, :Particles)
    include(joinpath(@__DIR__,"..","src","Particles.jl"))
end
@testset "Uniform magnetic field" begin
    r=zeros(3); v=[1.,0.3,0.2]; B=[0.,0.,1.]; E=zeros(3)
    for q in (-1.,1.)
        errors=Float64[]
        for n in (100,200,400)
            R,V=Particles.integrate_orbit(r,v,q,1.,E,B,2π/n,n)
            re,ve=Particles.exact_orbit(r,v,q,1.,1.,2π)
            push!(errors,norm(R[:,end]-re)+norm(V[:,end]-ve))
            @test maximum(abs.(sum(abs2,V;dims=1).-dot(v,v))) < 1e-12
        end
        @test errors[1]/errors[2] > 3.8
        @test errors[2]/errors[3] > 3.8
    end
    re,ve=Particles.exact_orbit(r,v,1.,1.,0.,2.)
    @test re≈2v
    @test ve≈v
end

# Exercise the exact VSCodium workflow (conflicting imports and repeated evaluation).
include(joinpath(@__DIR__, "session_namespace.jl"))
