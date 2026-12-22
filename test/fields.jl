using LinearAlgebra: tr, det
using Random: Xoshiro

@testset "Rollouts" begin
    A = [0. -2.; .5 .3]
    u0 = [1. 2. -1.; 0. 3. 4.]
    s = rollout(u->A*u,u0,10;every=3,dt=.1)
    @test s.t ≈ [0.,.3,.6,.9]
    @test size(s.U) == (2,3,4)
    @test all(s.U[:,:,j] ≈ A^(3j-3)*u0 for j in 1:4)
    # An in-place stepper must not rewrite u0 or the saved states.
    s = rollout(u->(u .*= 2),u0,3)
    @test u0 == [1. 2. -1.; 0. 3. 4.]
    @test all(s.U[:,:,j] == 2^(j-1)*u0 for j in 1:4)
    @test rollout(u->im*u,[1,2],2).U == [1 im -1; 2 2im -2]
    @test rollout(identity,[1.,2.],0).U == [1.; 2.;;]
    @test_throws ErrorException rollout(u->u.^2,[10.],20)
    for settings in ((;every=0),(;dt=0.),(;dt=NaN))
        @test_throws ArgumentError rollout(identity,u0,2;settings...)
    end
    @test_throws ArgumentError rollout(identity,u0,-1)
    @test_throws ArgumentError rollout(identity,[NaN],2)
end

@testset "Conservation and decay" begin
    t = 0:.5:2
    shape = [3. 1. 0.; 2. 1. 1.]
    U = cat((exp(-τ)*shape for τ in t)...;dims=3)
    functionals = (;mass=sum,corner=u->u[1,2]-u[2,1],still=u->0.,rising=u->1-u[2,2])
    r = field_trace(t,U;functionals...)
    @test r.values.mass ≈ 8exp.(-t)
    @test r.drift.mass ≈ exp.(-t).-1
    @test isempty(r.increases.mass)
    # Dividing by abs(F(0)) keeps the sign of the change for negative values.
    @test r.values.corner ≈ -exp.(-t)
    @test r.drift.corner ≈ 1 .- exp.(-t)
    @test r.increases.corner == 2:5
    @test r.drift.still == zeros(5)
    @test r.drift.rising ≈ 1 .- exp.(-t)
    @test field_trace(t,U,functionals).drift == r.drift
    @test isempty(field_trace(t,U,functionals;atol=2.).increases.corner)
    @test field_trace([0,1,2],[1. 1. 2.; 0. 1. 0.];peak=maximum,sum).increases ==
        (;peak=[3],sum=[2])
    @test field_trace([0,1],[1im 2im];norm=u->sum(abs2,u)).values.norm == [1,4]
    @test_throws ArgumentError field_trace(t,U)
    @test_throws ArgumentError field_trace(t[1:4],U;mass=sum)
    @test_throws ArgumentError field_trace(reverse(t),U;mass=sum)
    @test_throws ArgumentError field_trace(t,U;atol=-1.,mass=sum)
    @test_throws ArgumentError field_trace(t,U;bad=u->Inf)
end

@testset "Shell spectra" begin
    # Shell width is 2π/6, so mode numbers (3,1) lie at sqrt(3²+(1*6/2)²) = 4.24 shells.
    x,y = 6*(0:23)/24,2*(0:14)/15
    u = [2cos(2π*3a/6+2π*b/2)+.5 for a in x, b in y]
    s = shell_spectrum(u;lengths=(6,2))
    @test s.k ≈ 2π/6*(0:length(s.E)-1)
    @test s.E[5] ≈ 1 && s.E[1] ≈ .125
    @test sum(s.E) ≈ 1.125
    wave = [3cis(2π*3a/6-2π*2b/2) for a in x, b in y]
    @test shell_spectrum(wave;lengths=(6,2)).E[1+round(Int,hypot(3,6))] ≈ 4.5
    rng = Xoshiro(4)
    cases = (((9,),2.),((8,),5),((7,10),(3.,1.7)),((6,8),2π),((4,5,6),(1.,2.5,2.)))
    for (n,lengths) in cases, T in (Float64,ComplexF64,Float32)
        v = randn(rng,T,n)
        before = copy(v)
        s = shell_spectrum(v;lengths)
        # Rounding error scales with the precision of the field.
        rtol = 100eps(real(T))
        @test sum(s.E) ≈ sum(abs2,v)/2length(v) rtol=rtol
        @test v == before
        # A direct sum over grid points and modes checks the FFT binning.
        L = lengths isa Number ? map(_->lengths,n) : lengths
        E = zeros(length(s.E))
        for m in Iterators.product((-(j÷2):(j-1)÷2 for j in n)...)
            v̂ = sum(v[j]*cis(-2π*sum(m.*(Tuple(j).-1)./n)) for j in CartesianIndices(v))/length(v)
            E[1+floor(Int,sqrt(sum(abs2,m.*maximum(L)./L))+.5)] += abs2(v̂)/2
        end
        @test s.E ≈ E rtol=rtol
    end
    @test_throws ArgumentError shell_spectrum(u;lengths=(1.,2.,3.))
    @test_throws ArgumentError shell_spectrum(u;lengths=(1.,))
    @test_throws ArgumentError shell_spectrum(u;lengths=(1.,-2.))
    @test_throws ArgumentError shell_spectrum([1.,NaN];lengths=1.)
    @test_throws ArgumentError shell_spectrum(zeros(2,2,2,2);lengths=1.)
end

@testset "Dispersion relations" begin
    ks = 0:.05:1.5
    d = dispersion(k->k^2-k^4,ks)
    @test size(d.eigenvalues) == (1,length(ks))
    @test vec(d.growth) ≈ ks.^2-ks.^4
    @test all(iszero,d.frequency)
    # uₜ = −3uₓ + .1uₓₓ carries crests to the right at speed 3.
    d = dispersion(k->-3im*k-.1k^2,ks)
    @test vec(d.frequency) ≈ 3ks
    @test vec(d.growth) ≈ -.1ks.^2
    J,D = [1. -1.; 3. -2.],[1. 0.; .2 20.]
    d = dispersion(k->J-k^2*D,ks)
    for (k,λ) in zip(ks,eachcol(d.eigenvalues))
        A = J-k^2*D
        # Equal growth rates list the positive frequency, so the negative imaginary part, first.
        root = conj(sqrt(complex(tr(A)^2/4-det(A))))
        @test λ ≈ [tr(A)/2+root,tr(A)/2-root]
    end
    @test d.growth[1,1]<0 && maximum(d.growth)>0
    @test issorted(d.growth[:,end];rev=true)
    @test d.frequency[:,1] ≈ [1,-1]*sqrt(3)/2
    # Rotating shallow water waves share one decay rate, so only roundoff separates the rows.
    d = dispersion(k->[-.1k^2 1 -im*k; -1 -.1k^2 0; -im*k 0 -.1k^2],ks)
    @test d.frequency ≈ [1,0,-1]*sqrt.(1 .+ks.^2)'
    @test d.growth ≈ [1,1,1]*(-.1ks.^2)'
    # The sign of zero is not a difference in growth either.
    @test vec(dispersion(k->[im*k 0; 0 complex(-0.,-k)],2.).frequency) == [2,-2]
    @test_throws ArgumentError dispersion(identity,Float64[])
    @test_throws ArgumentError dispersion(k->1/k,0:2)
    @test_throws DimensionMismatch dispersion(k->ones(2,3),0:2)
end

@testset "Phase-space functions" begin
    # A chirped packet moving right at 9 exceeds π/2dx = 7.9, where a plain grid aliases.
    n,dx = 160,.2
    x = dx*(0:n-1)
    x0,p0,a,b = 17.3,9.,.3,.1
    ψ = [(2a/π)^.25*cis(p0*z)*exp(-(a+im*b)*(z-x0)^2) for z in x]
    w = wigner(ψ;dx)
    @test w.p ≈ 2π/(n*dx)*(-n÷2:n÷2-1)
    exact = [exp(-2a*(z-x0)^2-(q-p0+2b*(z-x0))^2/2a)/π for z in x, q in w.p]
    @test w.W ≈ exact atol=1e-10
    # Both windows are Gaussian, so the overlap has a closed form.
    chirpless = [(2a/π)^.25*cis(p0*z)*exp(-a*(z-x0)^2) for z in x]
    v,width = 1/2a,1.2
    h = husimi(chirpless;dx,width)
    blur = v+width^2
    exact = [sqrt(v)*width/(π*blur)*exp(-((z-x0)^2+v*width^2*(q-p0)^2)/blur) for z in x, q in h.p]
    @test h.Q ≈ exact atol=1e-10
    rng = Xoshiro(7)
    for m in (15,16), T in (Float64,ComplexF64)
        noise = randn(rng,T,m)
        before = copy(noise)
        w,h = wigner(noise;dx=.3),husimi(noise;dx=.3,width=.7)
        dp = 2π/(.3m)
        @test w.p == h.p
        @test vec(sum(w.W;dims=2))*dp ≈ abs2.(noise)
        momentum = [abs2(.3sum(noise.*cis.(-q.*(.3:.3:.3m))))/2π for q in w.p]
        @test vec(sum(w.W;dims=1))*.3 ≈ momentum
        @test all(>=(0),h.Q)
        @test sum(h.Q)*.3dp ≈ .3sum(abs2,noise)
        @test noise == before
    end
    # The midpoint between two packets separated by 8 oscillates with momentum period 2π/8.
    packets = [exp(-(z-16)^2)+exp(-(z-24)^2) for z in x]
    w = wigner(packets;dx)
    row = w.W[1+round(Int,20/dx),:]
    @test row ≈ [2cos(8q)*exp(-q^2/2)/sqrt(2π) for q in w.p] atol=1e-10
    @test minimum(row) < -.5
    @test_throws ArgumentError wigner([1.];dx=1.)
    @test_throws ArgumentError wigner(ψ;dx=0.)
    @test_throws ArgumentError husimi(ψ;dx,width=-1.)
    @test_throws ArgumentError husimi([1.,Inf];dx,width=1.)
end

@testset "Madelung fluid" begin
    for n in (64,65)
        dx = 3/n
        q = 2π/3
        x = dx*(0:n-1)
        ψ = [(1+.3cos(q*z))*cis(2q*z+.4sin(q*z)) for z in x]
        m = madelung(ψ;dx)
        @test m.density ≈ (1 .+ .3cos.(q*x)).^2
        @test m.velocity ≈ 2q .+ .4q*cos.(q*x)
        @test m.current ≈ m.density.*m.velocity
    end
    x = 2π*(0:15)/16
    m = madelung(sin.(x).+cos.(8x)./4;dx=x[2])
    @test all(<(1e-14),abs.(m.current))
    m = madelung(sin.(x);dx=x[2])
    @test findall(isnan,m.velocity) == [1,9]
    @test_throws ArgumentError madelung(sin.(x);dx=-1.)
    @test_throws ArgumentError madelung(sin.(x);dx=.1,cutoff=1.)
end

@testset "Field plots" begin
    x,y,t = 0:.5:2,[0.,1.,3.],0:3
    A = [a+10b for a in x, b in y]
    p = field_plot(x,y,A)
    @test p[1][1][:z].surf == A'
    @test p[1][:aspect_ratio] == :equal
    U = [a-2τ for a in x, τ in t]
    p = spacetime_plot(t,x,U;title="Drift",colorbar=false,ylims=(0,2))
    @test p[1][1][:z].surf == U'
    @test (p[1][1][:x],p[1][1][:y]) == (x,t)
    @test (p[1][:title],p[1][:colorbar],p[1][:yaxis][:lims]) == ("Drift",:none,(0,2))
    @test_throws DimensionMismatch spacetime_plot(x,t,U)
    @test_throws DimensionMismatch field_plot(x,y,A')
    @test_throws ArgumentError field_plot(reverse(x),y,A)
    @test_throws ArgumentError field_plot(x,y,im*A)
    @test_throws ArgumentError field_plot(x,y,fill(NaN,5,3))
    @test field_plot(x,y,ones(5,3))[1][:clims] == (.5,1.5)
    mktempdir() do dir
        path = joinpath(dir,"field.gif")
        # A frame without finite values can only be drawn with the shared limits.
        V = cat(A,NaN*A;dims=3)
        @test animate_field([0.,1.],x,y,V,path) == path
        @test read(path,3) == codeunits("GIF")
        @test_throws DimensionMismatch animate_field([0.],x,y,V,path)
        @test_throws ArgumentError animate_field([0.,1.],x,y,V,path;fps=0)
    end
    r = field_trace(t,U;mass=sum,square=u->sum(abs2,u))
    p = trace_plot(r)
    @test p[1][1][:y] == r.drift.mass
    @test p[1][end][:x] == [2,3]
    # The squares repeat at t = 1, where the zero drift is drawn on the floor.
    @test r.drift.square == [0,0,16/3,16]
    @test p[2][2][:y] ≈ [-17,log10(16/3),log10(16)]
    s = (;k=0:3,E=[1.,4.,0.,4/9])
    p = shell_plot(s;slopes=(-1,))
    @test p[1][1][:x] == [1,3]
    @test p[1][2][:y] ≈ [4,4/3]
    @test length(shell_plot([s,s];labels=["a","b"])[1].series_list) == 2
    @test_throws DimensionMismatch shell_plot([s,s];labels=["a"])
    @test_throws ArgumentError shell_plot((;k=0:1,E=[1.,0.]))
    p = dispersion_plot(dispersion(k->k^2-k^4,0:.5:1))
    @test p[1][1][:y] ≈ [0,3/16,0]
    @test p[1][:title] == "Largest growth 0.188 at k = 0.5"
    @test p[1][:yaxis][:lims][2] > 3/16
    p = dispersion_plot(dispersion(k->-3im*k-k^2,0:2))
    @test p[1][1][:y] ≈ [0,-1,-4] && p[2][1][:y] ≈ [0,3,6]
    p = branch_plot([0.,1.,.5],[1.,2.,3.],[true,true,false])
    @test p[1][1][:y] == [1,2,3]
    @test isequal(p[1][2][:y],[1.,2.,NaN])
    @test length(branch_plot(1:3,ones(3,2),trues(3,2))[1].series_list) == 4
    @test_throws DimensionMismatch branch_plot(1:3,1:3,[true])
end
