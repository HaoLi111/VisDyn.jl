using LinearAlgebra, Random

@testset "POD" begin
    phase = 2π*(0:39)/40
    Q = Matrix(qr(randn(Xoshiro(1),35,2)).Q)
    average = reshape(collect(1.:35),5,7)
    U = average.+reshape(Q*[3cos.(phase)';sin.(phase)'],5,7,40)
    p = pod(U;rank=2)
    @test p.mean ≈ average
    @test p.singular_values[1:2] ≈ [3,1].*sqrt(20)
    @test p.energy[1:2] ≈ [.9,.1] && sum(p.energy) ≈ 1
    @test size(p.modes)==(5,7,2) && size(p.coefficients)==(2,40)
    @test abs.(reshape(p.modes,35,2)'*Q) ≈ I
    @test p.mean.+reshape(reshape(p.modes,35,2)*p.coefficients,5,7,40) ≈ U
    z = pod(cis(.4).*U;rank=3,center=false)
    @test z.mean == zeros(5,7) && z.singular_values ≈ pod(U;center=false).singular_values
    @test reshape(z.modes,35,3)*z.coefficients ≈ reshape(cis(.4).*U,35,40)
    @test all(iszero,pod(ones(4,3)).energy)
    @test_throws ArgumentError pod(U;rank=36)
    @test_throws ArgumentError pod([1.,2.])
    @test_throws ArgumentError pod([1. NaN;0. 1.])
end

@testset "DMD and residuals" begin
    # One coordinate gives λ = ⟨y,x⟩/⟨x,x⟩ = 8/5 and residual ‖(.4,−.2)‖/√5 by hand.
    d = dmd([1. 2. 3.],.5;rank=1)
    @test only(d.eigenvalues) ≈ 1.6 && only(d.rates) ≈ 2log(1.6)
    @test only(d.residual) ≈ .2
    @test d.modes*d.amplitudes ≈ [1]
    λ = [.95cis(-.3),.95cis(.3),.8]
    a,b,c = eachcol(randn(Xoshiro(2),12,3))
    U = real(stack(2real((a+im*b)*λ[2]^n)+c*λ[3]^n for n in 0:29))
    d = dmd(reshape(U,3,4,30),.1;rank=3)
    order = sortperm(d.eigenvalues;by=angle)[[1,3,2]]
    @test d.eigenvalues[order] ≈ λ
    @test d.rates[order] ≈ [10log(.95)-3im,10log(.95)+3im,10log(.8)]
    @test maximum(d.residual)<1e-10
    @test size(d.modes)==(3,4,3)
    M = reshape(d.modes,12,3)
    @test abs(dot(M[:,order[2]],normalize(a+im*b))) ≈ 1
    @test M*(d.amplitudes.*d.eigenvalues.^(0:29)') ≈ U
    turned = dmd(U.*cis.(.2*(0:29)'),.1;rank=3)
    @test sort(turned.eigenvalues;by=angle) ≈ sort(λ.*cis(.2);by=angle)
    # Compare with left eigenvectors of the full least-squares propagator.
    X = randn(Xoshiro(3),3,41)
    for n in 1:40
        X[:,n+1] = [.9 .5 0;0 .7 .3;0 0 .4]*X[:,n]+.2X[:,n+1]
    end
    x,y = X[:,1:end-1],X[:,2:end]
    E = eigen(transpose(y*pinv(x)))
    d = dmd(X,1.;rank=3)
    for (value,g) in zip(E.values,eachcol(E.vectors))
        i = argmin(abs.(d.eigenvalues.-value))
        @test d.eigenvalues[i] ≈ value
        @test d.residual[i] ≈ norm(transpose(g)*y-value*transpose(g)*x)/norm(transpose(g)*x)
        @test d.residual[i]>.05
    end
    noise = randn(Xoshiro(4),10,6)
    @test maximum(dmd(noise,1.;rank=5).residual)<1e-10
    @test minimum(dmd(noise,1.;rank=2).residual)>.1
    @test_throws ArgumentError dmd(noise,1.;rank=6)
    @test_throws ArgumentError dmd(noise,0.;rank=2)
    @test_throws ArgumentError dmd(U,1.;rank=8)
    # Rank two data in single precision has a noise floor near 1e-7, not 1e-16.
    U = [sin(a)*exp(-.1b)+.3cos(2a)*exp(-.2b) for a in 2π*(0:63)/64,b in 0:20]
    @test dmd(Float32.(U),1.;rank=2).eigenvalues ≈ exp.([-.2,-.1])
    @test_throws ArgumentError dmd(Float32.(U),1.;rank=3)
end

@testset "Spectral POD" begin
    dt,N = .05,64
    t = dt*(0:255)
    Q = Matrix(qr(randn(Xoshiro(5),15,2)).Q)
    f = [5,12]./(N*dt)
    U = 2 .+Q*[3cos.(2π*f[1]*t)';cos.(2π*f[2]*t.+1)']
    s = spod(reshape(U,5,3,256),dt;segment=N)
    @test s.blocks==7 && s.freq[6]≈f[1] && length(s.freq)==33 && s.freq[end]≈1/2dt
    @test sum(s.energies)*s.df ≈ (9+1)/2
    # A Hann window puts 2/3 of a centred tone in its bin and 1/6 in each neighbour.
    @test s.energies[1,5:7].*s.df ≈ 9/2 .*[1/6,2/3,1/6]
    @test s.energies[1,13]*s.df ≈ 1/3
    @test size(s.modes)==(5,3,3,33)
    @test abs(dot(vec(s.modes[:,:,1,6]),Q[:,1])) ≈ 1
    @test abs(dot(vec(s.modes[:,:,1,13]),Q[:,2])) ≈ 1
    x = 2π*(0:15)/16
    wave = [cos(3a-2π*f[1]*b) for a in x,b in t]
    @test abs(dot(spod(wave,dt;segment=N).modes[:,1,6],cis.(-3x)))/4 ≈ 1
    c = spod([cis(3a-2π*f[1]*b) for a in x,b in t],dt;segment=N)
    @test c.freq[argmax(c.energies[1,:])] ≈ -f[1]
    @test sum(c.energies)*c.df ≈ 16
    # For any signal the total is the block average of the window-weighted variance.
    X = randn(Xoshiro(6),6,50)
    Y = abs2.(X.-sum(X;dims=2)./50)
    for n in (14,15)
        s = spod(X,.2;segment=n,overlap=n-10)
        w = sinpi.((0:n-1)./n).^4
        @test sum(s.energies)*s.df ≈ sum(sum(Y[:,i.+(1:n)]*w) for i in 0:10:30)/4sum(w)
        tone = spod(cis.((1:3).+2π*3/(n*dt)*t'),dt;segment=n)
        @test tone.freq[argmax(tone.energies[1,:])] ≈ 3/(n*dt)
    end
    @test_throws ArgumentError spod(X,.2;segment=51)
    @test_throws ArgumentError spod(X,.2;segment=50)
    @test_throws ArgumentError spod(X,.2;segment=15,rank=7)
    @test_throws ArgumentError spod(X,-1.;segment=15)
end

@testset "Comoving frames" begin
    L = 3.
    f(x) = exp(sin(2π*x/L))+.3cos(4π*x/L+1)
    s = 4.7*sin.(range(0,4,length=61)).+range(0,2,length=61)
    s = collect(s)
    for n in (48,45)
        x = L*(0:n-1)/n
        U = [f(a-b) for a in x,b in s]
        shifts = track_shift(U,L)
        @test shifts ≈ s atol=1e-10
        V = comove(U,shifts,L)
        @test eltype(V)==Float64 && maximum(abs,V.-U[:,1])<1e-9
        @test pod(U;center=false).energy[1]<.99
        @test pod(V;center=false).energy[1] ≈ 1
        @test track_shift(cis(.7).*U,L) ≈ s atol=1e-10
        W = [cis(2π*3(a-b)/L) for a in x,b in s]
        @test comove(W,s,L) ≈ repeat(W[:,1],1,61)
    end
    nyquist = repeat((-1.).^(0:7),1,3)
    @test comove(nyquist,[0.,L/16,L/8],L) ≈ nyquist.*[1 0 -1] atol=1e-12
    @test comove(1im*nyquist,[0.,L/16,L/8],L) ≈ 1im*nyquist.*[1 0 -1] atol=1e-12
    # A wave packet whose phase rotates moves with its intensity.
    x,c = 20*(0:63)/64,2π/5
    ψ = [exp(4cos(2π*(a-c*b)/20))*cis(c*a-3b) for a in x,b in 0:.5:9]
    s = track_shift(abs2.(ψ),20)
    @test s ≈ c*(0:.5:9)
    @test pod(comove(ψ,s,20);center=false).energy[1] ≈ 1
    @test_throws ArgumentError track_shift(nyquist,L)
    @test_throws ArgumentError track_shift(fill(.1,9,4),L)
    @test_throws ArgumentError track_shift(fill(.1f0,47,3),L)
    @test_throws ArgumentError track_shift(rand(8,2),0.)
    @test_throws DimensionMismatch comove(nyquist,[0.],L)
    @test_throws ArgumentError comove(nyquist,[0.,NaN,0.],L)
end

@testset "Pseudospectra" begin
    λ = [1+2im,-1.,-.5-1im,2.]
    Q = Matrix(qr(randn(Xoshiro(7),ComplexF64,4,4)).Q)
    x,y = -2:.5:3,-1.5:.5:2.5
    distance = [minimum(abs.(complex(a,b).-λ)) for a in x,b in y]
    s = pseudospectrum(Q*Diagonal(λ)*Q',x,y)
    @test s.sigma ≈ distance atol=1e-7
    @test sort(s.eigenvalues;by=real) ≈ sort(λ;by=real)
    J = diagm(1=>ones(14))
    r = .3:.2:1.1
    j = pseudospectrum(J,r,[0.,.2])
    @test j.sigma ≈ [last(svdvals(complex(a,b)*I-J)) for a in r,b in (0.,.2)] rtol=1e-6
    @test j.sigma[1,1]<.3^14
    @test pseudospectrum(J,[0.],[0.]).sigma[1]==0
    @test only(pseudospectrum(Diagonal(range(-1,1,201)),[0.],[3.]).sigma) ≈ 3
    A = randn(Xoshiro(8),30,30)
    direct = [last(svdvals(complex(a,b)*I-A)) for a in (-1.,2.),b in (0.,.7,9.)]
    @test pseudospectrum(A,[-1.,2.],[0.,.7,9.]).sigma ≈ direct rtol=1e-6
    @test_throws ArgumentError pseudospectrum(ones(2,3),x,y)
    @test_throws ArgumentError pseudospectrum(J,Float64[],y)
    @test length(repr("image/png",pseudospectrum_plot(s)))>1000
    @test length(repr("image/png",mode_plot(pod(randn(Xoshiro(9),20,9)))))>1000
    @test_throws ArgumentError mode_plot(pod(rand(3,4,5)))
end

# Exact solutions: Fourier modes for heat, Cole–Hopf for Burgers and Hirota for KdV.
heat(x,t) = sum(a*exp(-.1k^2*t)*sin(k*x+p) for (a,k,p) in ((1,1,0),(.8,2,1),(.6,3,2)))
function burgers(x,t;ν=.1)
    m = ((.5,1,0),(.25,2,1),(.1,3,2))
    h = 1+sum(a*exp(-ν*k^2*t)*cos(k*x+p) for (a,k,p) in m)
    2ν*sum(a*k*exp(-ν*k^2*t)*sin(k*x+p) for (a,k,p) in m)/h
end
function two_solitons(x,t;k=(1.,.6))
    p,q = k[1]*x-k[1]^3*t,k[2]*(x-4)-k[2]^3*t
    w = (1.,exp(p),exp(q),((k[1]-k[2])/(k[1]+k[2]))^2*exp(p+q))
    m = (0.,k[1],k[2],k[1]+k[2])
    2*(sum(w.*m.^2)/sum(w)-(sum(w.*m)/sum(w))^2)
end
soliton(x,t) = sech((x-t)/2)^2/2
noisy(U) = U.+.01*norm(U)/sqrt(length(U)).*randn(Xoshiro(10),size(U))
nonzero(r) = Dict(l=>c for (l,c) in zip(r.labels,r.coefficients) if c!=0)

@testset "Weak-form equation discovery" begin
    @test VisDyn.bump.(.3,2,0:4) ≈ [.91^2,-4*.3+4*.3^3,-4+12*.09,24*.3,24]
    @test VisDyn.bump(1.2,2,0)==0
    # (1-s²)^q = (1-s)^q (1+s)^q and Leibniz' rule, with factors beyond the Int64 range.
    falling(d) = prod(30.:-1:31-d;init=1.)
    @test VisDyn.bump(.5,30,10) ≈ sum((-1)^j*binomial(10,j)*falling(j)*falling(10-j)*
                                       .5^(30-j)*1.5^(20+j) for j in 0:10) rtol=1e-6
    x,t = range(0,2π,129)[1:128],range(0,3,100)
    s,τ = range(-22,22,220),range(-12,12,160)
    for (x,t,f,truth) in ((x,t,heat,Dict("u_xx"=>.1)),
                          (x,t,burgers,Dict("u_xx"=>.1,"(u^2)_x"=>-.5)),
                          (s,τ,two_solitons,Dict("u_xxx"=>-1.,"(u^2)_x"=>-3.)))
        U = [f(a,b) for a in x,b in t]
        for (V,rtol,residual) in ((U,1e-5,1e-5),(noisy(U),.01,.06))
            r = distill(t,x,V)
            fit = nonzero(r)
            @test keys(fit)==keys(truth)
            @test all(isapprox(fit[l],truth[l];rtol) for l in keys(truth))
            @test r.residual<residual && r.condition<100
        end
    end
    # Changing units rescales the coefficients but not the selection.
    U = [1000burgers(a,b) for a in x,b in t]
    fit = nonzero(distill(60t,x,U))
    @test keys(fit)==Set(["u_xx","(u^2)_x"])
    @test 60fit["u_xx"] ≈ .1 rtol=1e-5
    @test 60000fit["(u^2)_x"] ≈ -.5 rtol=1e-5
    # A single wave of unit speed satisfies u_t = -u_x and KdV, hence every mixture of them.
    U = [soliton(a,b) for a in s,b in τ]
    r = distill(τ,s,U)
    @test nonzero(r)["u_x"] ≈ -1 && r.residual<1e-8 && r.condition>1e8
    fit = nonzero(distill(τ,s,U;orders=(3,1),powers=(1,2),threshold=0.))
    @test fit["u_x"]+fit["u_xxx"] ≈ -1 atol=1e-5
    @test fit["(u^2)_x"] ≈ 3fit["u_xxx"] atol=1e-5
    U = [1.5/.7+cos(a)*exp(-.7b) for a in x,b in t]
    r = distill(t,x,U;orders=0:2,source=true)
    @test last(r.terms)==(0,0) && keys(nonzero(r))==Set(["1","u"])
    @test r.coefficients[[1,end]] ≈ [-.7,1.5] rtol=1e-6
    # The free Schrödinger equation has an imaginary coefficient.
    U = [sum(a*cis(k*y-k^2*b) for (a,k) in ((1,1),(.5,-2),(.4,3))) for y in x,b in t]
    r = distill(t,x,U;powers=1)
    @test r.coefficients ≈ [0,0,1im,0,0] atol=1e-5
    @test iszero(distill(t,x,U;powers=1,threshold=1e6).coefficients)
    @test_throws DimensionMismatch distill(x,t,U)
    @test_throws ArgumentError distill(t.^2,x,U)
    @test_throws ArgumentError distill(t,x,U;powers=0:1)
    @test_throws ArgumentError distill(t,x,U;halfwidth=(64,10))
    @test_throws ArgumentError distill(t,x,U;degree=4)
    @test_throws ArgumentError distill(t,x,U;tests=(2,5))
    @test_throws ArgumentError distill(t,x,U;tests=(1,24))
    @test_throws ArgumentError distill(t,x,zero(U))
end

@testset "Prediction scores" begin
    x,t = 2π*(0:31)/32,0:.5:2
    R = [cos(3a+b) for a in x,b in t]
    r = field_score(t,R.*[1.,1.1,.7,1.5,1.]',R)
    @test r.error ≈ [0,.1,.3,.5,0] atol=1e-12
    @test r.horizon==1.5
    @test ismissing(field_score(t,R,R).horizon) && field_score(t,R,R).spectrum_error<1e-12
    @test r.reference_spectrum[4] ≈ .5
    @test sum(field_score(t,R.+.2,R).spectrum) ≈ .54
    @test field_score(t,2R,R).spectrum_error ≈ log10(4)
    r = field_score(t,2R.+.01*cos.(10x),R;cutoff=1e-6)
    @test r.spectrum_error ≈ sqrt((log10(4)^2+log10(100)^2)/2)
    U = copy(R)
    U[1,3] = NaN
    @test field_score(t,U,R).horizon==1.
    @test isnan(field_score(t,U,R).spectrum_error)
    # On a 2 by 1 box, 1.5 and 1 cycles per unit length fall in shells 3 and 2, and the
    # oblique wave has radius √(3²+2²) ≈ 3.6.
    plane = [cos(2π*1.5a)+2cos(2π*b)+4cos(2π*(1.5a-b)) for a in 2*(0:31)/32,b in (0:15)/16,_ in t]
    e = field_score(t,plane,plane).spectrum
    @test e ≈ [0,0,2,.5,8,0,0,0,0,0,0,0,0,0,0,0,0] atol=1e-12
    for lengths in (7.,(7.,7.))
        e = field_score(t,plane,plane;lengths).spectrum
        @test e ≈ [0,2,0,8.5,0,0,0,0,0] atol=1e-12
    end
    @test_throws DimensionMismatch field_score(t,R[:,1:4],R)
    @test_throws ArgumentError field_score(t,R,zero(R))
    @test_throws ArgumentError field_score(t,R,R;threshold=0)
    @test_throws ArgumentError field_score(t,R,R;cutoff=1)
    @test_throws ArgumentError field_score(t,plane,plane;lengths=(1,1,1))
end
