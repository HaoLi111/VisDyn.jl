using LinearAlgebra: Diagonal, diag, dot, eigvals, eigvecs, mul!, norm, qr, svdvals

@testset "Tangent dynamics" begin
    # Distance between two directions, which are defined up to sign.
    mismatch(a,b) = norm(a/norm(a)-sign(dot(a,b))*b/norm(b))
    # Independent subspace angle from orthonormal bases, with the residual for small angles.
    function basis_angle(A,B)
        P,Q = Matrix(qr(A).Q),Matrix(qr(B).Q)
        atan(minimum(svdvals(Q-P*(P'Q))),maximum(svdvals(P'Q)))
    end
    henon(u;a=1.4,b=.3) = [1-a*u[1]^2+u[2],b*u[1]]

    @testset "Tangent growth: cat map" begin
        A = [2. 1.;1. 1.]
        exact = log.([(3+√5)/2,(3-√5)/2])
        wrapped = tangent_spectrum(u->mod.(A*u,1),[.1,.7];k=2,blocks=60,interval=1,warmup=20,
                                   jvp=(u,v)->A*v,vectors=true)
        # The origin is a fixed point, so differences need no torus wrap there.
        lifted = tangent_spectrum(u->A*u,zeros(2);k=2,blocks=60,interval=1,warmup=20,vectors=true)
        for trace in (wrapped,lifted)
            @test trace.exponents ≈ exact atol=1e-8
            c = covariant_vectors(trace)
            @test size(c.vectors)==(2,2,45) && length(c.angles)==length(c.t)==45
            for (j,μ) in enumerate(exp.(exact)), v in eachcol(c.vectors[:,j,:])
                @test mismatch(v,[1.,μ-2]) < 1e-7
                @test norm(v) ≈ 1
            end
            @test all(≈(π/2;atol=1e-7),c.angles)
        end
    end

    @testset "Covariant vectors of a non-normal map" begin
        # Unsorted diagonal: the eigenvectors are neither orthogonal nor coordinate axes.
        A = [.4 1. -2.;0. 2. .7;0. 0. 1.1]
        order = [2,3,1]
        E = eigvecs(A)[:,sortperm(eigvals(A);rev=true)]
        trace = tangent_spectrum(u->A*u,zeros(3);k=3,blocks=160,interval=.5,substeps=2,vectors=true)
        @test trace.exponents ≈ log.(diag(A)[order])./.5 atol=1e-8
        @test trace.t == 1.:160.
        # The orthogonal frame alone is wrong for every direction after the first.
        @test mismatch(trace.Q[:,2,end],E[:,2]) > .1
        for split in 1:2
            c = covariant_vectors(trace;split,discard=80)
            @test all(mismatch(c.vectors[:,j,b],E[:,j])<1e-7 for j in 1:3, b in 1:80)
            @test all(≈(basis_angle(E[:,1:split],E[:,split+1:3]);atol=1e-8),c.angles)
        end
        @test covariant_vectors(trace).split == 2
        leading = tangent_spectrum(u->A*u,zeros(3);k=2,blocks=80,interval=1,vectors=true)
        @test mismatch(covariant_vectors(leading;split=1).vectors[:,2,1],E[:,2]) < 1e-7
        # Nearly parallel eigenvectors keep their small angle.
        B = [2. 1e5;0. .5]
        near = tangent_spectrum(u->B*u,zeros(2);k=2,blocks=60,interval=1,vectors=true,
                                jvp=(u,v)->B*v)
        @test covariant_vectors(near).angles[1] ≈ atan(1.5e-5) rtol=1e-8
    end

    @testset "Tangent growth on moving states" begin
        J(u) = [-2.8u[1] 1.;.3 0.]
        trace = tangent_spectrum(henon,[.1,.1];k=2,blocks=4000,interval=.5,substeps=2,vectors=true)
        @test all(≈(log(.3)/.5;atol=1e-6),sum(trace.rates;dims=1))
        @test trace.exponents[1] ≈ .419/.5 atol=.02
        @test trace.running[:,3] ≈ sum(trace.rates[:,1:3];dims=2)/3
        @test trace.U[:,2] ≈ henon(henon(trace.U[:,1]))
        brief = tangent_spectrum(henon,[.1,.1];k=1,blocks=2,interval=1,substeps=2,warmup=3,
                                 vectors=true)
        @test brief.U[:,1] == foldl((u,_)->henon(u),1:8;init=[.1,.1])
        # A saved vector maps onto the next one and grows at its exponent along the orbit.
        c = covariant_vectors(trace;discard=50)
        M(b) = J(henon(trace.U[:,b]))*J(trace.U[:,b])
        pushed = [M(b)*c.vectors[:,j,b] for j in 1:2, b in 1:size(c.vectors,3)-1]
        @test all(mismatch(pushed[j,b],c.vectors[:,j,b+1])<1e-6 for j in 1:2, b in axes(pushed,2))
        @test vec(sum(log.(norm.(pushed));dims=2))./size(pushed,2) ≈ trace.exponents atol=.02
        @test all(b->c.angles[b]≈basis_angle(c.vectors[:,1:1,b],c.vectors[:,2:2,b]),1:100)

        flow(u) = VisDyn.rk4_step(lorenz,u,0.,.005,.005)
        trace = tangent_spectrum(flow,ones(3);k=3,blocks=20000,interval=.005,substeps=10)
        # The flow contracts volume at a constant rate, up to the RK4 truncation error.
        @test sum(trace.exponents) ≈ -(10+1+8/3) atol=1e-5
        @test trace.exponents ≈ [.906,0.,-14.57] atol=.02
        @test trace.exponents ≈ lyapunov_spectrum(lorenz,ones(3);steps=5000) atol=.03
        @test kaplan_yorke(trace.exponents) ≈ 2.062 atol=.003
        @test !hasproperty(trace,:Q)
    end

    @testset "Tangent growth near zero" begin
        # Deviations from a base state settle at zero, but rounding stays at the base scale.
        W,base = [.5 .1;0. .3],[1.,2.]
        deviation(u) = tanh.(W*u+base)-tanh.(base)
        trace = tangent_spectrum(deviation,ones(2);k=2,blocks=200,interval=1)
        @test trace.exponents ≈ log.([.5,.3].*sech.(base).^2) atol=1e-7
        # Units must not matter, so the shift follows the size of the state.
        small = tangent_spectrum(u->1e-8deviation(1e8u),fill(1e-8,2);k=2,blocks=200,interval=1)
        @test small.exponents ≈ trace.exponents atol=1e-7
        decay = tangent_spectrum(u->.5u,ones(2);k=2,blocks=2000,interval=1)
        @test decay.exponents ≈ fill(log(.5),2)
        # This orbit passes the critical point of a one-dimensional map at distance 3e-7.
        critical(u) = 1 .-2u.^2
        x = sqrt(.5)+1e-7
        trace = tangent_spectrum(critical,[x];k=1,blocks=2,interval=1,warmup=0)
        @test vec(trace.rates) ≈ log.(4abs.([x,1-2x^2])) atol=1e-3
    end

    @testset "Tangent growth of fields" begin
        A,B = [1.5 .8;0. .6],[2. .3 0.;0. 1.1 .5;0. 0. .4]
        buffer = zeros(2,3)
        u0 = zeros(2,3)
        # Reusing one output buffer must not make the two shifted states coincide.
        trace = tangent_spectrum(u->mul!(buffer,A,u*B'),u0;k=4,blocks=200,interval=1,vectors=true)
        products = sort(vec([a*b for a in (1.5,.6), b in (2.,1.1,.4)]);rev=true)
        @test trace.exponents ≈ log.(products[1:4]) atol=1e-7
        c = covariant_vectors(trace;split=2,discard=120)
        @test size(c.vectors)==(2,3,4,80) && size(trace.U)==(2,3,200)
        second = [1.,0.]*[.3,-.9,0.]'
        @test mismatch(vec(c.vectors[:,:,2,1]),vec(second)) < 1e-6
        @test iszero(u0)

        # Conjugation is linear over the reals only.
        squeeze(z) = @. .8cis(.4)*(z+.5conj(z))
        trace = tangent_spectrum(squeeze,[0.0im];k=2,blocks=200,interval=1,jvp=(u,v)->squeeze(v),
                                 vectors=true)
        K = .8*[cos(.4) -sin(.4);sin(.4) cos(.4)]*Diagonal([1.5,.5])
        values = sort(eigvals(K);rev=true)
        @test trace.exponents ≈ log.(values)
        c = covariant_vectors(trace;split=1)
        @test eltype(c.vectors)==ComplexF64 && size(c.vectors)==(1,2,150)
        E = eigvecs(K)[:,sortperm(eigvals(K);rev=true)]
        @test mismatch([reim(c.vectors[1,2,1])...],E[:,2]) < 1e-7

        single = tangent_spectrum(henon,[.1f0,.1f0];k=2,blocks=500,interval=1,delta=5e-3)
        @test sum(single.exponents) ≈ log(.3) atol=1e-3
        # An exact derivative does not use delta, so its default must not matter.
        single = tangent_spectrum(u->2u,[.1f0];k=1,blocks=9,interval=1,jvp=(u,v)->2v)
        @test single.exponents ≈ [log(2)]
    end

    @testset "Tangent guards and plot" begin
        run(;k=2,blocks=40,interval=1,options...) =
            tangent_spectrum(henon,[.1,.1];k,blocks,interval,options...)
        for bad in ((;k=0),(;k=3),(;blocks=0),(;interval=0),(;interval=Inf),(;warmup=-1),
                    (;substeps=0),(;delta=0),(;delta=1e-12),(;delta=NaN),(;delta=1.))
            @test_throws ArgumentError run(;bad...)
        end
        @test_throws ArgumentError tangent_spectrum(henon,[.1f0,.1f0];k=2,blocks=9,interval=1)
        @test_throws DimensionMismatch tangent_spectrum(u->u[1:1],ones(2);k=1,blocks=9,interval=1)
        @test_throws DimensionMismatch tangent_spectrum(transpose,ones(2,3);k=1,blocks=9,interval=1)
        @test_throws DimensionMismatch tangent_spectrum(u->u*im,ones(2);k=1,blocks=9,interval=1)
        @test_throws ErrorException tangent_spectrum(u->u.^2,[2.,2.];k=1,blocks=9,interval=1)
        @test_throws ErrorException tangent_spectrum(u->[u[1],0.],ones(2);k=2,blocks=9,interval=1)
        trace = run(vectors=true)
        @test_throws ArgumentError covariant_vectors(run())
        for bad in ((;discard=-1),(;discard=40),(;split=0),(;split=2))
            @test_throws ArgumentError covariant_vectors(trace;bad...)
        end
        a,b = tangent_plot(trace).subplots
        @test a.series_list[end][:y]==trace.exponents && !occursin("≥",a[:title])
        @test b.series_list[end][:y] == trace.running[2,:]
        @test occursin("≥ 1.0",tangent_plot(run(k=1)).subplots[1][:title])
        p = tangent_plot(trace;angles=covariant_vectors(trace).angles)
        @test length(p.subplots) == 3
        @test length(repr("image/png",p)) > 1000
        # Exactly orthogonal subspaces belong to the last bin.
        right = tangent_plot(trace;angles=fill(π/2,9)).subplots[3].series_list[1]
        @test maximum(filter(isfinite,right[:y])) ≈ 1
    end
end
