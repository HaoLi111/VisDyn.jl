# Chapter 11 — Act X: Infinite Dimensions (Heat/Black-Scholes, Turing + Gray-Scott, Snaking, Wigner Solitons, Sine-Gordon)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn, FFTW

function setup_ch11(cfg::GLConfig)
    # 1. Black–Scholes call option = Heat equation smoothing a payoff kink!
    S = collect(range(40.0, 160.0; length=160))
    K = 100.0
    payoff = max.(S .- K, 0.0)
    # Analytic Black–Scholes call price (r = 0.04, σ = 0.25)
    erf_approx(x) = begin
        # Abramowitz-Stegun
        s = sign(x); a = abs(x)
        t = 1.0 / (1.0 + 0.3275911 * a)
        y = 1.0 - (((((1.061405429*t - 1.453152027)*t) + 1.421413741)*t - 0.284496736)*t + 0.254829592)*t*exp(-a*a)
        s * y
    end
    Φ(x) = 0.5 * (1.0 + erf_approx(x / sqrt(2.0)))
    bs_call(τ) = begin
        τ < 1e-4 && return payoff
        σ = 0.28; r = 0.04
        d1 = (log.(S ./ K) .+ (r + 0.5*σ^2)*τ) ./ (σ*sqrt(τ))
        d2 = d1 .- σ*sqrt(τ)
        S .* Φ.(d1) .- K * exp(-r*τ) .* Φ.(d2)
    end

    # 2. Turing dispersion relation (Schnakenberg: J + (-k^2) D)
    ks = collect(range(0.0, 6.0; length=120))
    # Classic Turing activator-inhibitor: a = 0.1, b = 0.9, Du = 0.05, Dv = 1.0
    a, b = 0.1, 0.9; u0 = a + b; v0 = b / u0^2
    J = [2*u0*v0 - 1.0  u0^2; -2*u0*v0  -u0^2]
    D = [0.02 0.0; 0.0 0.8]
    disp = dispersion(k -> J - k^2 * D, ks)

    # 3. Live 2D Gray–Scott dividing spots (64x64 periodic finite-diff)
    ng = 64
    U = ones(Float64, ng, ng); V = zeros(Float64, ng, ng)
    # Seed 2 spots that split into dividing mitosis spots!
    for j in 1:ng, i in 1:ng
        if hypot(i - 26, j - 32) < 4 || hypot(i - 38, j - 32) < 4
            U[i, j] = 0.50; V[i, j] = 0.25
        end
    end
    lap(A) = circshift(A, (1,0)) .+ circshift(A, (-1,0)) .+ circshift(A, (0,1)) .+ circshift(A, (0,-1)) .- 4.0 .* A
    F = 0.036; kk = 0.062; Du = 0.16; Dv = 0.08; dt_g = 1.0
    n_gs = 36
    gs_frames = Vector{Matrix{Float32}}(undef, n_gs)
    for f in 1:n_gs
        gs_frames[f] = Float32.(V)
        for _ in 1:45
            uvv = U .* V .* V
            U .+= dt_g .* (Du .* lap(U) .- uvv .+ F .* (1.0 .- U))
            V .+= dt_g .* (Dv .* lap(V) .+ uvv .- (F + kk) .* V)
        end
    end

    # 4. Swift–Hohenberg snaking curve from results/fields/snaking.csv
    _, sc = read_csv_cols(joinpath(RESULTS_DIR, "fields", "snaking.csv"))
    sn_ctr = sc["center"]; sn_lam = parse_f64_col(sc["lambda"]); sn_nrm = parse_f64_col(sc["l2_norm"])
    sn_stab = [s == "true" for s in sc["stable_to_even"]]

    # 5. Two colliding NLS solitons + VisDyn.wigner!
    nx_w = 64; L_w = 16.0; dx_w = L_w / nx_w
    xw = range(-L_w/2, L_w/2; length=nx_w+1)[1:nx_w]
    kw = 2π .* fftfreq(nx_w, 1.0 / dx_w)
    ψ = complex.(1.3 .* sech.(1.3 .* (xw .+ 3.0)) .* exp.(im .* 1.5 .* xw) .+
                 1.3 .* sech.(1.3 .* (xw .- 3.0)) .* exp.(-im .* 1.5 .* xw))
    nw_f = 28; dt_w = 0.015; sub_w = 5
    lin_op = exp.(-0.5im .* kw.^2 .* (dt_w * 0.5))
    wig_frames = Vector{Matrix{Float32}}(undef, nw_f)
    p_axis = nothing
    for f in 1:nw_f
        W = wigner(ψ; dx=dx_w)
        wig_frames[f] = Float32.(W.W)
        p_axis === nothing && (p_axis = W.p)
        for _ in 1:sub_w
            ψ = ifft(lin_op .* fft(ψ))
            ψ .*= exp.(im .* abs2.(ψ) .* dt_w)
            ψ = ifft(lin_op .* fft(ψ))
        end
    end

    # 6. Sine–Gordon kink–antikink collision (leapfrog / finite-diff)
    nx_s = 128; L_s = 24.0; dx_s = L_s / nx_s
    xs_g = range(-L_s/2, L_s/2; length=nx_s)
    v_k = 0.55; γ_k = 1.0 / sqrt(1.0 - v_k^2)
    ϕ = 4.0 .* atan.(exp.(γ_k .* (xs_g .+ 4.5))) .- 4.0 .* atan.(exp.(γ_k .* (xs_g .- 4.5)))
    ϕt = -4.0 * γ_k * v_k .* (exp.(γ_k .* (xs_g .+ 4.5)) ./ (1.0 .+ exp.(2γ_k .* (xs_g .+ 4.5))) .+
                              exp.(γ_k .* (xs_g .- 4.5)) ./ (1.0 .+ exp.(2γ_k .* (xs_g .- 4.5))))
    dt_s = 0.05; nt_s = 180
    sg_hist = Matrix{Float32}(undef, nx_s, nt_s)
    sg_E = Vector{Float64}(undef, nt_s)
    sg_t = collect((0:nt_s-1) .* (dt_s * 3))
    for k in 1:nt_s
        sg_hist[:, k] .= Float32.(ϕ)
        gx = (circshift(ϕ, -1) .- circshift(ϕ, 1)) ./ (2dx_s)
        sg_E[k] = sum(0.5 .* ϕt.^2 .+ 0.5 .* gx.^2 .+ (1.0 .- cos.(ϕ))) * dx_s
        for _ in 1:3
            lϕ = (circshift(ϕ, -1) .- 2.0 .* ϕ .+ circshift(ϕ, 1)) ./ dx_s^2
            acc = lϕ .- sin.(ϕ)
            ϕt .+= 0.5 * dt_s .* acc
            ϕ .+= dt_s .* ϕt
            lϕ2 = (circshift(ϕ, -1) .- 2.0 .* ϕ .+ circshift(ϕ, 1)) ./ dx_s^2
            ϕt .+= 0.5 * dt_s .* (lϕ2 .- sin.(ϕ))
        end
    end

    (; S, payoff, bs_call, ks, disp, gs_frames,
       sn_ctr, sn_lam, sn_nrm, sn_stab,
       wig_frames, xw=collect(xw), p_axis, sg_hist, sg_E, sg_t)
end

function render_ch11(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    τ_bs = 0.02 + 2.4 * smoothstep(u)
    draw_chrome!(cfg, fb, meta, u; live_tag=@sprintf("Heat τ=%.2fy  ·  Gray–Scott spots  ·  NLS Wigner  ·  Sine–Gordon", τ_bs))

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 14f0 * s
    h_top = ch * 0.47; h_bot = ch - h_top - gap
    w3 = (W - 56f0 * s - 2 * gap) / 3.0
    x1 = 28f0 * s; x2 = x1 + w3 + gap; x3 = x2 + w3 + gap

    # Top-Left: Black–Scholes Call Option as a Heat Equation
    p1 = make_panel(x1, top, w3, h_top, s; pad_l=40, pad_r=14, pad_t=34, pad_b=28)
    draw_panel!(p1, fb, "Call Option = Heat Equation", s; subtitle=@sprintf("τ = %.2f y", τ_bs), accent=COL_CYAN)
    ax1 = Plot2D(p1, 40.0, 160.0, -2.0, 72.0)
    draw_axes_2d!(ax1, fb, s; nx=4, ny=3, xlabel="spot price S", ylabel="value")
    draw_curve_2d!(ax1, st.S, st.payoff, with_alpha(COL_MUTED, 0.55); lw=1.4 * s)
    for τ_g in (0.3, 1.0, 2.0)
        τ_bs > τ_g && draw_curve_2d!(ax1, st.S, st.bs_call(τ_g), with_alpha(COL_CYAN, 0.25); lw=1.1 * s)
    end
    draw_curve_2d!(ax1, st.S, st.bs_call(τ_bs), COL_CYAN; lw=2.5 * s)
    draw_text!(fb.small, "kink diffuses smooth", p1.px + 54*s, p1.py + 3*s, COL_MUTED)

    # Top-Center: Gray–Scott Dividing Spots + mini Turing dispersion dome inset
    p2 = make_panel(x2, top, w3, h_top, s; pad_l=12, pad_r=12, pad_t=34, pad_b=14)
    draw_panel!(p2, fb, "Gray–Scott & Turing", s; subtitle="λ(k) > 0 dome", accent=COL_EMERALD)
    gf = st.gs_frames[clamp(round(Int, 1 + u * (length(st.gs_frames) - 1)), 1, length(st.gs_frames))]
    ng = size(gf, 1)
    rg = Array{UInt8,3}(undef, 4, ng, ng)
    field_to_rgba!(rg, gf, 0.0, 0.42, viridis; flip_y=true)
    tg = make_rgba_texture(rg; linear=true)
    gw = p2.pw * 0.58
    gl_draw_textured_quad(tg, p2.px, p2.py, gw, p2.ph)
    delete_texture!(tg)
    draw_rect_outline!(p2.px, p2.py, gw, p2.ph, COL_AXIS; lw=0.8 * s)
    # Dispersion dome right half
    axd = Plot2D(Panel(p2.px + gw + 10*s, p2.py + 6*s, p2.pw - gw - 12*s, p2.ph - 24*s,
                       p2.px + gw + 10*s, p2.py + 6*s, p2.pw - gw - 12*s, p2.ph - 24*s),
                 0.0, 6.0, -1.0, 0.35)
    draw_axes_2d!(axd, fb, s; nx=2, ny=2, show_zero=true, xlabel="k", show_ticks=false)
    with_clip(cfg, axd.p.px, axd.p.py, axd.p.pw, axd.p.ph) do
        draw_curve_2d!(axd, st.ks, st.disp.growth[1, :], COL_AMBER; lw=2.0 * s)
    end
    draw_text!(fb.small, "Re λ(k)", axd.p.px + 4*s, axd.p.py + 4*s, COL_AMBER)

    # Top-Right: Swift–Hohenberg Localized Snaking Branch
    p3 = make_panel(x3, top, w3, h_top, s; pad_l=42, pad_r=14, pad_t=34, pad_b=28)
    draw_panel!(p3, fb, "Swift–Hohenberg Snaking", s; subtitle="snaking.csv", accent=COL_VIOLET)
    ax3 = Plot2D(p3, -0.25, 0.01, 0.0, 7.6)
    draw_axes_2d!(ax3, fb, s; nx=3, ny=3, xlabel="parameter λ", ylabel="‖u‖₂")
    for (cname, col) in (("crest", COL_CYAN), ("trough", COL_PINK))
        idx = findall(==(cname), st.sn_ctr)
        m = clamp(round(Int, 2 + smoothstep(u) * (length(idx) - 2)), 2, length(idx))
        sub = idx[1:m]
        draw_curve_2d!(ax3, st.sn_lam[sub], st.sn_nrm[sub], col; lw=1.7 * s)
    end
    draw_text!(fb.small, "— crest   — trough", p3.px + 46*s, p3.py + 3*s, COL_MUTED)

    # Bottom-Left: Wigner function of two colliding NLS solitons (negative fringes!)
    by = top + h_top + gap
    bw_l = (W - 56f0 * s - gap) * 0.50; bw_r = W - 56f0 * s - gap - bw_l
    p4 = make_panel(28f0 * s, by, bw_l, h_bot, s; pad_l=44, pad_r=16, pad_t=34, pad_b=30)
    draw_panel!(p4, fb, "Wigner Function: Two Colliding Solitons", s; subtitle="blue < 0 interference", accent=COL_PINK)
    wf = st.wig_frames[clamp(round(Int, 1 + u * (length(st.wig_frames) - 1)), 1, length(st.wig_frames))]
    wabs = max(1e-6, maximum(abs.(wf)))
    # VisDyn.wigner returns (x, p) or (p, x); display with x horizontal
    rw = Array{UInt8,3}(undef, 4, size(wf, 1), size(wf, 2))
    field_to_rgba!(rw, permutedims(wf, (2, 1)), -wabs * 0.85, wabs * 0.85, diverging; flip_y=true)
    tw = make_rgba_texture(rw; linear=true)
    gl_draw_textured_quad(tw, p4.px, p4.py, p4.pw, p4.ph)
    delete_texture!(tw)
    ax4 = Plot2D(p4, st.xw[1], st.xw[end], st.p_axis[1], st.p_axis[end])
    draw_axes_2d!(ax4, fb, s; nx=4, ny=3, xlabel="position x", ylabel="momentum p")

    # Bottom-Right: Sine–Gordon kink collision spacetime + energy trace!
    p5 = make_panel(28f0 * s + bw_l + gap, by, bw_r, h_bot, s; pad_l=44, pad_r=16, pad_t=34, pad_b=30)
    draw_panel!(p5, fb, "Sine–Gordon Kinks & Energy Drift", s; subtitle="field_trace", accent=COL_AMBER)
    nx_s, nt_s = size(st.sg_hist)
    rs = Array{UInt8,3}(undef, 4, nt_s, nx_s)
    field_to_rgba!(rs, st.sg_hist, -6.5, 6.5, turb_cmap; flip_y=true)
    tsg = make_rgba_texture(rs; linear=true)
    urev = clamp(smoothstep(u * 1.1), 0.05, 1.0)
    gl_draw_textured_quad(tsg, p5.px, p5.py, Float32(p5.pw * urev), p5.ph * 0.72; u1=Float32(urev))
    delete_texture!(tsg)
    draw_rect_outline!(p5.px, p5.py, p5.pw, p5.ph * 0.72, COL_AXIS; lw=0.8 * s)
    # Energy trace strip underneath
    axE = Plot2D(Panel(p5.px, p5.py + p5.ph * 0.76, p5.pw, p5.ph * 0.24,
                       p5.px, p5.py + p5.ph * 0.76, p5.pw, p5.ph * 0.24),
                 st.sg_t[1], st.sg_t[end], minimum(st.sg_E)*0.96, maximum(st.sg_E)*1.04)
    mE = clamp(round(Int, 2 + urev * (length(st.sg_E) - 2)), 2, length(st.sg_E))
    draw_curve_2d!(axE, st.sg_t[1:mE], st.sg_E[1:mE], COL_EMERALD; lw=1.8 * s)
    drift = 100 * (st.sg_E[mE] - st.sg_E[1]) / st.sg_E[1]
    draw_text!(fb.mono_sm, @sprintf("energy drift = %+.2f%%", drift), p5.px + p5.pw - 4*s, p5.py + p5.ph - 12*s, COL_EMERALD; align=:right)
    draw_text!(fb.small, "space x vs time t", p5.px + 4*s, p5.py + p5.ph - 12*s, COL_DIM)
end

run_chapter(11, setup_ch11, render_ch11)
