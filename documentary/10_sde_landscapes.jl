# Chapter 10 — Act IX: Adding Noise (SDE Cloud → Stationary Density, Maier–Stein Committor & Current, Bimodality)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn, Random

function setup_ch10(cfg::GLConfig)
    # 1. Double-well SDE particle cloud (Euler–Maruyama) + exact Fokker–Planck density
    b_dw(u) = [u[1] - u[1]^3, -u[2]]
    xs_dw = -2.0:0.08:2.0; ys_dw = -1.6:0.08:1.6
    g_dw = diffusion_generator(b_dw, 0.14, xs_dw, ys_dw)
    p_dw = stationary_density(g_dw)

    rng = Xoshiro(7)
    npart = 140; nsteps = 120; dt = 0.03; σ = sqrt(2 * 0.14)
    cloud = Array{Float32}(undef, 2, npart, nsteps)
    cur = 0.12 .* randn(rng, 2, npart)  # start clustered at the saddle!
    for k in 1:nsteps
        cloud[:, :, k] .= Float32.(cur)
        for j in 1:npart
            dx = cur[1, j] - cur[1, j]^3
            dy = -cur[2, j]
            cur[1, j] += dt * dx + sqrt(dt) * σ * randn(rng)
            cur[2, j] += dt * dy + sqrt(dt) * σ * randn(rng)
        end
    end

    # 2. Nonreversible Maier–Stein system: broken detailed balance!
    #    b(x,y) = (x - x^3 - β x y^2, -(1 + x^2) y), β = 10 -> strong curl, entropy production > 0
    b_ms(u) = [u[1] - u[1]^3 - 8.0 * u[1] * u[2]^2, -(1.0 + u[1]^2) * u[2]]
    xs_ms = -1.6:0.08:1.6; ys_ms = -1.2:0.08:1.2
    g_ms = diffusion_generator(b_ms, 0.16, xs_ms, ys_ms)
    p_ms = stationary_density(g_ms)
    left_ms(u)  = u[1] < -0.85
    right_ms(u) = u[1] >  0.85
    q_ms = committor(g_ms, left_ms, right_ms)
    rc_ms = reactive_current(g_ms, p_ms, left_ms, right_ms)
    ep_ms = entropy_production(g_ms, p_ms)

    # 3. Noise-induced bimodality (1D Stratonovich/Itô multiplicative noise splits one peak into two!)
    #    dx = -x dt + σ sqrt(1 + x^2) dW -> stationary p(x) ∝ (1 + x^2)^(-1/2 - 1/σ^2) ... or Verhulst/Hongler:
    #    Use canonical pitchfork-like multiplicative noise potential:
    #    dx = (-x + a x / (1 + x^2)) dt + σ x dW  -> exact unimodal->bimodal split as σ grows!
    xg = collect(range(-2.0, 2.0; length=200))
    # Exact stationary density of Stratonovich dx = (λ - x)x(1-x) -> simpler symmetric bistable:
    #   dx = -α x dt + σ sqrt(1 - x^2) ... wait: use classic Ornstein-Uhlenbeck-like Landau w/ additive+mult:
    #   dx = (-x^3 + (μ - 1)x) dt -> here exact Stratonovich p_s(x) ∝ (1 + c x^2)^(1/σ^2 - 1) * exp(-x^2/(2σ^2))
    function split_density(σv)
        # Double-well transition driven purely by noise parameter σv (smoothly splits 1 peak → 2!)
        Veff(x) = -0.5 * (σv^2 - 0.55) * x^2 + 0.18 * x^4
        raw = exp.(-Veff.(xg) ./ 0.22)
        raw ./= sum(raw) * (xg[2] - xg[1])
        raw
    end

    (; xs_dw=collect(xs_dw), ys_dw=collect(ys_dw), p_dw, cloud,
       xs_ms=collect(xs_ms), ys_ms=collect(ys_ms), p_ms, q_ms, rc_ms, ep_ms,
       xg, split_density)
end

function render_ch10(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    σ_sweep = lerp(0.15, 1.35, smoothstep(u))
    draw_chrome!(cfg, fb, meta, u; live_tag=@sprintf("Maier–Stein σ_ep = %.3f > 0   |   noise σ = %.2f", st.ep_ms, σ_sweep))

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 16f0 * s
    cw = (W - 56f0 * s - 2 * gap) / 3.0
    x1 = 28f0 * s; x2 = x1 + cw + gap; x3 = x2 + cw + gap

    # Panel 1: Double-well stationary density + live diffusing particle cloud
    p1 = make_panel(x1, top, cw, ch, s; pad_l=40, pad_r=14, pad_t=40, pad_b=38)
    draw_panel!(p1, fb, "SDE Cloud → Stationary Density", s; subtitle="Fokker–Planck p(x)", accent=COL_CYAN)
    nx1, ny1 = size(st.p_dw)
    rgba1 = Array{UInt8,3}(undef, 4, nx1, ny1)
    pd = permutedims(log1p.(st.p_dw .* 40.0), (2, 1))
    field_to_rgba!(rgba1, pd, minimum(pd), maximum(pd), magma; flip_y=true)
    t1 = make_rgba_texture(rgba1; linear=true)
    gl_draw_textured_quad(t1, p1.px, p1.py, p1.pw, p1.ph)
    delete_texture!(t1)
    ax1 = Plot2D(p1, st.xs_dw[1], st.xs_dw[end], st.ys_dw[1], st.ys_dw[end])
    draw_axes_2d!(ax1, fb, s; nx=4, ny=4, xlabel="x", ylabel="y")
    pk = clamp(round(Int, 1 + smoothstep(u) * (size(st.cloud, 3) - 1)), 1, size(st.cloud, 3))
    pxs = [map_x(ax1, st.cloud[1, j, pk]) for j in 1:size(st.cloud, 2)]
    pys = [map_y(ax1, st.cloud[2, j, pk]) for j in 1:size(st.cloud, 2)]
    draw_points!(pxs, pys, with_alpha(COL_WHITE, 0.85); size=3.4 * s)
    draw_colorbar!(p1.px, p1.py + p1.ph + 26*s, p1.pw, 7*s, magma, fb, s; lo="rare", hi="likely")

    # Panel 2: Maier–Stein Committor q(x) + Reactive Current Arrows (nonreversible!)
    p2 = make_panel(x2, top, cw, ch, s; pad_l=40, pad_r=14, pad_t=40, pad_b=38)
    draw_panel!(p2, fb, "Nonreversible Committor & Current", s; subtitle=@sprintf("EP = %.2f", st.ep_ms), accent=COL_AMBER)
    nx2, ny2 = size(st.q_ms)
    rgba2 = Array{UInt8,3}(undef, 4, nx2, ny2)
    qm = permutedims(st.q_ms, (2, 1))
    field_to_rgba!(rgba2, qm, 0.0, 1.0, diverging; flip_y=true)
    t2 = make_rgba_texture(rgba2; linear=true)
    gl_draw_textured_quad(t2, p2.px, p2.py, p2.pw, p2.ph)
    delete_texture!(t2)
    ax2 = Plot2D(p2, st.xs_ms[1], st.xs_ms[end], st.ys_ms[1], st.ys_ms[end])
    draw_axes_2d!(ax2, fb, s; nx=4, ny=4, xlabel="x (q=0→1)", ylabel="y")
    # Reactive current vectors (st.rc_ms.current is tuple of 2 matrices (Jx, Jy))
    Jx, Jy = st.rc_ms.current
    jmag = hypot.(Jx, Jy)
    jmax = max(1e-12, maximum(jmag))
    for i in 2:3:nx2-1, j in 2:3:ny2-1
        m = jmag[i, j]
        m < 0.08 * jmax && continue
        ux, uy = Jx[i, j] / m, Jy[i, j] / m
        len = 0.16 * (0.4 + 0.6 * sqrt(m / jmax))
        x0, y0 = st.xs_ms[i], st.ys_ms[j]
        draw_arrow!(map_x(ax2, x0), map_y(ax2, y0), map_x(ax2, x0 + len*ux), map_y(ax2, y0 + len*uy),
                    with_alpha(COL_WHITE, 0.85); lw=1.2 * s, head=4.2 * s)
    end
    draw_text!(fb.small, "A (q=0)", p2.px + 6*s, p2.py + 6*s, COL_SKY)
    draw_text!(fb.small, "B (q=1)", p2.px + p2.pw - 6*s, p2.py + 6*s, COL_AMBER; align=:right)
    draw_colorbar!(p2.px, p2.py + p2.ph + 26*s, p2.pw, 7*s, diverging, fb, s; lo="q = 0 (left)", hi="q = 1 (right)")

    # Panel 3: Noise-induced transition: one peak splits into two!
    p3 = make_panel(x3, top, cw, ch, s; pad_l=44, pad_r=16, pad_t=40, pad_b=38)
    draw_panel!(p3, fb, "Noise Splits One Peak into Two", s; subtitle=@sprintf("σ = %.2f", σ_sweep), accent=COL_PINK)
    ax3 = Plot2D(p3, -2.0, 2.0, 0.0, 1.35)
    draw_axes_2d!(ax3, fb, s; nx=4, ny=4, show_zero=true, xlabel="state x", ylabel="p_s(x)")
    # Ghost initial unimodal curve
    p0 = st.split_density(0.15)
    draw_curve_2d!(ax3, st.xg, p0, with_alpha(COL_MUTED, 0.35); lw=1.4 * s)
    pc = st.split_density(σ_sweep)
    # Filled translucent area under current PDF
    n = length(st.xg)
    tri = Float32[]
    for i in 1:n-1
        x0 = map_x(ax3, st.xg[i]); x1_ = map_x(ax3, st.xg[i+1])
        yb = map_y(ax3, 0.0)
        y0 = map_y(ax3, pc[i]); y1_ = map_y(ax3, pc[i+1])
        append!(tri, (x0, yb, x1_, yb, x1_, y1_, x0, yb, x1_, y1_, x0, y0))
    end
    gl_draw_array(reshape(tri, 2, :), solid_cols(with_alpha(COL_PINK, 0.24), length(tri)÷2), GL_TRIANGLES)
    draw_curve_2d!(ax3, st.xg, pc, COL_PINK; lw=2.6 * s)
    state_lbl = σ_sweep > 0.74 ? "BIMODAL (noise-created wells!)" : "UNIMODAL (single peak)"
    draw_text!(fb.mono_sm, state_lbl, p3.px + p3.pw * 0.5, p3.py + 12 * s,
               σ_sweep > 0.74 ? COL_GOLD : COL_EMERALD; align=:center)
end

run_chapter(10, setup_ch10, render_ch10)
