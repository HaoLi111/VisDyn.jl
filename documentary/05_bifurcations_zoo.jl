# Chapter 05 — Act IV: Tipping Points (Hopf Bifurcation + Lorenz, Hindmarsh–Rose, Rössler, Chua Sweeps)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn

function setup_ch05(cfg::GLConfig)
    # Precompute 16 parameter frames for each of the 4 chaotic 3D flows + Hopf
    nf = 16
    μs  = collect(range(-0.5, 1.0; length=nf))
    hopf_runs = [simulate((u, t) -> hopf(u, t; μ), [1.2, 0.0], (0.0, 22.0); dt=0.04)[2] for μ in μs]

    ρs = collect(range(12.0, 36.0; length=nf))
    lor_runs = [simulate((u, t) -> lorenz(u, t; ρ), [1.0, 1.0, 1.0], (0.0, 26.0); dt=0.012)[2] for ρ in ρs]

    Is = collect(range(1.25, 3.5; length=nf))
    hr_runs = [simulate((u, t) -> hindmarsh_rose(u, t; I), [-1.3, -7.5, 1.0], (0.0, 180.0); dt=0.06)[2][:, 1:4:end] for I in Is]

    cs = collect(range(2.5, 6.5; length=nf))
    ros_runs = [simulate((u, t) -> rossler(u, t; c), [5.0, 0.0, 0.0], (0.0, 130.0); dt=0.03)[2][:, 1:2:end] for c in cs]

    αs = collect(range(9.0, 15.6; length=nf))
    chua_runs = [simulate((u, t) -> chua(u, t; α), [0.1, 0.0, 0.0], (0.0, 70.0); dt=0.025)[2] for α in αs]

    bounds_of(runs) = begin
        lo = [minimum(minimum(r[i, :]) for r in runs) for i in 1:3]
        hi = [maximum(maximum(r[i, :]) for r in runs) for i in 1:3]
        (Tuple(lo), Tuple(hi))
    end
    (; nf, μs, hopf_runs,
       ρs, lor_runs, lor_b=bounds_of(lor_runs),
       Is, hr_runs,  hr_b=bounds_of(hr_runs),
       cs, ros_runs, ros_b=bounds_of(ros_runs),
       αs, chua_runs, chua_b=bounds_of(chua_runs))
end

function render_ch05(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    idx = clamp(round(Int, 1 + u * (st.nf - 1)), 1, st.nf)
    draw_chrome!(cfg, fb, meta, u;
                 live_tag=@sprintf("μ=%.2f  ·  ρ=%.1f  ·  I=%.2f  ·  c=%.2f  ·  α=%.2f",
                                   st.μs[idx], st.ρs[idx], st.Is[idx], st.cs[idx], st.αs[idx]))

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 14f0 * s
    h_hopf = ch * 0.34
    w_all = W - 56f0 * s

    # Top-left: Hopf analytic bifurcation branch
    wl = w_all * 0.50; wr = w_all - wl - gap
    ph1 = make_panel(28f0 * s, top, wl, h_hopf, s; pad_l=46, pad_r=20, pad_t=34, pad_b=28)
    draw_panel!(ph1, fb, "Supercritical Hopf Branch: ρ = √μ", s; subtitle=@sprintf("μ = %+.2f", st.μs[idx]), accent=COL_EMERALD)
    axh = Plot2D(ph1, -0.55, 1.05, -0.08, 1.18)
    draw_axes_2d!(axh, fb, s; nx=4, ny=3, show_zero=true, xlabel="parameter μ", ylabel="radius ρ")
    ms_neg = range(-0.5, 0.0; length=40); ms_pos = range(0.0, 1.0; length=60)
    draw_curve_2d!(axh, ms_neg, zeros(length(ms_neg)), COL_EMERALD; lw=2.6 * s)
    draw_dashed_line!(map_x(axh, 0.0), map_y(axh, 0.0), map_x(axh, 1.0), map_y(axh, 0.0), COL_CORAL; lw=1.8 * s)
    draw_curve_2d!(axh, ms_pos, sqrt.(ms_pos), COL_CYAN; lw=2.6 * s)
    μc = st.μs[idx]; ρc = μc > 0 ? sqrt(μc) : 0.0
    draw_line!(map_x(axh, μc), ph1.py, map_x(axh, μc), ph1.py + ph1.ph, with_alpha(COL_GOLD, 0.65); lw=1.3 * s)
    draw_dot_glow!(map_x(axh, μc), map_y(axh, ρc), 4.5 * s, COL_GOLD)

    # Top-right: Hopf live phase portrait
    ph2 = make_panel(28f0 * s + wl + gap, top, wr, h_hopf, s; pad_l=40, pad_r=20, pad_t=34, pad_b=26)
    draw_panel!(ph2, fb, "Hopf Phase Plane", s;
                subtitle=μc > 0 ? "stable limit cycle" : "stable focus", accent=μc > 0 ? COL_CYAN : COL_EMERALD)
    axp = Plot2D(ph2, -1.45, 1.45, -1.35, 1.35)
    draw_axes_2d!(axp, fb, s; nx=4, ny=2, show_zero=true, show_ticks=false, xlabel="x", ylabel="y")
    if μc > 0
        θ = range(0, 2π; length=120)
        draw_curve_2d!(axp, ρc .* cos.(θ), ρc .* sin.(θ), with_alpha(COL_GOLD, 0.55); lw=1.5 * s)
    end
    draw_traj_2d!(axp, st.hopf_runs[idx][1, :], st.hopf_runs[idx][2, :]; cmap=magma, lw=1.9 * s, head_r=3.6 * s)
    draw_circle!(map_x(axp, 0), map_y(axp, 0), 4.0 * s, μc > 0 ? COL_CORAL : COL_EMERALD; filled=μc<=0, lw=1.8 * s)

    # Bottom 2×2 grid: Lorenz, Hindmarsh–Rose, Rössler, Chua
    gy = top + h_hopf + gap; gh = bot - gy
    cw = (w_all - gap) * 0.5; rh = (gh - gap) * 0.5
    specs = [
        ("Lorenz",          @sprintf("ρ = %.1f", st.ρs[idx]),   st.lor_runs[idx],  st.lor_b,  COL_CYAN,   -0.65 + 0.8*u, 0.30),
        ("Hindmarsh–Rose",  @sprintf("I = %.2f", st.Is[idx]),   st.hr_runs[idx],   st.hr_b,   COL_AMBER,  -0.55 + 0.7*u, 0.34),
        ("Rössler",         @sprintf("c = %.2f", st.cs[idx]),   st.ros_runs[idx],  st.ros_b,  COL_VIOLET, -0.75 + 0.9*u, 0.42),
        ("Chua Circuit",    @sprintf("α = %.2f", st.αs[idx]),   st.chua_runs[idx], st.chua_b, COL_PINK,   -0.50 + 0.8*u, 0.36),
    ]
    for (k, (name, sub, U, bnds, col, az, el)) in enumerate(specs)
        ci = (k - 1) % 2; ri = (k - 1) ÷ 2
        px = 28f0 * s + ci * (cw + gap)
        py = gy + ri * (rh + gap)
        p = make_panel(px, py, cw, rh, s; pad_l=12, pad_r=12, pad_t=34, pad_b=14)
        draw_panel!(p, fb, name, s; subtitle=sub, accent=col)
        cam = Cam3D(p, bnds[1], bnds[2], az, el, 1.08, 0.14)
        draw_box_3d!(cam, s; grid=3)
        draw_traj_3d!(cam, U; cmap=magma, lw=1.45 * s, head_r=3.0 * s)
    end
end

run_chapter(5, setup_ch05, render_ch05)
