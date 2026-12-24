# Chapter 03 — Act II: Continuous Time (All 6 Gallery Oscillators + Pressure/ECG/EEG + Hopfield Ring)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn

function setup_ch03(cfg::GLConfig)
    models = [
        (name="Rhythmic Joint",    tag="angle vs vel",   f=rhythmic_joint,  u0=[0.05, 0.0],              span=(0.0, 9.0),  dt=0.005, dims=(1,2), sig=1, col=COL_CYAN),
        (name="Driven Double Well",tag="Duffing switch", f=bistable_motion, u0=[0.1, 0.0],              span=(0.0, 42.0), dt=0.02,  dims=(1,2), sig=1, col=COL_AMBER),
        (name="FitzHugh–Nagumo",   tag="V vs w",         f=fitzhugh_nagumo, u0=[-1.0, 0.0],             span=(0.0, 80.0), dt=0.04,  dims=(1,2), sig=1, col=COL_VIOLET),
        (name="Hodgkin–Huxley",    tag="V vs gate n",    f=hodgkin_huxley,  u0=[-65.0,0.053,0.596,0.318], span=(0.0, 50.0), dt=0.02, dims=(1,4), sig=1, col=COL_CORAL),
        (name="Wilson–Cowan",      tag="E vs I pop.",    f=wilson_cowan,    u0=[0.1, 0.1],              span=(0.0, 32.0), dt=0.02,  dims=(1,2), sig=1, col=COL_EMERALD),
        (name="ECG Oscillator",    tag="ECGSYN PQRST",   f=ecg_oscillator,  u0=[0.0, -1.0, 0.0],        span=(0.0, 8.0),  dt=0.005, dims=(1,2), sig=3, col=COL_PINK),
    ]
    runs = map(models) do m
        t, U = simulate(m.f, m.u0, m.span; dt=m.dt)
        xs = U[m.dims[1], :]; ys = U[m.dims[2], :]; sg = U[m.sig, :]
        (meta=m, t=t, xs=xs, ys=ys, sg=sg,
         xmin=minimum(xs), xmax=maximum(xs), ymin=minimum(ys), ymax=maximum(ys),
         smin=minimum(sg), smax=maximum(sg))
    end

    # Synthetic Windkessel Pressure, ECG template, and modulated EEG signals
    ts = range(0.0, 6.0; length=600)
    press = [0.4 + 0.55 * exp(-3.5 * mod(ti, 0.85)) * (1 - exp(-28 * mod(ti, 0.85))) for ti in ts]
    ecg_s = begin
        _, Ue = simulate(ecg_oscillator, [0.0, -1.0, 0.0], (0.0, 6.0); dt=0.01)
        Ue[3, 1:600]
    end
    eeg_s = [(0.55 + 0.35*sin(2π*0.4*ti)) * sin(2π*9.5*ti) + 0.25*sin(2π*21*ti + 0.6) for ti in ts]

    # 64-neuron Hopfield ring attractor (4 initial phases)
    n_neu = 64
    hstarts = [let θ0 = φ; [cos(2π*(k-1)/n_neu - θ0) for k in 1:n_neu] end for φ in (0.0, π/2, π, 3π/2)]
    ht, hU = simulate(hopfield_ring(n_neu), hstarts[1] .+ 0.25 .* sin.(range(0, 6π; length=n_neu)), (0.0, 8.0); dt=0.04)

    (; runs, ts=collect(ts), press, ecg_s, eeg_s, ht, hU, n_neu)
end

function _draw_dual_osc!(p::Panel, fb::FontBank, r, u::Float64, s::Real)
    draw_panel!(p, fb, r.meta.name, s; subtitle=r.meta.tag, accent=r.meta.col)
    gap = 10f0 * s
    lw_p = p.pw * 0.52; rw_p = p.pw - lw_p - gap
    # Left subpanel: signal(t)
    pl = Panel(p.px, p.py, lw_p, p.ph, p.px + 4*s, p.py + 4*s, lw_p - 8*s, p.ph - 8*s)
    pr = Panel(p.px + lw_p + gap, p.py, rw_p, p.ph, p.px + lw_p + gap + 4*s, p.py + 4*s, rw_p - 8*s, p.ph - 8*s)
    draw_rect!(pl.x, pl.y, pl.w, pl.h, with_alpha(COL_BG, 0.55))
    draw_rect!(pr.x, pr.y, pr.w, pr.h, with_alpha(COL_BG, 0.55))
    draw_rect_outline!(pl.x, pl.y, pl.w, pl.h, with_alpha(COL_BORDER, 0.7); lw=0.7 * s)
    draw_rect_outline!(pr.x, pr.y, pr.w, pr.h, with_alpha(COL_BORDER, 0.7); lw=0.7 * s)

    pad_y(a, b) = (d = max(1e-6, (b - a) * 0.12); (a - d, b + d))
    axl = Plot2D(pl, r.t[1], r.t[end], pad_y(r.smin, r.smax)...)
    axr = Plot2D(pr, pad_y(r.xmin, r.xmax)..., pad_y(r.ymin, r.ymax)...)

    n = length(r.t)
    # Ghost full track for spatial clarity
    stride = max(1, n ÷ 240)
    idx_g = 1:stride:n
    draw_curve_2d!(axl, r.t[idx_g], r.sg[idx_g], with_alpha(r.meta.col, 0.22); lw=1.0 * s)
    draw_curve_2d!(axr, r.xs[idx_g], r.ys[idx_g], with_alpha(r.meta.col, 0.18); lw=1.0 * s)

    m = clamp(round(Int, 2 + u * (n - 2)), 2, n)
    idx_m = 1:max(1, m ÷ 260):m
    if last(idx_m) != m
        idx_m = vcat(collect(idx_m), m)
    end
    draw_traj_2d!(axl, r.t[idx_m], r.sg[idx_m]; cmap=(v,a)->with_alpha(r.meta.col, 0.55 + 0.45*v), lw=1.7 * s, head_r=3.6 * s)
    draw_traj_2d!(axr, r.xs[idx_m], r.ys[idx_m]; cmap=magma, lw=1.7 * s, head_r=3.6 * s)
    draw_text!(fb.small, "time", pl.x + 5 * s, pl.y + 4 * s, COL_DIM)
    draw_text!(fb.small, "phase", pr.x + 5 * s, pr.y + 4 * s, COL_DIM)
end

function render_ch03(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    # Loop phase smoothly so oscillations feel alive throughout the 22s clip
    prog = clamp(u * 1.05, 0.0, 1.0)
    draw_chrome!(cfg, fb, meta, u; live_tag=@sprintf("6 oscillators + 3 biosignals + 64-neuron ring  |  %.0f%%", 100prog))

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 14f0 * s
    grid_h = ch * 0.67
    row_h = (grid_h - gap) * 0.5
    col_w = (W - 56f0 * s - 2 * gap) / 3.0

    for (k, r) in enumerate(st.runs)
        ci = (k - 1) % 3; ri = (k - 1) ÷ 3
        px = 28f0 * s + ci * (col_w + gap)
        py = top + ri * (row_h + gap)
        p = make_panel(px, py, col_w, row_h, s; pad_l=10, pad_r=10, pad_t=34, pad_b=12)
        _draw_dual_osc!(p, fb, r, prog, s)
    end

    # Bottom strip: left = Pressure, ECG & EEG signals; right = 64-neuron Hopfield ring
    by = top + grid_h + gap
    bh = bot - by
    bw_l = (W - 56f0 * s - gap) * 0.62
    bw_r = W - 56f0 * s - gap - bw_l

    ps = make_panel(28f0 * s, by, bw_l, bh, s; pad_l=82, pad_r=18, pad_t=32, pad_b=20)
    draw_panel!(ps, fb, "Bioelectric & Hemodynamic Signals", s; subtitle="Windkessel · ECG · EEG", accent=COL_SKY)
    ns = length(st.ts)
    ms = clamp(round(Int, 2 + prog * (ns - 2)), 2, ns)
    sig_rows = [("Pressure", st.press, COL_CYAN), ("ECG", st.ecg_s, COL_PINK), ("EEG (α+β)", st.eeg_s, COL_AMBER)]
    rh = ps.ph / 3.0
    for (i, (lbl, vec, col)) in enumerate(sig_rows)
        ry = ps.py + (i - 1) * rh
        draw_text!(fb.small, lbl, ps.x + 14 * s, ry + rh * 0.5, col; valign=:middle)
        lo, hi = extrema(vec); pad = max(1e-6, (hi - lo) * 0.14)
        ax = Plot2D(Panel(ps.px, ry + 2*s, ps.pw, rh - 4*s, ps.px, ry + 2*s, ps.pw, rh - 4*s),
                    st.ts[1], st.ts[end], lo - pad, hi + pad)
        draw_curve_2d!(ax, st.ts, vec, with_alpha(col, 0.18); lw=1.0 * s)
        draw_traj_2d!(ax, st.ts[1:ms], vec[1:ms]; cmap=(v,a)->with_alpha(col, 0.5 + 0.5*v), lw=1.8 * s, head_r=3.2 * s)
    end

    pr = make_panel(28f0 * s + bw_l + gap, by, bw_r, bh, s; pad_l=14, pad_r=14, pad_t=32, pad_b=14)
    draw_panel!(pr, fb, "Hopfield Ring (64 Neurons)", s; subtitle="attractor bump", accent=COL_VIOLET)
    cx = pr.px + pr.pw * 0.36; cy = pr.py + pr.ph * 0.52
    rad = min(pr.pw * 0.34, pr.ph * 0.42)
    hk = clamp(round(Int, 1 + smoothstep(min(1.0, u * 1.1)) * (size(st.hU, 2) - 1)), 1, size(st.hU, 2))
    act = st.hU[:, hk]
    draw_circle!(cx, cy, rad, with_alpha(COL_BORDER, 0.8); filled=false, lw=1.0 * s)
    for i in 1:st.n_neu
        θ = 2π * (i - 1) / st.n_neu
        nx = cx + rad * cos(θ); ny = cy + rad * sin(θ)
        val = clamp(0.5 + 0.5 * act[i] / 2.0, 0.0, 1.0)
        r_n = (2.0 + 3.2 * val) * s
        draw_circle!(nx, ny, r_n, magma(val))
    end
    # Mini activity waveform on right side of Hopfield panel
    amax = max(1.1, maximum(abs.(st.hU)) * 1.15)
    axh = Plot2D(Panel(pr.px + pr.pw * 0.62, pr.py + 8*s, pr.pw * 0.35, pr.ph - 16*s,
                       pr.px + pr.pw * 0.62, pr.py + 8*s, pr.pw * 0.35, pr.ph - 16*s),
                 1.0, Float64(st.n_neu), -amax, amax)
    with_clip(cfg, axh.p.px, axh.p.py, axh.p.pw, axh.p.ph) do
        draw_line!(axh.p.px, map_y(axh, 0), axh.p.px + axh.p.pw, map_y(axh, 0), with_alpha(COL_GRID, 0.8); lw=0.8 * s)
        draw_curve_2d!(axh, 1:st.n_neu, act, COL_AMBER; lw=1.8 * s)
    end
    draw_text!(fb.small, @sprintf("t = %.2f", st.ht[hk]), axh.p.px, axh.p.py + axh.p.ph - 11*s, COL_DIM)
end

run_chapter(3, setup_ch03, render_ch03)
