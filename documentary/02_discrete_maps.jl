# Chapter 02 — Act I: Discrete Time (1D Cobweb, 2D Coupled 3D Cobweb, Bifurcation Scan, Feigenbaum δ)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn

function setup_ch02(cfg::GLConfig)
    # 1. Logistic bifurcation scan (cached matrix of points)
    rs = collect(range(2.8, 4.0; length=600))
    bx = Float32[]; by = Float32[]
    for r in rs
        x = 0.27
        for _ in 1:600; x = r * x * (1.0 - x); end
        for _ in 1:90
            x = r * x * (1.0 - x)
            push!(bx, Float32(r)); push!(by, Float32(x))
        end
    end

    # 2. Precompute cobweb sequences for 4 iconic regimes
    regimes = [(2.75, "Fixed point (1−1/r)"), (3.25, "Period-2 cycle"), (3.52, "Period-4 cycle"), (3.84, "Chaos")]
    cobwebs = map(regimes) do (r, lbl)
        h(x) = logistic_map(x, r)
        cw = cobweb(h, 0.08; steps=64)
        (r=r, label=lbl, path=cw.path, states=cw.states)
    end

    # 3. Coupled 2D map cobweb in 3D (from docs/guide.md)
    f2(x, y) = 0.12 + 0.7 * y * (1.0 - 0.4 * x)
    g2(x, y) = 0.15 + 0.7 * (1.0 - x) * (1.0 - 0.4 * y)
    pair = cobweb(f2, g2, (0.16, 0.91); steps=16)
    gaxis = range(0.0, 1.0; length=15)
    surf_f = [f2(x, y) for x in gaxis, y in gaxis]
    surf_g = [g2(x, y) for x in gaxis, y in gaxis]

    # 4. Feigenbaum sequence from results/bifurcations/feigenbaum.csv
    feig_path = joinpath(RESULTS_DIR, "bifurcations", "feigenbaum.csv")
    _, fc = read_csv_cols(feig_path)
    periods = parse_f64_col(fc["period"])
    feig_r  = parse_f64_col(fc["superstable_r"])
    ratios  = parse_f64_col(fc["gap_ratio"])

    (; bx, by, regimes, cobwebs, pair, gaxis, surf_f, surf_g, periods, feig_r, ratios)
end

function render_ch02(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)

    # Active logistic regime sweeps cleanly across all 4 panels
    seg_f = u * length(st.cobwebs)
    ri = clamp(floor(Int, seg_f) + 1, 1, length(st.cobwebs))
    local_u = clamp(seg_f - (ri - 1), 0.0, 1.0)
    cw = st.cobwebs[ri]
    draw_chrome!(cfg, fb, meta, u; live_tag=@sprintf("r = %.2f  (%s)", cw.r, cw.label))

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 16f0 * s
    lw_col = 490f0 * s; rw_col = W - 56f0 * s - lw_col - gap
    x1 = 28f0 * s; x2 = x1 + lw_col + gap

    # Top-Left: 1D Logistic cobweb
    h1 = ch * 0.50
    p1 = make_panel(x1, top, lw_col, h1, s; pad_l=42, pad_r=18, pad_t=38, pad_b=30)
    draw_panel!(p1, fb, "1D Logistic Cobweb: xₙ₊₁ = r xₙ (1 − xₙ)", s;
                subtitle=@sprintf("r = %.2f", cw.r), accent=COL_CYAN)
    ax1 = Plot2D(p1, 0.0, 1.0, 0.0, 1.0)
    draw_axes_2d!(ax1, fb, s; nx=4, ny=4, xlabel="xₙ", ylabel="xₙ₊₁", xfmt=v->@sprintf("%.2f", v))
    xs = range(0.0, 1.0; length=160)
    draw_curve_2d!(ax1, xs, xs, with_alpha(COL_MUTED, 0.5); lw=1.4 * s)
    draw_curve_2d!(ax1, xs, [logistic_map(x, cw.r) for x in xs], COL_VIOLET; lw=2.3 * s)
    nseg = size(cw.path, 2)
    m = clamp(round(Int, 2 + ease_out_cubic(min(1.0, local_u * 1.15)) * (nseg - 2)), 2, nseg)
    draw_traj_2d!(ax1, cw.path[1, 1:m], cw.path[2, 1:m]; cmap=magma, lw=1.9 * s, head_r=4.0 * s)

    # Bottom-Left: 2D Coupled Map Cobweb in 3D (two perpendicular 5-segment paths!)
    p2_y = top + h1 + gap
    p2 = make_panel(x1, p2_y, lw_col, bot - p2_y, s; pad_l=14, pad_r=14, pad_t=36, pad_b=20)
    draw_panel!(p2, fb, "Coupled 2D Map Cobweb (3D)", s; subtitle="orange x · pink y", accent=COL_PINK)
    cam = Cam3D(p2, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0), 0.72 + 0.55 * u, 0.48, 0.84, 0.12)
    draw_box_3d!(cam, s; grid=4)
    # Translucent wireframe surfaces f(x,y) & g(x,y)
    g = st.gaxis; ng = length(g)
    for i in 1:2:ng
        draw_polyline!([project_3d(cam, g[i], g[j], st.surf_f[i,j])[1] for j in 1:ng],
                       [project_3d(cam, g[i], g[j], st.surf_f[i,j])[2] for j in 1:ng],
                       with_alpha(COL_AMBER, 0.22); lw=0.8 * s)
        draw_polyline!([project_3d(cam, g[j], g[i], st.surf_g[j,i])[1] for j in 1:ng],
                       [project_3d(cam, g[j], g[i], st.surf_g[j,i])[2] for j in 1:ng],
                       with_alpha(COL_PINK, 0.22); lw=0.8 * s)
    end
    nsteps = clamp(round(Int, 1 + smoothstep(u) * 14), 1, 15)
    kend = min(size(st.pair.xpath, 2), 5 * nsteps + 1)
    draw_traj_3d!(cam, st.pair.xpath[:, 1:kend]; cmap=(v,a)->with_alpha(COL_AMBER, 0.35 + 0.65*v), lw=2.2 * s, head_r=3.6 * s)
    draw_traj_3d!(cam, st.pair.ypath[:, 1:kend]; cmap=(v,a)->with_alpha(COL_PINK, 0.35 + 0.65*v), lw=2.2 * s, head_r=3.6 * s)
    draw_text!(fb.small, @sprintf("step %d / 15  ·  (%.3f, %.3f)", nsteps, st.pair.states[1, nsteps], st.pair.states[2, nsteps]),
               p2.px + 8 * s, p2.py + p2.ph - 12 * s, COL_MUTED)

    # Top-Right: Bifurcation Diagram with live vertical cursor synced to cw.r
    h3 = ch * 0.60
    p3 = make_panel(x2, top, rw_col, h3, s; pad_l=44, pad_r=18, pad_t=38, pad_b=32)
    draw_panel!(p3, fb, "Logistic Period-Doubling Cascade", s; subtitle="r ∈ [2.8, 4.0]", accent=COL_AMBER)
    ax3 = Plot2D(p3, 2.8, 4.0, 0.0, 1.0)
    draw_axes_2d!(ax3, fb, s; nx=6, ny=4, xlabel="Growth rate r", ylabel="attractor x",
                  xfmt=v->@sprintf("%.1f", v), yfmt=v->@sprintf("%.1f", v))
    # Reveal bifurcation diagram smoothly up to max(cw.r, sweep)
    r_show = lerp(2.8, 4.0, min(1.0, u * 1.35))
    keep = findall(x -> x <= r_show, st.bx)
    if !isempty(keep)
        pxs = [map_x(ax3, st.bx[i]) for i in keep]
        pys = [map_y(ax3, st.by[i]) for i in keep]
        draw_points!(pxs, pys, with_alpha(COL_SKY, 0.28); size=max(1.3f0, 1.5f0 * s))
    end
    # Vertical highlight markers for Feigenbaum period doublings
    draw_dashed_line!(map_x(ax3, 3.0), p3.py, map_x(ax3, 3.0), p3.py + p3.ph, with_alpha(COL_EMERALD, 0.5); lw=1.0 * s)
    draw_dashed_line!(map_x(ax3, 3.569945), p3.py, map_x(ax3, 3.569945), p3.py + p3.ph, with_alpha(COL_CORAL, 0.55); lw=1.0 * s)
    draw_text!(fb.small, "r=3", map_x(ax3, 3.0) + 3 * s, p3.py + 8 * s, COL_EMERALD)
    draw_text!(fb.small, "r∞≈3.570", map_x(ax3, 3.57) + 3 * s, p3.py + 8 * s, COL_CORAL)
    # Active cobweb r cursor
    cx = map_x(ax3, cw.r)
    draw_line!(cx, p3.py, cx, p3.py + p3.ph, with_alpha(COL_GOLD, 0.9); lw=2.0 * s)
    draw_dot_glow!(cx, map_y(ax3, cw.states[end]), 4.2 * s, COL_GOLD)

    # Bottom-Right: Feigenbaum constant convergence
    p4_y = top + h3 + gap
    p4 = make_panel(x2, p4_y, rw_col, bot - p4_y, s; pad_l=48, pad_r=22, pad_t=36, pad_b=30)
    draw_panel!(p4, fb, "Feigenbaum Ratio δₙ → 4.6692016…", s; subtitle="superstable roots", accent=COL_EMERALD)
    valid = findall(!isnan, st.ratios)
    ax4 = Plot2D(p4, 0.7, length(valid) + 0.3, 4.655, 4.715)
    draw_axes_2d!(ax4, fb, s; nx=4, ny=3, show_ticks=true, xlabel="Doubling index (period 4 → 1024)",
                  xfmt=v->@sprintf("%.0f", v), yfmt=v->@sprintf("%.3f", v))
    δ_true = 4.66920160910299
    draw_dashed_line!(p4.px, map_y(ax4, δ_true), p4.px + p4.pw, map_y(ax4, δ_true),
                      with_alpha(COL_GOLD, 0.75); lw=1.2 * s)
    draw_text!(fb.mono_sm, "δ = 4.66920…", p4.px + p4.pw - 6 * s, map_y(ax4, δ_true) - 13 * s, COL_GOLD; align=:right)
    nv = clamp(round(Int, 1 + smoothstep(u) * (length(valid) - 1)), 1, length(valid))
    vxs = collect(1:nv)
    vys = [st.ratios[valid[i]] for i in 1:nv]
    if nv >= 2
        draw_curve_2d!(ax4, vxs, vys, COL_EMERALD; lw=2.3 * s)
    end
    for i in 1:nv
        draw_dot_glow!(map_x(ax4, vxs[i]), map_y(ax4, vys[i]), 3.5 * s, COL_WHITE)
    end
    last_i = valid[nv]
    draw_text!(fb.mono_sm, @sprintf("p = %d: ratio = %.6f", Int(st.periods[last_i]), st.ratios[last_i]),
               p4.px + p4.pw - 6 * s, p4.py + 8 * s, COL_CYAN; align=:right)
end

run_chapter(2, setup_ch02, render_ch02)
