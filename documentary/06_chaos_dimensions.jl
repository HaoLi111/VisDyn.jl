# Chapter 06 — Act V: Anatomy of Chaos (Poincaré Section, Tangent Ellipsoid, Lyapunov Spectrum, Dimensions)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn, LinearAlgebra

function setup_ch06(cfg::GLConfig)
    # 1. Lorenz trajectory & Poincaré section at z = 27
    t, U = simulate(lorenz, ones(3), (0.0, 140.0); dt=0.008)
    sec = poincare_map(t, U, [0.0, 0.0, 1.0], 27.0; direction=1)

    # 2. Divergence trace (two nearby starts separated by δ = 1e-6)
    tr_div = divergence_trace(lorenz, ones(3), (0.0, 40.0); dt=0.01, every=20)

    # 3. Load real dimension convergence & local dimension CSVs from results/
    _, dh = read_csv_cols(joinpath(RESULTS_DIR, "dimension_history.csv"))
    dh_T   = parse_f64_col(dh["time"])
    dh_box = parse_f64_col(dh["flow_box"])
    dh_cor = parse_f64_col(dh["flow_correlation"])
    dh_inf = parse_f64_col(dh["flow_information"])
    dh_ky  = parse_f64_col(dh["lyapunov_dimension"])

    _, ld = read_csv_cols(joinpath(RESULTS_DIR, "local_dimensions.csv"))
    ld_dim = parse_f64_col(ld["local_dimension"])
    ld_gro = parse_f64_col(ld["growth_rate"])

    # Classic Lorenz Lyapunov spectrum from ChaosTools / literature (also verified in diagnostics.csv)
    λ_spec = [0.9056, 0.0, -14.5723]
    if isfile(joinpath(RESULTS_DIR, "diagnostics.csv"))
        _, dc = read_csv_cols(joinpath(RESULTS_DIR, "diagnostics.csv"))
        if haskey(dc, "metric") && haskey(dc, "value")
            for (m, v) in zip(dc["metric"], dc["value"])
                m == "lambda_1" && (λ_spec[1] = parse(Float64, v))
                m == "lambda_2" && (λ_spec[2] = parse(Float64, v))
                m == "lambda_3" && (λ_spec[3] = parse(Float64, v))
            end
        end
    end

    (; t, U, sec, tr_div, dh_T, dh_box, dh_cor, dh_inf, dh_ky, ld_dim, ld_gro, λ_spec)
end

function render_ch06(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    dky = st.dh_ky[end]
    draw_chrome!(cfg, fb, meta, u; live_tag=@sprintf("λ₁ ≈ %+.3f   D_KY ≈ %.3f", st.λ_spec[1], dky))

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 16f0 * s
    cw = (W - 56f0 * s - 2 * gap) / 3.0
    x1 = 28f0 * s; x2 = x1 + cw + gap; x3 = x2 + cw + gap

    # Column 1 Top: 3D Lorenz sliced by plane z = 27
    h_top = ch * 0.54
    p1a = make_panel(x1, top, cw, h_top, s; pad_l=12, pad_r=12, pad_t=36, pad_b=16)
    draw_panel!(p1a, fb, "Poincaré Slice (z = 27)", s; subtitle="upward crossings", accent=COL_AMBER)
    cam = Cam3D(p1a, (-20.0, -28.0, 0.0), (20.0, 28.0, 50.0), -0.68 + 0.9 * u, 0.30, 1.06, 0.16)
    draw_box_3d!(cam, s; grid=3)
    # Translucent slice plane z = 27
    pl = [project_3d(cam, -20, -28, 27), project_3d(cam, 20, -28, 27),
          project_3d(cam, 20, 28, 27),   project_3d(cam, -20, 28, 27)]
    q = Float32[pl[1][1] pl[2][1] pl[3][1] pl[4][1]; pl[1][2] pl[2][2] pl[3][2] pl[4][2]]
    gl_draw_array(q, solid_cols(with_alpha(COL_AMBER, 0.14), 4), GL_QUADS)
    gl_draw_array(q, solid_cols(with_alpha(COL_AMBER, 0.65), 4), GL_LINE_LOOP)
    ml = clamp(round(Int, 400 + smoothstep(u) * 3600), 400, min(4000, size(st.U, 2)))
    draw_traj_3d!(cam, st.U[:, 1:2:ml]; cmap=magma, lw=1.25 * s, head_r=3.0 * s)
    nc = size(st.sec.coords, 2)
    mc = clamp(round(Int, 4 + smoothstep(u) * (nc - 4)), 4, nc)
    for k in 1:mc
        sp = project_3d(cam, st.sec.coords[1, k], st.sec.coords[2, k], st.sec.coords[3, k])
        draw_circle!(sp[1], sp[2], 2.5 * s, magma(k / nc, 0.9))
    end

    # Column 1 Bottom: 1D Return Map x_n -> x_{n+1}
    p1b_y = top + h_top + gap
    p1b = make_panel(x1, p1b_y, cw, bot - p1b_y, s; pad_l=42, pad_r=14, pad_t=34, pad_b=30)
    draw_panel!(p1b, fb, "Return Map: xₙ → xₙ₊₁", s; subtitle=@sprintf("%d visits", mc), accent=COL_CYAN)
    from_x = st.sec.from[1, :]; to_x = st.sec.to[1, :]
    xlo, xhi = extrema(vcat(from_x, to_x)); pad = 0.08 * (xhi - xlo)
    axr = Plot2D(p1b, xlo - pad, xhi + pad, xlo - pad, xhi + pad)
    draw_axes_2d!(axr, fb, s; nx=4, ny=4, xlabel="crossing xₙ", ylabel="xₙ₊₁")
    mret = min(mc, length(from_x))
    pxs = [map_x(axr, from_x[k]) for k in 1:mret]
    pys = [map_y(axr, to_x[k]) for k in 1:mret]
    cols = Matrix{Float32}(undef, 4, mret)
    for k in 1:mret
        cc = magma(k / max(1, length(from_x)), 0.92)
        cols[1, k] = cc[1]; cols[2, k] = cc[2]; cols[3, k] = cc[3]; cols[4, k] = cc[4]
    end
    draw_points_colored!(pxs, pys, cols; size=3.4 * s)

    # Column 2 Top: Running Lyapunov Exponent & Animated Tangent Ellipsoid
    p2a = make_panel(x2, top, cw, h_top, s; pad_l=46, pad_r=16, pad_t=36, pad_b=30)
    draw_panel!(p2a, fb, "Stretching & Lyapunov Estimate", s; subtitle="rescaled vs raw", accent=COL_CORAL)
    axd = Plot2D(p2a, 0.0, st.tr_div.times[end], -0.4, 2.2)
    draw_axes_2d!(axd, fb, s; nx=4, ny=4, show_zero=true, xlabel="time t", ylabel="rate λ̂(t)")
    draw_dashed_line!(p2a.px, map_y(axd, st.λ_spec[1]), p2a.px + p2a.pw, map_y(axd, st.λ_spec[1]),
                      with_alpha(COL_GOLD, 0.8); lw=1.3 * s)
    draw_text!(fb.mono_sm, @sprintf("QR λ₁ = %+.3f", st.λ_spec[1]), p2a.px + p2a.pw - 6 * s,
               map_y(axd, st.λ_spec[1]) - 13 * s, COL_GOLD; align=:right)
    md = clamp(round(Int, 2 + smoothstep(u) * (length(st.tr_div.times) - 2)), 2, length(st.tr_div.times))
    draw_curve_2d!(axd, st.tr_div.times[1:md], st.tr_div.exponent[1:md], COL_CORAL; lw=2.3 * s)
    draw_dot_glow!(map_x(axd, st.tr_div.times[md]), map_y(axd, st.tr_div.exponent[md]), 3.8 * s, COL_WHITE)
    # Inset morphing tangent ellipse (sphere → stretched ellipsoid!)
    ecx = p2a.px + p2a.pw - 54 * s; ecy = p2a.py + 52 * s
    er = 22f0 * s
    sx_e = 1.0 + 0.85 * u; sy_e = 1.0 / sx_e
    θe = range(0, 2π; length=64)
    ang = 0.5 + 0.7 * u
    ex = [ecx + er * (sx_e*cos(θ)*cos(ang) - sy_e*sin(θ)*sin(ang)) for θ in θe]
    ey = [ecy + er * (sx_e*cos(θ)*sin(ang) + sy_e*sin(θ)*cos(ang)) for θ in θe]
    draw_circle!(ecx, ecy, er, with_alpha(COL_CYAN, 0.22); filled=false, lw=1.0 * s)
    draw_polyline!(ex, ey, COL_CYAN; lw=1.8 * s, closed=true)
    draw_text!(fb.small, "δV→stretch", ecx, ecy + 28 * s, COL_DIM; align=:center)

    # Column 2 Bottom: Full QR Lyapunov Spectrum bar chart
    p2b = make_panel(x2, p1b_y, cw, bot - p1b_y, s; pad_l=48, pad_r=16, pad_t=34, pad_b=30)
    draw_panel!(p2b, fb, "Full QR Lyapunov Spectrum", s; subtitle="Σλᵢ < 0 (dissipative)", accent=COL_VIOLET)
    axl = Plot2D(p2b, 0.3, 3.7, -16.5, 3.0)
    draw_axes_2d!(axl, fb, s; nx=3, ny=3, show_zero=true, xfmt=v->@sprintf("λ%d", round(Int, v)), yfmt=v->@sprintf("%.0f", v))
    yz = map_y(axl, 0.0)
    bw_bar = 44f0 * s
    for (i, val) in enumerate(st.λ_spec)
        cx = map_x(axl, Float64(i))
        vy = map_y(axl, val)
        col = val > 0.1 ? COL_CORAL : (abs(val) < 0.1 ? COL_MUTED : COL_SKY)
        top_b = min(yz, vy); h_b = max(2f0, abs(yz - vy))
        draw_rect!(cx - bw_bar*0.5, top_b, bw_bar, h_b, with_alpha(col, 0.85))
        draw_text!(fb.mono_sm, @sprintf("%+.2f", val), cx, val >= 0 ? top_b - 13*s : top_b + h_b + 3*s, col; align=:center)
    end

    # Column 3 Top: Dimension Convergence vs Kaplan-Yorke
    p3a = make_panel(x3, top, cw, h_top, s; pad_l=44, pad_r=16, pad_t=36, pad_b=30)
    draw_panel!(p3a, fb, "Dimension Convergence (Flow)", s; subtitle="vs Kaplan–Yorke", accent=COL_EMERALD)
    axc = Plot2D(p3a, log2(st.dh_T[1]) - 0.2, log2(st.dh_T[end]) + 0.2, 1.82, 2.18)
    draw_axes_2d!(axc, fb, s; nx=5, ny=4, xlabel="log₂(window T)", xfmt=v->@sprintf("%.0f", v), yfmt=v->@sprintf("%.2f", v))
    lt = log2.(st.dh_T)
    mc_d = clamp(round(Int, 1 + smoothstep(u) * (length(lt) - 1)), 1, length(lt))
    draw_curve_2d!(axc, lt, st.dh_ky, with_alpha(COL_GOLD, 0.78); lw=1.6 * s)
    if mc_d >= 2
        draw_curve_2d!(axc, lt[1:mc_d], st.dh_inf[1:mc_d], COL_CYAN; lw=2.2 * s)
        draw_curve_2d!(axc, lt[1:mc_d], st.dh_cor[1:mc_d], COL_VIOLET; lw=2.0 * s)
        draw_curve_2d!(axc, lt[1:mc_d], st.dh_box[1:mc_d], COL_AMBER; lw=2.0 * s)
    end
    for i in 1:mc_d
        draw_circle!(map_x(axc, lt[i]), map_y(axc, st.dh_inf[i]), 3.0 * s, COL_CYAN)
        draw_circle!(map_x(axc, lt[i]), map_y(axc, st.dh_cor[i]), 2.6 * s, COL_VIOLET)
        draw_circle!(map_x(axc, lt[i]), map_y(axc, st.dh_box[i]), 2.6 * s, COL_AMBER)
    end
    draw_text!(fb.small, "— D_KY  — Info  — Corr  — Box", p3a.px + 6 * s, p3a.py + 8 * s, COL_MUTED)

    # Column 3 Bottom: Local dimensions vs directional growth scatter
    p3b = make_panel(x3, p1b_y, cw, bot - p1b_y, s; pad_l=44, pad_r=16, pad_t=34, pad_b=30)
    draw_panel!(p3b, fb, "Local Dimension vs Growth", s; subtitle="finite window", accent=COL_SKY)
    vld = findall(i -> isfinite(st.ld_dim[i]) && isfinite(st.ld_gro[i]), eachindex(st.ld_dim))
    xlo, xhi = extrema(st.ld_gro[vld]); ylo, yhi = extrema(st.ld_dim[vld])
    axld = Plot2D(p3b, xlo - 0.1, xhi + 0.1, ylo - 0.1, yhi + 0.1)
    draw_axes_2d!(axld, fb, s; nx=4, ny=3, show_zero=true, xlabel="local growth rate", ylabel="local D")
    ml_d = clamp(round(Int, 10 + smoothstep(u) * (length(vld) - 10)), 10, length(vld))
    sub_idx = vld[1:ml_d]
    draw_points!([map_x(axld, st.ld_gro[i]) for i in sub_idx],
                 [map_y(axld, st.ld_dim[i]) for i in sub_idx],
                 with_alpha(COL_SKY, 0.52); size=3.0 * s)
end

run_chapter(6, setup_ch06, render_ch06)
