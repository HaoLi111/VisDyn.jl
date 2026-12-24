# Chapter 01 — Prologue: Arrows on a Circle (Winding Number, Phase Line, Hopf 2D, Lorenz 3D)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn, StaticArrays

function _draw_vf_2d!(ax::Plot2D, f, xs, ys; len::Real=0.19, lw::Real=1.3, t::Real=0.0, cmap::Function=viridis)
    speeds = [hypot(f(SVector(x, y), t)...) for x in xs, y in ys]
    smax = max(1e-9, maximum(speeds))
    for (i, x) in enumerate(xs), (j, y) in enumerate(ys)
        v = f(SVector(x, y), t)
        sp = speeds[i, j]
        sp < 1e-4 && continue
        ux, uy = v[1] / sp, v[2] / sp
        x1 = map_x(ax, x - 0.5 * len * ux); y1 = map_y(ax, y - 0.5 * len * uy)
        x2 = map_x(ax, x + 0.5 * len * ux); y2 = map_y(ax, y + 0.5 * len * uy)
        c = cmap(0.18 + 0.78 * sqrt(sp / smax), 0.92)
        draw_arrow!(x1, y1, x2, y2, c; lw, head=5.0)
    end
end

function setup_ch01(cfg::GLConfig)
    # 1. Winding field with a hidden spiral-focus equilibrium at (0.15, -0.1)
    fx(x, y) = -(y + 0.1) - 0.45 * (x - 0.15)
    fy(x, y) =  (x - 0.15) - 0.45 * (y + 0.1)
    scan = circle_scan(fx, fy; center=(0.0, 0.0), r=1.0, n=360)
    θs = range(0, 2π; length=361)[1:360]
    ring_x = cos.(θs); ring_y = sin.(θs)
    vecs = [(fx(x, y), fy(x, y)) for (x, y) in zip(ring_x, ring_y)]
    angs = [atan(v[2], v[1]) for v in vecs]
    unwrapped = similar(angs); unwrapped[1] = angs[1]
    for i in 2:length(angs)
        d = angs[i] - angs[i-1]
        while d > π;  d -= 2π; end
        while d < -π; d += 2π; end
        unwrapped[i] = unwrapped[i-1] + d
    end
    unwrapped .-= unwrapped[1]

    # 2. 1D Phase line particles for dx/dt = x - x^3
    p0 = collect(range(-1.45, 1.45; length=17))
    p_hist = Matrix{Float64}(undef, length(p0), 220)
    dt1 = 0.025
    cur = copy(p0)
    for k in 1:size(p_hist, 2)
        p_hist[:, k] .= cur
        cur .+= dt1 .* (cur .- cur.^3)
    end

    # 3. 2D Hopf 5x5 grid (boundary 16, interior 9)
    bnd = state_grid(-1.5:0.75:1.5, -1.5:0.75:1.5; region=:boundary)
    intr = state_grid(-1.5:0.75:1.5, -1.5:0.75:1.5; region=:interior)
    hopf_bnd = [simulate(hopf, collect(s), (0.0, 5.5); dt=0.02) for s in bnd]
    hopf_int = [simulate(hopf, collect(s), (0.0, 5.5); dt=0.02) for s in intr]

    # 4. 3D Lorenz 9 coplanar starts (z = 20)
    lstarts = state_grid([-10.0, 0.0, 10.0], [-10.0, 0.0, 10.0], [20.0])
    lruns = [simulate(lorenz, collect(s), (0.0, 4.2); dt=0.008) for s in lstarts]
    # Sparse 3D arrow grid
    ag = Float64[]
    av = Float64[]
    for x in -14:14:14, y in -16:16:16, z in 8:14:36
        v = lorenz([Float64(x), Float64(y), Float64(z)], 0.0)
        n = max(1e-6, norm(v))
        push!(ag, x, y, z)
        push!(av, v[1]/n, v[2]/n, v[3]/n)
    end
    (; fx, fy, scan, θs, ring_x, ring_y, vecs, unwrapped, p_hist,
       hopf_bnd, hopf_int, lruns,
       ag=reshape(ag, 3, :), av=reshape(av, 3, :))
end

function render_ch01(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    idx_w = clamp(round(Int, 1 + u * (length(st.θs) - 1)), 1, length(st.θs))
    live = @sprintf("θ = %3.0f°   winding = %+.2f", rad2deg(st.θs[idx_w]), st.unwrapped[idx_w] / (2π))
    draw_chrome!(cfg, fb, meta, u; live_tag=live)

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 16f0 * s
    w1 = 440f0 * s; w2 = 380f0 * s; w3 = W - 56f0 * s - w1 - w2 - 2 * gap
    x1 = 28f0 * s; x2 = x1 + w1 + gap; x3 = x2 + w2 + gap

    # Panel 1: Winding number circle + cumulative angle bottom strip
    p1 = make_panel(x1, top, w1, ch * 0.68, s; pad_l=34, pad_r=18, pad_t=40, pad_b=28)
    draw_panel!(p1, fb, "Winding Number & Hidden Equilibrium", s;
                subtitle=@sprintf("index = %+.0f", st.scan.index), accent=COL_CYAN)
    ax1 = Plot2D(p1, -1.45, 1.45, -1.35, 1.35)
    draw_axes_2d!(ax1, fb, s; nx=4, ny=4, show_zero=true, show_ticks=false)
    _draw_vf_2d!(ax1, (v, _) -> SVector(st.fx(v[1], v[2]), st.fy(v[1], v[2])),
                 -1.2:0.35:1.2, -1.2:0.35:1.2; len=0.22, lw=1.0 * s, cmap=(v, a) -> with_alpha(COL_DIM, 0.38))
    # Circle path
    draw_curve_2d!(ax1, st.ring_x, st.ring_y, with_alpha(COL_MUTED, 0.45); lw=1.6 * s)
    draw_curve_2d!(ax1, st.ring_x[1:idx_w], st.ring_y[1:idx_w], COL_CYAN; lw=2.8 * s)
    # Nullcline zero crossings on the rim
    for (xc, yc) in st.scan.xzeros
        draw_circle!(map_x(ax1, xc), map_y(ax1, yc), 4.0 * s, COL_CORAL)
    end
    for (xc, yc) in st.scan.yzeros
        draw_circle!(map_x(ax1, xc), map_y(ax1, yc), 4.0 * s, COL_TEAL)
    end
    # Sampled field arrows along traversed arc
    for k in 1:18:idx_w
        rx, ry = st.ring_x[k], st.ring_y[k]
        vx, vy = st.vecs[k]; n = max(1e-6, hypot(vx, vy))
        c = magma(0.2 + 0.78 * (k / length(st.θs)), 0.92)
        draw_arrow!(map_x(ax1, rx), map_y(ax1, ry),
                    map_x(ax1, rx + 0.30 * vx/n), map_y(ax1, ry + 0.30 * vy/n), c; lw=1.8 * s, head=6.0 * s)
    end
    # Hidden equilibrium glow revealed after halfway
    eq_a = smoothstep((u - 0.35) / 0.3)
    if eq_a > 0.01
        draw_dot_glow!(map_x(ax1, 0.15), map_y(ax1, -0.1), 5.5 * s, with_alpha(COL_GOLD, eq_a))
        draw_text!(fb.small, "f(u★) = 0", map_x(ax1, 0.15) + 10 * s, map_y(ax1, -0.1) - 10 * s,
                   with_alpha(COL_GOLD, eq_a))
    end
    # Moving cursor on rim
    cx, cy = st.ring_x[idx_w], st.ring_y[idx_w]
    draw_dot_glow!(map_x(ax1, cx), map_y(ax1, cy), 4.6 * s, COL_WHITE)
    draw_text!(fb.small, "● dx/dt = 0", p1.px + 6 * s, p1.py + p1.ph - 15 * s, COL_CORAL)
    draw_text!(fb.small, "● dy/dt = 0", p1.px + 92 * s, p1.py + p1.ph - 15 * s, COL_TEAL)

    # Panel 1b: Accumulated angle Δarg(f) / 2π
    p1b_y = top + ch * 0.68 + gap
    p1b = make_panel(x1, p1b_y, w1, bot - p1b_y, s; pad_l=40, pad_r=18, pad_t=34, pad_b=30)
    draw_panel!(p1b, fb, "Accumulated Field Rotation", s; subtitle="Δarg / 2π", accent=COL_GOLD)
    ax1b = Plot2D(p1b, 0.0, 360.0, -0.15, 1.15)
    draw_axes_2d!(ax1b, fb, s; nx=4, ny=2, xlabel="Circle angle θ (deg)", xfmt=v->@sprintf("%.0f", v), yfmt=v->@sprintf("%.1f", v))
    draw_dashed_line!(map_x(ax1b, 0), map_y(ax1b, 1.0), map_x(ax1b, 360), map_y(ax1b, 1.0),
                      with_alpha(COL_GOLD, 0.55); lw=1.0 * s)
    draw_curve_2d!(ax1b, rad2deg.(st.θs[1:idx_w]), st.unwrapped[1:idx_w] ./ (2π), COL_GOLD; lw=2.5 * s)
    draw_dot_glow!(map_x(ax1b, rad2deg(st.θs[idx_w])), map_y(ax1b, st.unwrapped[idx_w] / (2π)), 4.0 * s, COL_WHITE)

    # Panel 2a: 1D Phase line dx/dt = x - x^3
    h2a = ch * 0.34
    p2a = make_panel(x2, top, w2, h2a, s; pad_l=38, pad_r=18, pad_t=36, pad_b=30)
    draw_panel!(p2a, fb, "1D Phase Line: x′ = x − x³", s; subtitle="sinks ±1", accent=COL_EMERALD)
    ax2a = Plot2D(p2a, -1.55, 1.55, -0.85, 0.85)
    draw_axes_2d!(ax2a, fb, s; nx=6, ny=2, show_zero=true, xlabel="state x", yfmt=v->@sprintf("%.1f", v))
    xs1 = range(-1.5, 1.5; length=160)
    with_clip(cfg, p2a.px, p2a.py, p2a.pw, p2a.ph) do
        draw_curve_2d!(ax2a, xs1, xs1 .- xs1.^3, with_alpha(COL_VIOLET, 0.85); lw=2.0 * s)
    end
    # Arrows on axis y = 0
    for xv in -1.35:0.27:1.35
        abs(xv) < 0.08 && continue
        vel = xv - xv^3
        dir = sign(vel)
        c = viridis(0.2 + 0.78 * min(1.0, abs(vel) / 0.6))
        draw_arrow!(map_x(ax2a, xv - dir*0.06), map_y(ax2a, 0), map_x(ax2a, xv + dir*0.08), map_y(ax2a, 0),
                    c; lw=1.6 * s, head=5.0 * s)
    end
    # Animated particles on x-axis
    pk = clamp(round(Int, 1 + smoothstep(min(1.0, u * 1.15)) * (size(st.p_hist, 2) - 1)), 1, size(st.p_hist, 2))
    for i in 1:size(st.p_hist, 1)
        draw_circle!(map_x(ax2a, st.p_hist[i, pk]), map_y(ax2a, 0), 3.4 * s, COL_WHITE)
    end
    draw_circle!(map_x(ax2a, -1.0), map_y(ax2a, 0), 5.5 * s, COL_EMERALD)
    draw_circle!(map_x(ax2a,  1.0), map_y(ax2a, 0), 5.5 * s, COL_EMERALD)
    draw_circle!(map_x(ax2a,  0.0), map_y(ax2a, 0), 5.5 * s, COL_CORAL; filled=false, lw=2.0 * s)

    # Panel 2b: 2D Hopf 5x5 portrait (boundary vs interior)
    p2b_y = top + h2a + gap
    p2b = make_panel(x2, p2b_y, w2, bot - p2b_y, s; pad_l=38, pad_r=18, pad_t=38, pad_b=30)
    draw_panel!(p2b, fb, "2D Hopf: 5×5 Grid", s; subtitle="16 bnd · 9 int", accent=COL_AMBER)
    ax2b = Plot2D(p2b, -1.75, 1.75, -1.75, 1.75)
    draw_axes_2d!(ax2b, fb, s; nx=4, ny=4, show_zero=true, xlabel="x", ylabel="y")
    _draw_vf_2d!(ax2b, hopf, -1.5:0.5:1.5, -1.5:0.5:1.5; len=0.22, lw=1.0 * s, cmap=(v, a)->with_alpha(COL_AXIS, 0.42))
    # Target unit circle
    draw_curve_2d!(ax2b, cos.(st.θs), sin.(st.θs), with_alpha(COL_GOLD, 0.38); lw=1.5 * s)
    for (runs, col) in ((st.hopf_bnd, COL_CYAN), (st.hopf_int, COL_AMBER))
        for r in runs
            m = clamp(round(Int, 2 + smoothstep(u) * (size(r[2], 2) - 2)), 2, size(r[2], 2))
            draw_traj_2d!(ax2b, r[2][1, 1:m], r[2][2, 1:m];
                          cmap=(v, a)->with_alpha(col, 0.25 + 0.7 * v), lw=1.6 * s, head_r=3.0 * s)
            draw_circle!(map_x(ax2b, r[2][1, 1]), map_y(ax2b, r[2][2, 1]), 2.5 * s, with_alpha(col, 0.55))
        end
    end
    draw_circle!(map_x(ax2b, 0), map_y(ax2b, 0), 4.0 * s, COL_CORAL; filled=false, lw=1.8 * s)

    # Panel 3: 3D Lorenz arrows + 9 coplanar starts on z = 20
    p3 = make_panel(x3, top, w3, ch, s; pad_l=14, pad_r=14, pad_t=40, pad_b=24)
    draw_panel!(p3, fb, "3D Lorenz: Plane z = 20", s; subtitle="9 coplanar starts", accent=COL_VIOLET)
    cam = Cam3D(p3, (-22.0, -28.0, 0.0), (22.0, 28.0, 48.0), -0.65 + 0.55 * sin(2π * u * 0.6), 0.34, 0.88, 0.14)
    draw_box_3d!(cam, s)
    # Translucent z = 20 start plane
    pl_pts = [project_3d(cam, -12, -12, 20), project_3d(cam, 12, -12, 20),
              project_3d(cam, 12, 12, 20),   project_3d(cam, -12, 12, 20)]
    q = Float32[pl_pts[1][1] pl_pts[2][1] pl_pts[3][1] pl_pts[4][1];
                pl_pts[1][2] pl_pts[2][2] pl_pts[3][2] pl_pts[4][2]]
    gl_draw_array(q, solid_cols(with_alpha(COL_VIOLET, 0.13), 4), GL_QUADS)
    gl_draw_array(q, solid_cols(with_alpha(COL_VIOLET, 0.45), 4), GL_LINE_LOOP)
    # Sparse 3D velocity arrows
    for j in 1:size(st.ag, 2)
        a = project_3d(cam, st.ag[1, j], st.ag[2, j], st.ag[3, j])
        b = project_3d(cam, st.ag[1, j] + 4.0*st.av[1, j], st.ag[2, j] + 4.0*st.av[2, j], st.ag[3, j] + 4.0*st.av[3, j])
        draw_arrow!(a[1], a[2], b[1], b[2], with_alpha(COL_SKY, 0.38); lw=1.0 * s, head=4.2 * s)
    end
    for r in st.lruns
        U = r[2]
        m = clamp(round(Int, 2 + smoothstep(u) * (size(U, 2) - 2)), 2, size(U, 2))
        draw_traj_3d!(cam, U[:, 1:m]; cmap=magma, lw=1.8 * s, head_r=3.2 * s)
        sp = project_3d(cam, U[1, 1], U[2, 1], U[3, 1])
        draw_circle!(sp[1], sp[2], 3.0 * s, COL_WHITE)
    end
    draw_text!(fb.small, "Start plane z = 20 · reuse runs via dims=(1,3)", p3.px + 8 * s, p3.py + p3.ph - 12 * s, COL_MUTED)
end

run_chapter(1, setup_ch01, render_ch01)
