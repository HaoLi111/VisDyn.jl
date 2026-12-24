# Chapter 07 — Act VI: Boundaries of Fate (Mandelbrot Escape Times, 3D Survivor Ellipsoid, Neural SDE Survival)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn, StaticArrays, Random

function setup_ch07(cfg::GLConfig)
    # 1. Mandelbrot escape grid (radius 2, 160 steps)
    quadratic(z, k, c) = SVector(z[1]^2 - z[2]^2 + c[1], 2*z[1]*z[2] + c[2])
    xs = -2.15:0.01:0.85; ys = -1.2:0.01:1.2
    mscan = escape_grid(quadratic, xs, ys; initial=SVector(0.0, 0.0), steps=160, radius=2.0)
    b12  = escape_boundary(mscan; k=12)
    b40  = escape_boundary(mscan; k=40)
    b160 = escape_boundary(mscan; k=160)

    # 2. 3D rotating-flow survivor meshes at 3 horizons (k = 20, 60, 120)
    function rotating_flow(u, t)
        x, y, z = u
        q = x*x + 2*y*y + 0.65*z*z
        SVector(-sqrt(2.0)*y, x/sqrt(2.0), 0.0) + (q - 1.0)*u
    end
    r3 = -1.6:0.12:1.6
    s3 = escape_grid(rotating_flow, r3, r3, r3; dt=0.025, steps=120, radius=1.5)
    m_early = escape_boundary(s3; k=20)
    m_mid   = escape_boundary(s3; k=60)
    m_late  = escape_boundary(s3; k=120)

    # 3. 32-neuron recurrent SDE survival curve (from scripts/escape/models.jl)
    function neural_drift(u, t)
        n = length(u)
        [tanh(1.4*u[i] + 0.3*u[mod1(i-1, n)]) - u[i] for i in 1:n]
    end
    sigmas = [0.06, 0.10, 0.15]
    steps_sde = 160; dt_sde = 0.02
    curves = map(sigmas) do σ
        states = zeros(32, 160)
        es = escape_times(neural_drift, states; steps=steps_sde, radius=2.0, dt=dt_sde,
                          diffusion=(u, t) -> σ, seed=42, backend=:cpu)
        ts = (0:steps_sde) .* dt_sde
        frac = [count(>(k), es.step) / length(es.step) for k in 0:steps_sde]
        (σ=σ, ts=collect(ts), frac=frac)
    end

    (; xs=collect(xs), ys=collect(ys), mscan, b12, b40, b160,
       m_early, m_mid, m_late, curves)
end

function render_ch07(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    k_show = clamp(round(Int, 4 + smoothstep(u) * 156), 4, 160)
    draw_chrome!(cfg, fb, meta, u; live_tag=@sprintf("horizon k = %3d steps  (t = %.2f)", k_show, k_show * 0.025))

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 16f0 * s
    w1 = 470f0 * s; w2 = 385f0 * s; w3 = W - 56f0 * s - w1 - w2 - 2 * gap
    x1 = 28f0 * s; x2 = x1 + w1 + gap; x3 = x2 + w2 + gap

    # Panel 1: Mandelbrot escape-time field (built with exact step cutoff k_show!)
    p1 = make_panel(x1, top, w1, ch, s; pad_l=40, pad_r=16, pad_t=40, pad_b=38)
    draw_panel!(p1, fb, "Mandelbrot Escape Times", s; subtitle=@sprintf("k ≤ %d / 160", k_show), accent=COL_AMBER)
    steps_mat = st.mscan.step
    nx, ny = size(steps_mat)
    rgba = Array{UInt8,3}(undef, 4, nx, ny)
    @inbounds for j in 1:ny
        rj = ny - j + 1
        for i in 1:nx
            st_v = steps_mat[i, rj]
            if st_v > k_show
                rgba[1, i, j] = 0x05; rgba[2, i, j] = 0x07; rgba[3, i, j] = 0x0e; rgba[4, i, j] = 0xff
            else
                c = inferno((log1p(st_v) / log1p(160))^0.85)
                rgba[1, i, j] = round(UInt8, c[1]*255); rgba[2, i, j] = round(UInt8, c[2]*255)
                rgba[3, i, j] = round(UInt8, c[3]*255); rgba[4, i, j] = 0xff
            end
        end
    end
    tex = make_rgba_texture(rgba; linear=true)
    gl_draw_textured_quad(tex, p1.px, p1.py, p1.pw, p1.ph)
    delete_texture!(tex)
    ax1 = Plot2D(p1, st.xs[1], st.xs[end], st.ys[1], st.ys[end])
    draw_axes_2d!(ax1, fb, s; nx=4, ny=4, xlabel="Re(c)", ylabel="Im(c)")
    for (bnd, kt, col) in ((st.b12, 12, COL_CYAN), (st.b40, 40, COL_GOLD), (st.b160, 160, COL_WHITE))
        k_show >= kt || continue
        for path in bnd.paths
            draw_curve_2d!(ax1, [q[1] for q in path], [q[2] for q in path], with_alpha(col, 0.85); lw=1.1 * s)
        end
    end
    draw_colorbar!(p1.px, p1.py + p1.ph + 26*s, p1.pw, 7*s, inferno, fb, s; lo="fast exit", hi="survivor")

    # Panel 2: 3D Rotating-Flow Survivor Ellipsoid shrinking with horizon
    p2 = make_panel(x2, top, w2, ch, s; pad_l=14, pad_r=14, pad_t=40, pad_b=24)
    lbl_h = u < 0.36 ? "t = 0.5" : (u < 0.72 ? "t = 1.5" : "t = 3.0")
    draw_panel!(p2, fb, "3D ODE Survivor Set", s; subtitle=lbl_h, accent=COL_CYAN)
    cam = Cam3D(p2, (-1.6, -1.6, -1.6), (1.6, 1.6, 1.6), 0.4 + 1.8 * u, 0.38, 1.05, 0.16)
    draw_box_3d!(cam, s; grid=3)
    draw_mesh_3d!(cam, st.m_early.vertices, st.m_early.faces, with_alpha(COL_VIOLET, 0.11); wire_alpha=0.06, stride=2)
    if u >= 0.33
        draw_mesh_3d!(cam, st.m_mid.vertices, st.m_mid.faces, with_alpha(COL_CYAN, 0.19); wire_alpha=0.10, stride=2)
    end
    if u >= 0.66
        draw_mesh_3d!(cam, st.m_late.vertices, st.m_late.faces, with_alpha(COL_GOLD, 0.30); wire_alpha=0.16, stride=2)
    end
    draw_text!(fb.small, "■ t=0.5   ■ t=1.5   ■ t=3.0 (q = x²+2y²+0.65z²)", p2.px + 6 * s, p2.py + p2.ph - 12 * s, COL_MUTED)

    # Panel 3: Neural SDE Survival Fraction curves
    p3 = make_panel(x3, top, w3, ch, s; pad_l=44, pad_r=16, pad_t=40, pad_b=34)
    draw_panel!(p3, fb, "32D Neural SDE Survival", s; subtitle="160 paths / σ", accent=COL_EMERALD)
    ax3 = Plot2D(p3, 0.0, 3.2, -0.02, 1.05)
    draw_axes_2d!(ax3, fb, s; nx=4, ny=4, xlabel="time t", ylabel="P(‖u‖ ≤ 2)", yfmt=v->@sprintf("%.2f", v))
    cols_s = (COL_EMERALD, COL_AMBER, COL_CORAL)
    for (i, cv) in enumerate(st.curves)
        mc = clamp(round(Int, 2 + smoothstep(u) * (length(cv.ts) - 2)), 2, length(cv.ts))
        draw_curve_2d!(ax3, cv.ts[1:mc], cv.frac[1:mc], cols_s[i]; lw=2.5 * s)
        draw_dot_glow!(map_x(ax3, cv.ts[mc]), map_y(ax3, cv.frac[mc]), 3.8 * s, cols_s[i])
        draw_text!(fb.mono_sm, @sprintf("σ=%.2f: %.0f%%", cv.σ, 100 * cv.frac[mc]),
                   p3.px + 10 * s, p3.py + 22 * s + (i - 1) * 18 * s, cols_s[i])
    end
end

run_chapter(7, setup_ch07, render_ch07)
