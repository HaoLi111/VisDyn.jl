# Chapter 04 — Act III: Hidden Geometry (2D Nullclines, 3D Lorenz Zero Surfaces, Lyapunov Trap)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn

function setup_ch04(cfg::GLConfig)
    # 1. 2D FitzHugh-Nagumo isocontours (matching scripts/renderers/scenes.jl)
    fhn_layers = []
    for i in 1:2
        levels = i == 1 ? (-0.4, 0.0, 0.4) : (-0.06, 0.0, 0.06)
        for g in isocontours(fitzhugh_nagumo, -2.5:0.04:2.5, -1.0:0.03:2.0; component=i, levels)
            push!(fhn_layers, (i=i, g=g))
        end
    end
    t_fhn, U_fhn = simulate(fitzhugh_nagumo, [-1.0, 0.0], (0.0, 65.0); dt=0.05)

    # 2. 3D Lorenz derivative zero surfaces via marching cubes
    lgrid = (-20:1.6:20, -28:2.0:28, 0:1.8:50)
    lmeshes = [nullcline_mesh(lorenz, lgrid...; component=i) for i in 1:3]
    t_lor, U_lor = simulate(lorenz, ones(3), (0.0, 26.0); dt=0.01)

    # 3. 2D Lyapunov damped oscillator V(u) = (x^2+y^2)/2, Vdot = -γ y^2
    V(u) = sum(abs2, u) / 2.0
    fdamp(u, t) = [u[2], -u[1] - 0.24 * u[2]]
    t_ly, U_ly = simulate(fdamp, [1.4, 0.0], (0.0, 24.0); dt=0.02)
    ltr = lyapunov_trace(fdamp, V, t_ly, U_ly)

    # 4. 3D Lyapunov trapping sphere V = 1
    g3(u, t) = [-u[2] - 0.12*u[1], u[1] - 0.12*u[2], -0.16*u[3]]
    t_l3, U_l3 = simulate(g3, [1.1, 0.0, 0.8], (0.0, 24.0); dt=0.025)
    r3 = -1.6:0.16:1.6
    sphere = only(lyapunov_levels(V, r3, r3, r3; levels=[1.0]))

    (; fhn_layers, t_fhn, U_fhn, lmeshes, t_lor, U_lor, t_ly, U_ly, ltr, t_l3, U_l3, sphere)
end

function render_ch04(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    m_ly = clamp(round(Int, 2 + smoothstep(u) * (length(st.t_ly) - 2)), 2, length(st.t_ly))
    live = @sprintf("V(t) = %.3f   V̇(t) = %+.3f", st.ltr.values[m_ly], st.ltr.rates[m_ly])
    draw_chrome!(cfg, fb, meta, u; live_tag=live)

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 16f0 * s
    w1 = 380f0 * s; w2 = 445f0 * s; w3 = W - 56f0 * s - w1 - w2 - 2 * gap
    x1 = 28f0 * s; x2 = x1 + w1 + gap; x3 = x2 + w2 + gap

    # Panel 1: 2D FitzHugh-Nagumo transparent nullclines & nearby levels
    p1 = make_panel(x1, top, w1, ch, s; pad_l=40, pad_r=16, pad_t=40, pad_b=32)
    draw_panel!(p1, fb, "2D Transparent Nullclines", s; subtitle="FitzHugh–Nagumo", accent=COL_CYAN)
    ax1 = Plot2D(p1, -2.5, 2.5, -1.0, 2.0)
    draw_axes_2d!(ax1, fb, s; nx=5, ny=3, show_zero=true, xlabel="voltage V", ylabel="recovery w")
    for (; i, g) in st.fhn_layers
        base = i == 1 ? COL_CYAN : COL_VIOLET
        alpha = g.level == 0 ? 0.92 : 0.28
        lw = g.level == 0 ? 2.4 * s : 1.1 * s
        for path in g.paths
            draw_curve_2d!(ax1, [pt[1] for pt in path], [pt[2] for pt in path], with_alpha(base, alpha); lw)
        end
    end
    mf = clamp(round(Int, 2 + smoothstep(u) * (size(st.U_fhn, 2) - 2)), 2, size(st.U_fhn, 2))
    draw_traj_2d!(ax1, st.U_fhn[1, 1:mf], st.U_fhn[2, 1:mf]; cmap=magma, lw=2.3 * s, head_r=4.2 * s)
    draw_text!(fb.small, "— dV/dt = 0", p1.px + 8 * s, p1.py + p1.ph - 26 * s, COL_CYAN)
    draw_text!(fb.small, "— dw/dt = 0", p1.px + 8 * s, p1.py + p1.ph - 12 * s, COL_VIOLET)

    # Panel 2: 3D Lorenz derivative zero surfaces (rotating!)
    p2 = make_panel(x2, top, w2, ch, s; pad_l=14, pad_r=14, pad_t=40, pad_b=24)
    draw_panel!(p2, fb, "3D Lorenz Derivative Zero Surfaces", s; subtitle="dx·dy·dz/dt = 0", accent=COL_AMBER)
    cam2 = Cam3D(p2, (-20.0, -28.0, 0.0), (20.0, 28.0, 50.0), -0.65 + 1.35 * u, 0.36 + 0.12 * sin(2π * u), 0.92, 0.16)
    draw_box_3d!(cam2, s)
    mesh_cols = (with_alpha(COL_CYAN, 0.12), with_alpha(COL_VIOLET, 0.12), with_alpha(COL_AMBER, 0.10))
    with_clip(cfg, p2.px, p2.py, p2.pw, p2.ph) do
        for i in 1:3
            draw_mesh_3d!(cam2, st.lmeshes[i].vertices, st.lmeshes[i].faces, mesh_cols[i]; wire_alpha=0.0, stride=1)
        end
    end
    ml = clamp(round(Int, 2 + smoothstep(u) * (size(st.U_lor, 2) - 2)), 2, size(st.U_lor, 2))
    draw_traj_3d!(cam2, st.U_lor[:, 1:ml]; cmap=magma, lw=2.2 * s, head_r=4.2 * s)
    # Mark Lorenz equilibria ±(√72, √72, 27) and origin
    for eq in ((0.0, 0.0, 0.0), (sqrt(72), sqrt(72), 27.0), (-sqrt(72), -sqrt(72), 27.0))
        sp = project_3d(cam2, eq...)
        draw_dot_glow!(sp[1], sp[2], 3.8 * s, COL_GOLD)
    end
    draw_text!(fb.small, "■ dx/dt=0   ■ dy/dt=0   ■ dz/dt=0   ● equilibria", p2.px + 8 * s, p2.py + p2.ph - 12 * s, COL_MUTED)

    # Panel 3a (top): 2D Lyapunov sublevel trapping + 3b (bottom): 3D sphere & V(t)
    h3a = ch * 0.50
    p3a = make_panel(x3, top, w3, h3a, s; pad_l=38, pad_r=14, pad_t=36, pad_b=26)
    draw_panel!(p3a, fb, "Lyapunov Trap: V = ½(x² + y²)", s; subtitle="V̇ = −γy² ≤ 0", accent=COL_EMERALD)
    ax3 = Plot2D(p3a, -1.65, 1.65, -1.65, 1.65)
    draw_axes_2d!(ax3, fb, s; nx=4, ny=4, show_zero=true, xlabel="x", ylabel="y")
    θ = range(0, 2π; length=120)
    for (rv, col, lw) in ((0.5, with_alpha(COL_EMERALD, 0.2), 1.0*s),
                          (1.0, with_alpha(COL_EMERALD, 0.35), 1.2*s),
                          (1.4, with_alpha(COL_GOLD, 0.8), 2.0*s))
        draw_curve_2d!(ax3, rv .* cos.(θ), rv .* sin.(θ), col; lw)
    end
    draw_traj_2d!(ax3, st.U_ly[1, 1:m_ly], st.U_ly[2, 1:m_ly]; cmap=magma, lw=2.2 * s, head_r=3.8 * s)
    draw_text!(fb.small, "trapping ring V(0)=0.98", p3a.px + 6 * s, p3a.py + p3a.ph - 12 * s, COL_GOLD)

    # Panel 3b: 3D sphere V = 1 enclosing orbit + energy curve strip
    p3b_y = top + h3a + gap
    p3b = make_panel(x3, p3b_y, w3, bot - p3b_y, s; pad_l=12, pad_r=12, pad_t=34, pad_b=14)
    draw_panel!(p3b, fb, "3D Energy Sphere V = 1", s; subtitle="strict decay", accent=COL_SKY)
    cam3 = Cam3D(p3b, (-1.6, -1.6, -1.6), (1.6, 1.6, 1.6), 0.5 + 1.5 * u, 0.35, 0.92, 0.12)
    draw_box_3d!(cam3, s; grid=2)
    draw_mesh_3d!(cam3, st.sphere.vertices, st.sphere.faces, with_alpha(COL_SKY, 0.16); wire_alpha=0.14, stride=2)
    m3 = clamp(round(Int, 2 + smoothstep(u) * (size(st.U_l3, 2) - 2)), 2, size(st.U_l3, 2))
    draw_traj_3d!(cam3, st.U_l3[:, 1:m3]; cmap=viridis, lw=2.2 * s, head_r=3.8 * s)
    draw_text!(fb.mono_sm, @sprintf("V(t) = %.3f  (0 violations)", st.ltr.values[m_ly]),
               p3b.px + 6 * s, p3b.py + p3b.ph - 12 * s, COL_EMERALD)
end

run_chapter(4, setup_ch04, render_ch04)
