# Chapter 09 — Act VIII: Do Orbits Forget Their Past? (Regional Ergodicity & Permutation Tests)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn, Random

function _hist2d(xs, ys, xlo, xhi, ylo, yhi, nx, ny)
    H = zeros(Float64, ny, nx)
    for (x, y) in zip(xs, ys)
        ix = clamp(1 + floor(Int, (x - xlo) / (xhi - xlo) * nx), 1, nx)
        iy = clamp(1 + floor(Int, (y - ylo) / (yhi - ylo) * ny), 1, ny)
        H[iy, ix] += 1.0
    end
    # Light 3x3 Gaussian blur for smooth occupation density visual
    S = copy(H)
    for _ in 1:2
        T = similar(S)
        for j in 1:ny, i in 1:nx
            acc = 4.0 * S[j, i]; w = 4.0
            for (dj, di) in ((-1,0),(1,0),(0,-1),(0,1))
                jj = j + dj; ii = i + di
                if 1 <= jj <= ny && 1 <= ii <= nx
                    acc += S[jj, ii]; w += 1.0
                end
            end
            T[j, i] = acc / w
        end
        S .= T
    end
    m = max(1e-12, maximum(S))
    S ./ m
end

function setup_ch09(cfg::GLConfig)
    rng = Xoshiro(42)
    # Lorenz left vs right lobe ensembles
    function sample_lorenz(side)
        starts = [[8.0*side, 8.0*side, 25.0] .+ randn(rng, 3) for _ in 1:6]
        runs = [simulate(lorenz, s, (0.0, 90.0); dt=0.015)[2][:, 1500:8:end] for s in starts]
        xs = reduce(vcat, [r[1, :] for r in runs])
        ys = reduce(vcat, [r[2, :] for r in runs])
        zs = reduce(vcat, [r[3, :] for r in runs])
        keep = findall(>(20.0), zs)
        (xs[keep], ys[keep])
    end
    lor_L = sample_lorenz(-1.0); lor_R = sample_lorenz(1.0)

    # Weakly driven double well (left vs right wells stay separated!)
    dw(u, t) = [u[2], u[1] - u[1]^3 - 0.3*u[2] + 0.14*cos(1.2*t)]
    function sample_dw(side)
        starts = [[side, 0.0] .+ 0.15 .* randn(rng, 2) for _ in 1:6]
        runs = [simulate(dw, s, (0.0, 90.0); dt=0.03)[2][:, 500:4:end] for s in starts]
        (reduce(vcat, [r[1, :] for r in runs]), reduce(vcat, [r[2, :] for r in runs]))
    end
    dw_L = sample_dw(-1.0); dw_R = sample_dw(1.0)

    # History CSV from results/ergodicity/history.csv
    _, hc = read_csv_cols(joinpath(RESULTS_DIR, "ergodicity", "history.csv"))
    sys = hc["system"]; dur = parse_f64_col(hc["window_duration"])
    tst = hc["test"]; dist = parse_f64_col(hc["distance"]); pholm = parse_f64_col(hc["p_holm_within_system"])
    series(sname, tname) = begin
        idx = findall(i -> sys[i] == sname && tst[i] == tname, eachindex(sys))
        (dur[idx], dist[idx], pholm[idx])
    end
    (; lor_L, lor_R, dw_L, dw_R,
       lmmd=series("Lorenz", "mmd"), lks=series("Lorenz", "ks"),
       dmmd=series("Double well", "mmd"), dks=series("Double well", "ks"))
end

function _draw_occ!(p::Panel, fb::FontBank, title::AbstractString, xs, ys, frac::Float64,
                    xlo, xhi, ylo, yhi, acc::RGBA, s::Real; sub::AbstractString="")
    draw_panel!(p, fb, title, s; subtitle=sub, accent=acc)
    n = max(4, round(Int, frac * length(xs)))
    H = _hist2d(xs[1:n], ys[1:n], xlo, xhi, ylo, yhi, 56, 48)
    rgba = Array{UInt8,3}(undef, 4, 56, 48)
    field_to_rgba!(rgba, H, 0.0, 1.0, magma; flip_y=true)
    tex = make_rgba_texture(rgba; linear=true)
    gl_draw_textured_quad(tex, p.px, p.py, p.pw, p.ph)
    delete_texture!(tex)
    draw_rect_outline!(p.px, p.py, p.pw, p.ph, COL_AXIS; lw=0.8 * s)
end

function render_ch09(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    frac = clamp(0.08 + 0.92 * smoothstep(u), 0.08, 1.0)
    draw_chrome!(cfg, fb, meta, u; live_tag=@sprintf("window = %3.0f%%  ·  Lorenz mixes  |  Double well splits", 100frac))

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 14f0 * s
    left_w = (W - 56f0 * s - gap) * 0.56
    right_w = W - 56f0 * s - gap - left_w
    cw = (left_w - gap) * 0.5; rh = (ch - gap) * 0.5

    # 2x2 Occupation Densities
    _draw_occ!(make_panel(28f0*s, top, cw, rh, s; pad_l=12, pad_r=12, pad_t=34, pad_b=12),
               fb, "Lorenz (Left Starts)", st.lor_L[1], st.lor_L[2], frac, -22, 22, -26, 26, COL_EMERALD, s; sub="z > 20 · x–y")
    _draw_occ!(make_panel(28f0*s + cw + gap, top, cw, rh, s; pad_l=12, pad_r=12, pad_t=34, pad_b=12),
               fb, "Lorenz (Right Starts)", st.lor_R[1], st.lor_R[2], frac, -22, 22, -26, 26, COL_EMERALD, s; sub="z > 20 · Holm p=1.0")
    _draw_occ!(make_panel(28f0*s, top + rh + gap, cw, rh, s; pad_l=12, pad_r=12, pad_t=34, pad_b=12),
               fb, "Double Well (Left)", st.dw_L[1], st.dw_L[2], frac, -1.7, 1.7, -1.3, 1.3, COL_CORAL, s; sub="x–v · trapped")
    _draw_occ!(make_panel(28f0*s + cw + gap, top + rh + gap, cw, rh, s; pad_l=12, pad_r=12, pad_t=34, pad_b=12),
               fb, "Double Well (Right)", st.dw_R[1], st.dw_R[2], frac, -1.7, 1.7, -1.3, 1.3, COL_CORAL, s; sub="Holm p=0.015")

    # Right column: Distribution distances over growing windows (MMD & KS)
    rx = 28f0 * s + left_w + gap
    pr1 = make_panel(rx, top, right_w, rh, s; pad_l=48, pad_r=18, pad_t=36, pad_b=30)
    draw_panel!(pr1, fb, "Lorenz: Distances Decay", s; subtitle="mixing across lobes", accent=COL_EMERALD)
    ax1 = Plot2D(pr1, 0.0, 140.0, 0.0, 0.80)
    draw_axes_2d!(ax1, fb, s; nx=4, ny=4, xlabel="window duration", ylabel="distance", xfmt=v->@sprintf("%.0f", v))
    mw = clamp(round(Int, 1 + smoothstep(u) * (length(st.lmmd[1]) - 1)), 1, length(st.lmmd[1]))
    for (ser, col, lbl, oy) in ((st.lmmd, COL_CYAN, "MMD", 8), (st.lks, COL_VIOLET, "KS", 24))
        if mw >= 2; draw_curve_2d!(ax1, ser[1][1:mw], ser[2][1:mw], col; lw=2.3 * s); end
        for i in 1:mw; draw_dot_glow!(map_x(ax1, ser[1][i]), map_y(ax1, ser[2][i]), 3.2 * s, col); end
        draw_text!(fb.mono_sm, @sprintf("%s = %.3f  (p=%.2f)", lbl, ser[2][mw], ser[3][mw]),
                   pr1.px + pr1.pw - 8 * s, pr1.py + oy * s, col; align=:right)
    end

    pr2 = make_panel(rx, top + rh + gap, right_w, rh, s; pad_l=48, pad_r=18, pad_t=36, pad_b=30)
    draw_panel!(pr2, fb, "Double Well: Distances Persist", s; subtitle="distinct basins", accent=COL_CORAL)
    ax2 = Plot2D(pr2, 0.0, 140.0, 0.0, 0.80)
    draw_axes_2d!(ax2, fb, s; nx=4, ny=4, xlabel="window duration", ylabel="distance", xfmt=v->@sprintf("%.0f", v))
    for (ser, col, lbl, oy) in ((st.dmmd, COL_AMBER, "MMD", 8), (st.dks, COL_CORAL, "KS", 24))
        if mw >= 2; draw_curve_2d!(ax2, ser[1][1:mw], ser[2][1:mw], col; lw=2.3 * s); end
        for i in 1:mw; draw_dot_glow!(map_x(ax2, ser[1][i]), map_y(ax2, ser[2][i]), 3.2 * s, col); end
        draw_text!(fb.mono_sm, @sprintf("%s = %.3f  (p=%.3f)", lbl, ser[2][mw], ser[3][mw]),
                   pr2.px + pr2.pw - 8 * s, pr2.py + oy * s, col; align=:right)
    end
end

run_chapter(9, setup_ch09, render_ch09)
