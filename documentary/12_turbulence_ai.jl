# Chapter 12 — Act XI: Turbulence, Modes & Neural Operator Audits (+ Epilogue)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn, FFTW

function setup_ch12(cfg::GLConfig)
    # 1. Kuramoto–Sivashinsky 1D spacetime chaos (pure FFTW ETDRK4/integrating factor)
    n_ks = 64; L_ks = 22.0
    x_ks = range(0.0, L_ks; length=n_ks+1)[1:n_ks]
    k_ks = 2π / L_ks .* rfftfreq(n_ks, n_ks)
    lin = k_ks.^2 .- k_ks.^4
    mask = abs.(rfftfreq(n_ks, n_ks)) .< (n_ks / 3.0)
    u0 = cos.(2π .* x_ks ./ L_ks) .+ 0.1 .* sin.(4π .* x_ks ./ L_ks)
    dt = 0.05; frames = 160; sub = 12
    ks_hist = Matrix{Float32}(undef, n_ks, frames)
    uh = rfft(u0)
    e1 = exp.(lin .* dt); e2 = exp.(0.5 .* lin .* dt)
    nl(w) = mask .* (-0.5im .* k_ks .* rfft(irfft(w, n_ks).^2))
    # Simple exponential time-differencing RK2 (rock-solid at dt=0.05 for KS)
    for f in 1:frames
        ks_hist[:, f] .= Float32.(irfft(uh, n_ks))
        for _ in 1:sub
            n1 = nl(uh)
            ut = e1 .* uh .+ dt .* e1 .* n1
            n2 = nl(ut)
            uh = e1 .* uh .+ 0.5 * dt .* (e1 .* n1 .+ n2)
        end
    end

    # 2. 2D Navier–Stokes decaying vortex mergers (spectral vorticity, 64x64)
    nv = 64; Lv = 2π; ν = 8e-3
    kx = 2π / Lv .* rfftfreq(nv, nv)
    ky = 2π / Lv .* fftfreq(nv, nv)
    k2 = [kx[i]^2 + ky[j]^2 for i in 1:length(kx), j in 1:length(ky)]
    invk2 = ifelse.(k2 .> 0, 1.0 ./ max.(k2, eps()), 0.0)
    dealias = Float64.((abs.(rfftfreq(nv, nv)) .< nv/3) .& (abs.(fftfreq(nv, nv))' .< nv/3))
    xg = range(0.0, Lv; length=nv+1)[1:nv]
    ω0 = zeros(Float64, nv, nv)
    # Paired vortices that roll up & merge cleanly!
    for (cx, cy, sgn) in ((2.1, 3.1, 1.0), (2.9, 3.2, 1.0), (4.2, 2.7, -1.0), (4.1, 3.6, -1.0),
                          (3.0, 1.8, 0.7), (3.4, 4.5, -0.7))
        for j in 1:nv, i in 1:nv
            r2 = (xg[i] - cx)^2 + (xg[j] - cy)^2
            ω0[i, j] += 4.5 * sgn * exp(-r2 / 0.28)
        end
    end
    F2 = plan_rfft(ω0); Fi2 = inv(F2)
    ωh = F2 * ω0
    dtv = 0.01; nvf = 32; subv = 24
    ns_frames = Vector{Matrix{Float32}}(undef, nvf)
    ns_shells = Vector{Vector{Float64}}(undef, nvf)
    k_axis = nothing
    nl_ns(w) = begin
        ψh = invk2 .* w
        ux = Fi2 * (im .* ky' .* ψh)
        uy = Fi2 * (-im .* kx .* ψh)
        ωx = Fi2 * (im .* kx .* w)
        ωy = Fi2 * (im .* ky' .* w)
        dealias .* (-(F2 * (ux .* ωx .+ uy .* ωy)))
    end
    e_ns = exp.(-ν .* k2 .* dtv)
    for f in 1:nvf
        ω_r = Fi2 * copy(ωh)
        ns_frames[f] = Float32.(ω_r)
        ss = shell_spectrum(ω_r; lengths=(Lv, Lv))
        ns_shells[f] = ss.E
        k_axis === nothing && (k_axis = ss.k)
        for _ in 1:subv
            n1 = nl_ns(ωh)
            wt = e_ns .* ωh .+ dtv .* e_ns .* n1
            n2 = nl_ns(wt)
            ωh = dealias .* (e_ns .* ωh .+ 0.5 * dtv .* (e_ns .* n1 .+ n2))
        end
    end

    # 3. Neural Operator (FNO) vs Solver scorecard from results/fields/surrogate.csv
    _, sc = read_csv_cols(joinpath(RESULTS_DIR, "fields", "surrogate.csv"))
    s_mod = sc["model"]; s_err = parse_f64_col(sc["one_step_error"])
    s_hor = parse_f64_col(sc["horizon_lyapunov_times"])
    s_att = parse_f64_col(sc["steps_near_attractor"])
    s_l1  = parse_f64_col(sc["lambda1"]); s_l10 = parse_f64_col(sc["lambda10"])
    s_law = sc["distilled_law"]

    # Pick 4 headline rows
    keep_rows = [1, 3, 5, 8]  # solver dt=0.05, solver dt=1, network+kicks s1, network no-kicks s1
    cards = [(name=s_mod[i], err=s_err[i], hor=s_hor[i], att=s_att[i], l1=s_l1[i], l10=s_l10[i], law=s_law[i])
             for i in keep_rows]

    (; ks_hist, ns_frames, ns_shells, k_axis, cards)
end

function render_ch12(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    draw_chrome!(cfg, fb, meta, u; live_tag="ETDRK4 · Navier–Stokes · FNO Audit · distilled PDE")

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 14f0 * s
    h_top = ch * 0.49; h_bot = ch - h_top - gap
    w3 = (W - 56f0 * s - 2 * gap) / 3.0
    x1 = 28f0 * s; x2 = x1 + w3 + gap; x3 = x2 + w3 + gap

    # Top-Left: Kuramoto–Sivashinsky flame-front spacetime chaos
    p1 = make_panel(x1, top, w3, h_top, s; pad_l=38, pad_r=12, pad_t=34, pad_b=28)
    draw_panel!(p1, fb, "Kuramoto–Sivashinsky", s; subtitle="λ₁≈+0.051 · D_KY≈5.24", accent=COL_AMBER)
    nx_k, nt_k = size(st.ks_hist)
    rk = Array{UInt8,3}(undef, 4, nt_k, nx_k)
    field_to_rgba!(rk, st.ks_hist, -2.5, 2.5, inferno; flip_y=true)
    tk = make_rgba_texture(rk; linear=true)
    urev = clamp(smoothstep(u * 1.1), 0.05, 1.0)
    gl_draw_textured_quad(tk, p1.px, p1.py, Float32(p1.pw * urev), p1.ph; u1=Float32(urev))
    delete_texture!(tk)
    draw_axes_2d!(Plot2D(p1, 0.0, 96.0, 0.0, 22.0), fb, s; nx=4, ny=3, xlabel="time t", ylabel="x")

    # Top-Center: 2D Navier–Stokes Vortex Mergers
    p2 = make_panel(x2, top, w3, h_top, s; pad_l=14, pad_r=14, pad_t=34, pad_b=24)
    draw_panel!(p2, fb, "2D Navier–Stokes", s; subtitle="vorticity ω(x,y,t)", accent=COL_CYAN)
    vf = st.ns_frames[clamp(round(Int, 1 + u * (length(st.ns_frames) - 1)), 1, length(st.ns_frames))]
    nv = size(vf, 1)
    vmax = max(1.0, maximum(abs.(vf)) * 0.85)
    rv = Array{UInt8,3}(undef, 4, nv, nv)
    field_to_rgba!(rv, permutedims(vf, (2, 1)), -vmax, vmax, turb_cmap; flip_y=true)
    tv = make_rgba_texture(rv; linear=true)
    gl_draw_textured_quad(tv, p2.px, p2.py, p2.pw, p2.ph)
    delete_texture!(tv)
    draw_rect_outline!(p2.px, p2.py, p2.pw, p2.ph, COL_AXIS; lw=0.8 * s)
    draw_colorbar!(p2.px, p2.py + p2.ph + 7*s, p2.pw, 6*s, turb_cmap, fb, s; lo="ω < 0", hi="ω > 0")

    # Top-Right: Turbulent Shell Energy Spectrum
    p3 = make_panel(x3, top, w3, h_top, s; pad_l=44, pad_r=14, pad_t=34, pad_b=28)
    draw_panel!(p3, fb, "Turbulent Shell Spectrum", s; subtitle="enstrophy cascade", accent=COL_SKY)
    fi = clamp(round(Int, 1 + u * (length(st.ns_shells) - 1)), 1, length(st.ns_shells))
    sp0 = st.ns_shells[1]; spc = st.ns_shells[fi]
    vk = findall(i -> st.k_axis[i] > 0 && spc[i] > 1e-8, eachindex(st.k_axis))
    if !isempty(vk)
        lk = log10.(st.k_axis[vk])
        ax3 = Plot2D(p3, lk[1] - 0.05, lk[end] + 0.05, -5.0, 2.2)
        draw_axes_2d!(ax3, fb, s; nx=4, ny=3, xlabel="log₁₀ wavenumber k", ylabel="log₁₀ E(k)")
        v0 = findall(i -> st.k_axis[i] > 0 && sp0[i] > 1e-8, eachindex(st.k_axis))
        with_clip(cfg, p3.px, p3.py, p3.pw, p3.ph) do
            draw_curve_2d!(ax3, log10.(st.k_axis[v0]), log10.(max.(sp0[v0], 1e-8)), with_alpha(COL_MUTED, 0.4); lw=1.3 * s)
            draw_curve_2d!(ax3, lk, log10.(max.(spc[vk], 1e-8)), COL_SKY; lw=2.3 * s)
        end
    end
    draw_text!(fb.small, "— t=0  — current", p3.px + 86*s, p3.py + 3*s, COL_MUTED)

    # Bottom-Left (wide): Neural Operator (FNO) vs Solver Scorecard!
    by = top + h_top + gap
    bw_l = (W - 56f0 * s - gap) * 0.63; bw_r = W - 56f0 * s - gap - bw_l
    p4 = make_panel(28f0 * s, by, bw_l, h_bot, s; pad_l=14, pad_r=14, pad_t=34, pad_b=14)
    draw_panel!(p4, fb, "Neural Operator vs Solver Scorecard (surrogate.csv)", s;
                subtitle="one-step error ≠ long rollout!", accent=COL_CORAL)
    headers = [("Model", 0.0), ("1-step err", 0.28), ("Horizon", 0.46), ("Near attr.", 0.62), ("λ₁ / λ₁₀", 0.80)]
    y0 = p4.py + 6*s
    for (lbl, xf) in headers
        draw_text!(fb.card_title, lbl, p4.px + xf * p4.pw, y0, COL_MUTED)
    end
    draw_line!(p4.px, y0 + 20*s, p4.px + p4.pw, y0 + 20*s, COL_BORDER; lw=1.0 * s)
    row_h = (p4.ph - 28*s) / length(st.cards)
    card_cols = (COL_CYAN, COL_SKY, COL_EMERALD, COL_CORAL)
    for (i, c) in enumerate(st.cards)
        rev = smoothstep(clamp((u - 0.12*(i-1)) / 0.25, 0.0, 1.0))
        ry = y0 + 24*s + (i - 1) * row_h
        col = with_alpha(card_cols[i], rev)
        if i == 4 && rev > 0.3
            draw_rect!(p4.px - 4*s, ry + 2*s, p4.pw + 8*s, row_h - 4*s, with_alpha(COL_CORAL, 0.12 * rev))
        end
        draw_text!(fb.mono_sm, c.name, p4.px, ry + row_h*0.42, col; valign=:middle)
        draw_text!(fb.mono_sm, @sprintf("%.3f%%", 100 * c.err), p4.px + 0.28*p4.pw, ry + row_h*0.42, with_alpha(COL_TEXT, rev); valign=:middle)
        draw_text!(fb.mono_sm, @sprintf("%.1f Λ", c.hor), p4.px + 0.46*p4.pw, ry + row_h*0.42, with_alpha(COL_GOLD, rev); valign=:middle)
        # Visual survival bar
        bx = p4.px + 0.62*p4.pw; bw = 0.15*p4.pw * clamp(c.att / 4000.0, 0.02, 1.0) * rev
        draw_rect!(bx, ry + row_h*0.26, 0.15*p4.pw, row_h*0.32, with_alpha(COL_BORDER, 0.5*rev))
        draw_rect!(bx, ry + row_h*0.26, bw, row_h*0.32, col)
        draw_text!(fb.small, @sprintf("%d", round(Int, c.att)), bx + 0.15*p4.pw - 4*s, ry + row_h*0.42,
                   with_alpha(COL_WHITE, rev); align=:right, valign=:middle)
        draw_text!(fb.mono_sm, @sprintf("%+.3f / %+.2f", c.l1, c.l10), p4.px + 0.80*p4.pw, ry + row_h*0.42, col; valign=:middle)
    end
    draw_text!(fb.small, "Training only on the attractor gives 0.1% 1-step error yet exits in 170 steps with 10 positive λᵢ!",
               p4.px, p4.py + p4.ph - 12*s, COL_CORAL)

    # Bottom-Right: Distilled PDE law + Narrative Epilogue
    p5 = make_panel(28f0 * s + bw_l + gap, by, bw_r, h_bot, s; pad_l=16, pad_r=16, pad_t=34, pad_b=14)
    draw_panel!(p5, fb, "Distilled Law & The Full Arc", s; subtitle="distill(t, x, U)", accent=COL_EMERALD)
    draw_text!(fb.mono_sm, "uₜ = −1.000 uₓₓ − 1.000 uₓₓₓₓ", p5.px, p5.py + 10*s, COL_EMERALD)
    draw_text!(fb.mono_sm, "     − 0.500 (u²)ₓ   (exact KS!)", p5.px, p5.py + 28*s, COL_EMERALD)
    draw_line!(p5.px, p5.py + 52*s, p5.px + p5.pw, p5.py + 52*s, COL_BORDER; lw=1.0 * s)
    arc = [("1. Difference Eq.", "xₙ₊₁ = f(xₙ)  → cobwebs & δ", COL_CYAN),
           ("2. ODE Flows",      "u′ = f(u)     → attractors & chaos", COL_VIOLET),
           ("3. SDEs",           "dX = b dt+σdW → committor & EP", COL_AMBER),
           ("4. PDEs",           "∂ₜu = Lu+N(u) → spots, kinks, Wigner", COL_PINK),
           ("5. Neural Audits",  "rollout + λᵢ  → trust physics, not loss", COL_EMERALD)]
    for (i, (k, v, c)) in enumerate(arc)
        ry = p5.py + 64*s + (i - 1) * 26*s
        draw_text!(fb.small, k, p5.px, ry, c)
        draw_text!(fb.mono_sm, v, p5.px + 124*s, ry, COL_MUTED)
    end
end

run_chapter(12, setup_ch12, render_ch12)
