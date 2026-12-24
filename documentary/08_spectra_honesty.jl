# Chapter 08 — Act VII: Seeing Through Signals (FFT/Welch/Spectrogram, Aliasing, CPU Parallel Speedups)
include("gl_engine.jl")
include("gl_text.jl")
include("footnotes.jl")
include("common.jl")
using VisDyn

function setup_ch08(cfg::GLConfig)
    # 1. Two-channel signal: ch1 = 10 + 21 Hz tones, ch2 = 6 -> 30 Hz linear chirp
    fs = 128.0; T = 8.0
    N = Int(fs * T)
    t = (0:N-1) ./ fs
    x1 = 0.8 .* sin.(2π .* 10.0 .* t) .+ 0.55 .* sin.(2π .* 21.0 .* t)
    f0, f1 = 6.0, 30.0
    phase = 2π .* (f0 .* t .+ 0.5 * (f1 - f0) / T .* t.^2)
    x2 = sin.(phase)
    X = vcat(x1', x2')
    spec = signal_spectrum(t, X; segment=128)

    # 2. Aliasing demonstration: true 21 Hz sampled at 32 Hz -> aliases to 11 Hz!
    tfine = range(0.0, 0.5; length=400)
    y_true = sin.(2π .* 21.0 .* tfine)
    y_alias = -sin.(2π .* 11.0 .* tfine)
    ts32 = range(0.0, 0.5; step=1/32); y32 = sin.(2π .* 21.0 .* ts32)
    ts64 = range(0.0, 0.5; step=1/64); y64 = sin.(2π .* 21.0 .* ts64)

    # 3. CPU parallel speedups from results/parallel.csv (8 Julia threads)
    _, pc = read_csv_cols(joinpath(RESULTS_DIR, "parallel.csv"))
    cases = pc["case"]; jth = parse_f64_col(pc["julia_threads"]); sp = parse_f64_col(pc["speedup"])
    ns_states = parse_f64_col(pc["states"])
    labels_p = String[]; vals_p = Float64[]
    for (c, jt, st_n, v) in zip(cases, jth, ns_states, sp)
        if jt == 8
            if c == "neuron_ensemble"
                push!(labels_p, "Ensemble (8×1024)"); push!(vals_p, v)
            elseif c == "hopfield_nested"
                push!(labels_p, "Hopfield nested"); push!(vals_p, v)
            elseif c == "hopfield_ensemble"
                push!(labels_p, "Hopfield ensemble"); push!(vals_p, v)
            elseif c == "lorenz_sweep" && st_n == 3 && v > 3.0
                push!(labels_p, "Lorenz 49-sweep"); push!(vals_p, v)
            elseif c == "neuron_rhs" && st_n == 16384
                push!(labels_p, "RHS 16,384 states"); push!(vals_p, v)
            elseif c == "neuron_rhs" && st_n == 64
                push!(labels_p, "RHS 64 states"); push!(vals_p, v)
            end
        end
    end

    (; t, x1, x2, spec, tfine=collect(tfine), y_true, y_alias, ts32=collect(ts32), y32, ts64=collect(ts64), y64, labels_p, vals_p)
end

function render_ch08(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, st, u::Float64, t::Float64)
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)
    draw_chrome!(cfg, fb, meta, u; live_tag="f_true = 21 Hz  |  fₛ = 32 Hz → f_alias = 11 Hz")

    top = 86f0 * s; bot = H - 72f0 * s; ch = bot - top; gap = 16f0 * s
    h_top = ch * 0.50; h_bot = ch - h_top - gap
    wl = (W - 56f0 * s - gap) * 0.52; wr = W - 56f0 * s - gap - wl

    # Top-Left: Time waveform (0..1 s) + FFT Amplitude (10 & 21 Hz peaks!)
    p1 = make_panel(28f0 * s, top, wl, h_top, s; pad_l=44, pad_r=18, pad_t=36, pad_b=30)
    draw_panel!(p1, fb, "Fourier Amplitude Spectrum (10 + 21 Hz & Chirp)", s; subtitle="one-sided FFT", accent=COL_CYAN)
    fmax = 40.0
    fmask = findall(<=(fmax), st.spec.freq)
    a1 = st.spec.amplitude[1, fmask]; a2 = st.spec.amplitude[2, fmask]; fr = st.spec.freq[fmask]
    axf = Plot2D(p1, 0.0, fmax, 0.0, max(maximum(a1), maximum(a2)) * 1.15)
    draw_axes_2d!(axf, fb, s; nx=4, ny=3, xlabel="Frequency (Hz)", ylabel="amplitude")
    # Reveal left-to-right across frequency
    mf = clamp(round(Int, 2 + smoothstep(u) * (length(fr) - 2)), 2, length(fr))
    draw_curve_2d!(axf, fr[1:mf], a1[1:mf], COL_CYAN; lw=2.2 * s)
    draw_curve_2d!(axf, fr[1:mf], a2[1:mf], with_alpha(COL_AMBER, 0.78); lw=1.6 * s)
    if fr[mf] >= 10.0
        draw_text!(fb.mono_sm, "10 Hz", map_x(axf, 10.0), p1.py + 8 * s, COL_CYAN; align=:center)
    end
    if fr[mf] >= 21.0
        draw_text!(fb.mono_sm, "21 Hz", map_x(axf, 21.0), p1.py + 22 * s, COL_CYAN; align=:center)
    end
    draw_text!(fb.small, "— Ch1 tones   — Ch2 chirp (6→30 Hz)", p1.px + p1.pw - 8*s, p1.py + 8*s, COL_MUTED; align=:right)

    # Top-Right: Animated Hann Spectrogram of 6 -> 30 Hz chirp
    p2 = make_panel(28f0 * s + wl + gap, top, wr, h_top, s; pad_l=44, pad_r=18, pad_t=36, pad_b=30)
    draw_panel!(p2, fb, "Time–Frequency Spectrogram (Chirp)", s; subtitle="6 → 30 Hz", accent=COL_AMBER)
    S = st.spec.spectrogram[2, :, :]  # (freq, time)
    wfmask = findall(<=(40.0), st.spec.window_freq)
    Ssub = 10 .* log10.(max.(S[wfmask, :], 1e-10))
    Smax = maximum(Ssub); Smin = Smax - 40.0
    nf, nt = size(Ssub)
    rgba = Array{UInt8,3}(undef, 4, nt, nf)
    field_to_rgba!(rgba, Ssub, Smin, Smax, magma; flip_y=true)
    tex = make_rgba_texture(rgba; linear=true)
    # Wipe reveal across time
    u_rev = clamp(smoothstep(u * 1.15), 0.05, 1.0)
    gl_draw_textured_quad(tex, p2.px, p2.py, Float32(p2.pw * u_rev), p2.ph; u1=Float32(u_rev))
    delete_texture!(tex)
    axsp = Plot2D(p2, 0.0, 8.0, 0.0, 40.0)
    draw_axes_2d!(axsp, fb, s; nx=4, ny=4, xlabel="time (s)", ylabel="Hz")
    draw_line!(p2.px + p2.pw * u_rev, p2.py, p2.px + p2.pw * u_rev, p2.py + p2.ph, COL_WHITE; lw=1.4 * s)

    # Bottom-Left: Aliasing Trap (21 Hz sampled at 32 Hz appears as 11 Hz!)
    by = top + h_top + gap
    p3 = make_panel(28f0 * s, by, wl, h_bot, s; pad_l=44, pad_r=18, pad_t=36, pad_b=30)
    draw_panel!(p3, fb, "Aliasing Trap: 21 Hz Sampled at 32 Hz", s; subtitle="RK4 Δt = 0.289 → 3.9e-4", accent=COL_CORAL)
    axa = Plot2D(p3, 0.0, 0.5, -1.25, 1.25)
    draw_axes_2d!(axa, fb, s; nx=5, ny=2, show_zero=true, xlabel="time (s)", ylabel="signal")
    draw_curve_2d!(axa, st.tfine, st.y_true, with_alpha(COL_CYAN, 0.85); lw=1.8 * s)
    if u > 0.35
        a_fade = smoothstep((u - 0.35) / 0.25)
        draw_curve_2d!(axa, st.tfine, st.y_alias, with_alpha(COL_CORAL, 0.92 * a_fade); lw=2.3 * s)
        draw_text!(fb.mono_sm, "alias: 11 Hz!", p3.px + p3.pw - 8 * s, p3.py + 8 * s, with_alpha(COL_CORAL, a_fade); align=:right)
    end
    ms32 = clamp(round(Int, 2 + smoothstep(u) * (length(st.ts32) - 2)), 2, length(st.ts32))
    for k in 1:ms32
        draw_dot_glow!(map_x(axa, st.ts32[k]), map_y(axa, st.y32[k]), 3.5 * s, COL_GOLD)
    end
    draw_text!(fb.small, "— true 21 Hz   ● 32 Hz samples", p3.px + 68 * s, p3.py + 4 * s, COL_MUTED)

    # Bottom-Right: CPU Parallel Speedups (results/parallel.csv, 8 threads)
    p4 = make_panel(28f0 * s + wl + gap, by, wr, h_bot, s; pad_l=146, pad_r=22, pad_t=36, pad_b=28)
    draw_panel!(p4, fb, "CPU Thread Speedups (8 Threads)", s; subtitle="results/parallel.csv", accent=COL_EMERALD)
    nb = length(st.vals_p)
    vmax = max(6.5, maximum(st.vals_p) * 1.12)
    axb = Plot2D(p4, 0.0, vmax, 0.0, Float64(nb))
    draw_dashed_line!(map_x(axb, 1.0), p4.py, map_x(axb, 1.0), p4.py + p4.ph, with_alpha(COL_GOLD, 0.7); lw=1.1 * s)
    draw_text!(fb.small, "1× serial", map_x(axb, 1.0), p4.py + p4.ph + 5 * s, COL_GOLD; align=:center)
    row_h = p4.ph / nb
    for i in 1:nb
        val = st.vals_p[i] * ease_out_cubic(min(1.0, u * 1.25))
        ry = p4.py + (i - 1) * row_h + row_h * 0.22
        bh = row_h * 0.56
        col = st.vals_p[i] >= 1.0 ? COL_EMERALD : COL_CORAL
        bw = (val / vmax) * p4.pw
        draw_rect!(p4.px, ry, bw, bh, with_alpha(col, 0.85))
        draw_text!(fb.small, st.labels_p[i], p4.px - 8 * s, ry + bh * 0.5, COL_TEXT; align=:right, valign=:middle)
        draw_text!(fb.mono_sm, @sprintf("%.2f×", val), p4.px + bw + 6 * s, ry + bh * 0.5, col; align=:left, valign=:middle)
    end
end

run_chapter(8, setup_ch08, render_ch08)
