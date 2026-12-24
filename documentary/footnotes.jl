# Structured documentary chapter catalog & scholarly footnotes.
# Displayed directly inside every rendered OpenGL frame and exported to document_results/footnotes.md.

struct ChapterMeta
    id::Int
    slug::String
    act::String
    title::String
    equation::String
    duration::Float64
    footnote::String
    visdyn_apis::String
    references::String
end

const CHAPTERS = ChapterMeta[
    ChapterMeta(
        1, "01_prologue_winding", "PROLOGUE",
        "Arrows on a Circle: Geometry Before Solutions",
        "I = (1/2π) ∫ d arg f(x, y)    |    dx/dt = x − x³    |    Hopf & Lorenz flows",
        16.0,
        "¹ Poincaré–Hopf index theorem: for a continuous planar vector field with no zeros on a closed curve, a nonzero winding number guarantees at least one equilibrium inside (index 0 can hide cancelling indices). Right: phase line x′ = x − x³, Hopf 5×5 starts (16 boundary, 9 interior), and 9 coplanar Lorenz starts (z = 20).",
        "circle_scan, winding_number, vector_field_plot, phase_portrait, state_grid, ensemble, trajectory_plot",
        "README §Opening, §Vector fields and phase portraits · docs/guide.md#trace-a-field-around-a-circle"
    ),
    ChapterMeta(
        2, "02_discrete_maps", "ACT I · DISCRETE TIME",
        "Difference Equations, Cobwebs & Period Doubling",
        "xₙ₊₁ = r xₙ (1 − xₙ)    |    δ = lim (rₙ₋₁ − rₙ₋₂)/(rₙ − rₙ₋₁) ≈ 4.66920",
        18.0,
        "² Discrete time steps jump from state to state. A scalar cobweb alternates vertical evaluation and diagonal reflection toward fixed point 1 − 1/r. For coupled 2D maps, orange (x) and pink (y) orthogonal 5-segment paths evaluate both functions at the old state simultaneously. Superstable roots fᵖ(1/2) = 1/2 yield Feigenbaum’s δ.",
        "cobweb, logistic_map, bifurcation_scan, bifurcation_plot, feigenbaum_sequence",
        "README §Gallery (Cobweb plots, Period doubling), §Bifurcations · results/bifurcations/feigenbaum.csv"
    ),
    ChapterMeta(
        3, "03_continuous_flows", "ACT II · CONTINUOUS TIME",
        "Living Oscillators, Bioelectric Signals & Ring Attractors",
        "du/dt = f(u, t)    |    Time Series ↔ Phase Portrait ↔ Population Ring",
        22.0,
        "³ All six gallery oscillators paired with synchronized time-domain and phase-space cursors (white dots): rhythmic joint, driven Duffing double well, FitzHugh–Nagumo, Hodgkin–Huxley (V vs n), Wilson–Cowan, and ECGSYN-inspired PQRST oscillator — plus synthetic Pressure/ECG/EEG waves and a 64-neuron Hopfield ring attractor.",
        "simulate, rhythmic_joint, bistable_motion, fitzhugh_nagumo, hodgkin_huxley, wilson_cowan, ecg_oscillator, hopfield_ring",
        "README §Gallery (rows 1–4) · docs/guide.md#bioelectric-signals-and-biomechanics"
    ),
    ChapterMeta(
        4, "04_geometry_stability", "ACT III · HIDDEN GEOMETRY",
        "Nullcline Surfaces & Lyapunov Trapping Regions",
        "fᵢ(u) = 0    |    V̇ = ∇V · f ≤ 0    |    Sublevel set {u : V(u) ≤ c}",
        18.0,
        "⁴ Nullclines partition state space where each coordinate’s velocity reverses sign; in 3D, marching cubes extracts transparent zero-derivative surfaces of Lorenz (dx/dt, dy/dt, dz/dt = 0) intersecting at equilibria. If V̇ = ∇V·f ≤ 0 on a neighborhood, compact sublevel sets trap trajectories (LaSalle gives convergence for γ > 0).",
        "isocontours, nullcline_mesh, nullcline_band, lyapunov_trace, lyapunov_levels, stability_plot, write_obj",
        "README §Gallery (Derivative zero surfaces, Transparent nullclines, Lyapunov stability) · Tedrake (2023)"
    ),
    ChapterMeta(
        5, "05_bifurcations_zoo", "ACT IV · TIPPING POINTS",
        "Bifurcations & Four Families of Chaotic Attractors",
        "ρ̇ = ρ(μ − ρ²)  |  Lorenz (ρ) · Hindmarsh–Rose (I) · Rössler (c) · Chua (α)",
        22.0,
        "⁵ Varying a single control parameter transforms stability. Top: supercritical Hopf normal form creates a stable limit cycle of radius √μ for μ > 0. Bottom: simultaneous live sweeps of Lorenz (ρ: 12→36), Hindmarsh–Rose (I: 1.25→3.5), Rössler (c: 2.5→6.5), and Chua’s double-scroll circuit (α: 9→15.6). Magma runs early→late.",
        "hopf, hopf_plot, animate_sweep, lorenz, hindmarsh_rose, rossler, chua",
        "README §Gallery (Lorenz, Hindmarsh–Rose, Rössler, Chua, Hopf) · docs/guide.md#bifurcations"
    ),
    ChapterMeta(
        6, "06_chaos_dimensions", "ACT V · ANATOMY OF CHAOS",
        "Poincaré Sections, Lyapunov Stretching & Fractal Dimension",
        "n · u = c    |    d(t) ~ d₀ e^(λ₁ t)    |    D_KY = j + (Σᵢ₌₁ʲ λᵢ)/|λⱼ₊₁|",
        20.0,
        "⁶ Slicing the Lorenz flow at z = 27 turns loops into a 1D return map. An infinitesimal ball stretches into an ellipsoid along unstable directions while folding back: λ₁ ≈ +0.91, λ₂ = 0, λ₃ ≈ −14.57 (QR + ForwardDiff). Kaplan–Yorke D_KY ≈ 2.06 approximates the attractor’s information dimension; local slopes vary across the attractor.",
        "poincare_map, section_plot, divergence_trace, lyapunov_spectrum, spectrum_trace, dimension_history, local_dimensions, kaplan_yorke",
        "README §Gallery (Poincaré section, Lyapunov exponents, Dimension convergence, Local dimensions) · ChaosTools.jl"
    ),
    ChapterMeta(
        7, "07_escape_survivors", "ACT VI · BOUNDARIES OF FATE",
        "Escape Times, Fractal Boundaries & Finite-Time Survivors",
        "τ(x₀) = inf { k ≥ 0 : ‖xₖ‖ > R }    |    dX = b(X)dt + σ dW",
        16.0,
        "⁷ Left: Mandelbrot parameter escape grid (zₖ₊₁ = zₖ² + c, radius 2, 160 steps) with nested exit boundaries extracted at k = 12, 40, 160 without rerunning the map. Center: 3D survivor boundary for the rotating flow dq/dt = 2q(q−1), shrinking as horizon t grows. Right: 32-neuron recurrent SDE survival curves across noise paths.",
        "escape_times, escape_grid, escape_boundary, mesh_plot",
        "README §Gallery (Mandelbrot escape times, Finite-time survivor sets) · scripts/escape/README.md"
    ),
    ChapterMeta(
        8, "08_spectra_honesty", "ACT VII · SIGNALS & NUMERICS",
        "Fourier Spectra, Aliasing Traps & Parallel Speedups",
        "S(f) = |FFT{x}(f)|² / (N fₛ)    |    f_alias = |f − k fₛ|  (Nyquist: f < fₛ/2)",
        16.0,
        "⁸ Top: two-channel FFT amplitude, Welch PSD, energy density, and Hann spectrogram (10+21 Hz tones & 6–30 Hz chirp). Bottom-left: solver error shrinks with RK4 step size, but a 21 Hz sine sampled at 32 Hz aliases irrecoverably to 11 Hz (fixed at 64 Hz). Bottom-right: measured CPU speedups from results/parallel.csv (8-core i7-9700K).",
        "signal_spectrum, field_spectrum, spectrum_plot, spectrogram_plot, ensemble",
        "README §Gallery (Fourier spectra, Integration error & aliasing, CPU speedups) · results/parallel.csv"
    ),
    ChapterMeta(
        9, "09_ergodicity", "ACT VIII · FORGETTING THE PAST",
        "Regional Ergodicity & Whole-Trajectory Permutation Tests",
        "MMD²(P, Q) = E[k(X,X′)] − 2E[k(X,Y)] + E[k(Y,Y′)]",
        16.0,
        "⁹ Do orbits from different neighborhoods forget where they started? Lorenz trajectories launched in opposite lobes (z > 20) converge to matching occupation densities (both ~60% visitation; Holm p = 1.0). Weakly driven double-well orbits stay trapped in separate wells (MMD & KS Holm p = 0.015). Finite tests never prove ergodicity.",
        "occupation_test, occupation_history, ensemble",
        "README §Gallery (Regional occupation densities, Distribution distances) · results/ergodicity/*.csv · Gretton et al. (2012)"
    ),
    ChapterMeta(
        10, "10_sde_landscapes", "ACT IX · ADDING NOISE",
        "SDEs, Committors & Nonreversible Probability Currents",
        "dX = b(X) dt + σ(X) dW    |    Lq = 0,  q|A=0, q|B=1    |    J_R = p q(1−q)·…",
        18.0,
        "¹⁰ When random noise shakes a flow, points blur into a probability cloud governed by the Fokker–Planck generator L*. Left: double-well trajectory cloud morphing into stationary density p(x). Center: nonreversible Maier–Stein drift breaks detailed balance (entropy production > 0), bending reactive current J_R away from −∇U. Right: multiplicative noise splits one peak into two.",
        "diffusion_generator, stationary_density, committor, reactive_current, entropy_production, mean_passage, landscape_plot",
        "README §Gallery (Transitions without detailed balance, Noise splits one peak into two) · scripts/fields/noise.jl"
    ),
    ChapterMeta(
        11, "11_pde_patterns_waves", "ACT X · INFINITE DIMENSIONS",
        "PDEs: Heat, Turing Patterns, Soliton Wigner & Kinks",
        "∂ₜu = D∇²u + R(u)    |    iψₜ = −½ψₓₓ + κ|ψ|²ψ    |    φₜₜ − φₓₓ + sin φ = 0",
        22.0,
        "¹¹ Every point in space is a coordinate. Top-left: heat diffusion = Black–Scholes call price smoothing. Top-center: Turing dispersion dome (λ(k) > 0) triggers Gray–Scott dividing spots. Top-right: Swift–Hohenberg localized snaking branch. Bottom-left: Wigner quasiprobability of two colliding NLS solitons (negative fringes reveal interference). Bottom-right: Sine–Gordon kinks & energy trace.",
        "field_trace, dispersion, wigner, husimi, madelung, spacetime_plot, branch_plot",
        "README §Gallery (Gray–Scott, Turing, Snaking, Wigner, Sine–Gordon, Call option) · scripts/fields/{exact,patterns,snaking,waves}.jl"
    ),
    ChapterMeta(
        12, "12_turbulence_ai", "ACT XI · TURBULENCE & NEURAL AI",
        "Spacetime Chaos, Vortex Mergers & Neural Operator Audits",
        "uₜ + u uₓ + uₓₓ + uₓₓₓₓ = 0    |    ωₜ + v·∇ω = ν∇²ω    |    rollout(step, u₀)",
        20.0,
        "¹² Top: Kuramoto–Sivashinsky flame front & 2D Navier–Stokes vortex mergers with energy shell spectrum. Bottom-left: published FNO scorecard (results/fields/surrogate.csv) — one-step error (~0.08%) hides instability: networks trained only on the attractor leave it in 80–170 steps with 10 positive Lyapunov exponents, while kicked training holds 4,000 steps and recovers the PDE law via distill.",
        "shell_spectrum, pod, dmd, spod, tangent_spectrum, covariant_vectors, rollout, field_score, distill",
        "README §Gallery (Vortex mergers, Turbulent decay, KS chaos, PDE Lyapunov, Neural operator) · results/fields/surrogate.csv"
    ),
]

function write_footnotes_markdown(out_dir::AbstractString)
    mkpath(out_dir)
    path = joinpath(out_dir, "footnotes.md")
    open(path, "w") do io
        println(io, "# VisDyn.jl Documentary — Complete Footnotes & References\n")
        total = sum(c.duration for c in CHAPTERS)
        println(io, "Total runtime: **$(round(total, digits=1)) s** across **$(length(CHAPTERS)) chapters**, covering every concept, model, and gallery example in `README.md`.\n")
        println(io, "| # | Chapter | Duration | Equation | VisDyn APIs |")
        println(io, "|---:|---|---:|---|---|")
        for c in CHAPTERS
            println(io, "| $(lpad(c.id, 2, '0')) | **$(c.title)** (`$(c.slug).mp4`) | $(Int(round(c.duration))) s | `$(c.equation)` | `$(c.visdyn_apis)` |")
        end
        println(io, "\n## Chapter Footnotes\n")
        for c in CHAPTERS
            println(io, "### $(lpad(c.id, 2, '0')). $(c.act) — $(c.title)\n")
            println(io, "> $(c.footnote)\n")
            println(io, "- **Key formula:** `$(c.equation)`")
            println(io, "- **VisDyn functions:** `$(c.visdyn_apis)`")
            println(io, "- **Sources:** $(c.references)\n")
        end
    end
    path
end
