"""
    fitzhugh_nagumo(u, t; I=.5, a=.7, b=.8, ε=.08)

The [FitzHugh–Nagumo model](https://en.wikipedia.org/wiki/FitzHugh%E2%80%93Nagumo_model)
couples voltage `v′ = v−v³/3−w+I` to recovery `w′ = ε(v+a−bw)`. Small ε slows recovery so a
spike can be followed by a quiet interval.
"""
function fitzhugh_nagumo(u,t; I=.5,a=.7,b=.8,ε=.08)
    v,w = u
    [v-v^3/3-w+I, ε*(v+a-b*w)]
end

# Smooth continuation of x/(1-exp(-x)) at the two channel thresholds.
activation_ratio(x) = abs(x)<1e-6 ? 1+x/2+x^2/12 : -x/expm1(-x)

"""
    hodgkin_huxley(u, t; I=10.)

[Membrane voltage](https://neuronaldynamics.epfl.ch/online/Ch2.S2.html) changes by the
applied current minus sodium, potassium and leak currents, with unit capacitance. Each gate
q follows `q′ = α(V)(1−q) − β(V)q`, balancing opening and closing at voltage-dependent
rates.

Hodgkin–Huxley squid axon with state [V, m, h, n], voltage in mV, time in ms and applied
current density I in μA/cm².
"""
function hodgkin_huxley(u,t; I=10.)
    V,m,h,n = u
    sodium = 120*m^3*h*(V-50)
    potassium = 36*n^4*(V+77)
    leak = .3*(V+54.387)
    dm = activation_ratio((V+40)/10)*(1-m)-4*exp(-(V+65)/18)*m
    dh = .07*exp(-(V+65)/20)*(1-h)-h/(1+exp(-(V+35)/10))
    dn = .1*activation_ratio((V+55)/10)*(1-n)-.125*exp(-(V+65)/80)*n
    [I-sodium-potassium-leak, dm, dh, dn]
end

"""
    wilson_cowan(u, t; drive=-2., bias=-5., τE=10., τI=15.)

This [Wilson–Cowan variant](https://en.wikipedia.org/wiki/Wilson%E2%80%93Cowan_model) moves
each population rate q toward a sigmoid target by `q′ = (S(input)−q)/τ` with time in ms.
Excitatory E and inhibitory H receive inputs `12E−8H+drive` and `12E−2H+bias`, with
`S(x) = 1/(1+exp(−x))`.
"""
function wilson_cowan(u,t; drive=-2.,bias=-5.,τE=10.,τI=15.)
    E,H = u
    sigmoid(x) = (1+tanh(x/2))/2
    [(sigmoid(12*E-8H+drive)-E)/τE, (sigmoid(12*E-2H+bias)-H)/τI]
end

# P, Q, R, S and T centers (radians), signed heights and angular widths.
const ECG_WAVES = ((-1.1,.15,.20),(-.22,-.2,.075),(0.,1.,.075),
                   (.22,-.32,.09),(1.55,.35,.36))

"""
    ecg_oscillator(u, t; bpm=72., relaxation=5.)

Inspired by [ECGSYN](https://physionet.org/content/ecgsyn/1.0.0/), the phase rotates at
`ω = 2π bpm/60` from a nonzero (x,y) start. Summing five pulses gives a target T(θ), and
`z′ = ω T′(θ) + relaxation*(T(θ)−z)` tracks that waveform.

Synthetic ECG oscillator [x,y,z] with a stable unit circle and a periodic five-wave voltage
target. Time in seconds, z in arbitrary units.
"""
function ecg_oscillator(u,t; bpm=72.,relaxation=5.)
    x,y,z = u
    ω = 2π*bpm/60
    radial = 1-hypot(x,y)
    θ = atan(y,x)
    target = slope = zero(θ)
    for (center,height,width) in ECG_WAVES
        s,c = sincos(θ-center)
        wave = height*exp((c-1)/width^2)
        target += wave
        slope -= wave*s/width^2
    end
    [radial*x-ω*y,radial*y+ω*x,ω*slope+relaxation*(target-z)]
end

"""
    rhythmic_joint(u, t; frequency=1., scale=.35, gain=2., stiffness=12.)

With `θ′ = v`, the [van der Pol](https://en.wikipedia.org/wiki/Van_der_Pol_oscillator) term
`gain*(1−(θ/scale)²)*v` adds energy at small angles and removes it at larger angles for
positive gain. The restoring acceleration is `−(2π frequency)²θ − stiffness*θ³`.

Self-excited joint oscillator [angle, angular velocity] with amplitude-dependent damping and
cubic stiffness. Angle in radians, time in seconds.
"""
function rhythmic_joint(u,t; frequency=1.,scale=.35,gain=2.,stiffness=12.)
    θ,v = u
    [v, gain*(1-(θ/scale)^2)*v-(2π*frequency)^2*θ-stiffness*θ^3]
end

"""
    bistable_motion(u, t; damping=.2, force=.3, ω=1.2)

The driven
[Duffing oscillator](https://mathworld.wolfram.com/DuffingDifferentialEquation.html) has
`x′ = v` and `v′ = x−x³−damping*v+force*cos(ωt)`. Without forcing, positive damping attracts
nearby states toward either x = −1 or x = 1.
"""
function bistable_motion(u,t; damping=.2,force=.3,ω=1.2)
    x,v = u
    [v, x-x^3-damping*v+force*cos(ω*t)]
end
