# Fields and noise

Case studies for partial and stochastic differential equations. The equations and solvers
live here. The analysis comes from the package, so the same functions work on your own data.

```sh
julia --project=scripts/fields -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts/fields -t4 scripts/fields/patterns.jl
```

Each script prints its checks, stops if one fails and replaces its figures in
[results/fields](../../results/fields/). Expect one to two minutes per script.

| Script | Equations | Compared with |
|---|---|---|
| [exact.jl](exact.jl) | Heat, Burgers, Black–Scholes call, American put | Heat kernel, Cole–Hopf and closed-form prices. The put is numerical and checked against an exact integral identity. |
| [patterns.jl](patterns.jl) | Gray–Scott, Schnakenberg, Allen–Cahn, Cahn–Hilliard, Fisher–KPP | Linear growth rates, an exact flat wall and the published front speed. Gray–Scott has no closed form. |
| [snaking.jl](snaking.jl) | Swift–Hohenberg branches with [BifurcationKit](https://github.com/bifurcationkit/BifurcationKit.jl) | Published edges of the snaking region |
| [waves.jl](waves.jl) | Sine-Gordon, Klein–Gordon, cubic Schrödinger, complex oscillator | Exact kinks, breathers, solitons, frequencies and eigenvalues |
| [chaos.jl](chaos.jl) | Kuramoto–Sivashinsky, 2D Navier–Stokes, a meandering jet | Published Lyapunov exponents. Turbulence is numerical and compared on finer grids. |
| [noise.jl](noise.jl) | Müller–Brown, Maier–Stein, a toggle switch, a genetic model, two queues | Gibbs and queue densities. Passage times approach the Eyring–Kramers limit. |
| [data.jl](data.jl) | Four solutions computed by other authors | Their stated coefficients |
| [surrogate.jl](surrogate.jl) | Fourier neural operators for Kuramoto–Sivashinsky | The solver, and published Lyapunov exponents |
| [compare.jl](compare.jl) | CPU and GPU runs of the same model code | Each other. Needs CUDA. |

## Queue them on Slurm

[queue.sh](queue.sh) submits every study, or the ones you name, as a Slurm job with two or
four cores, so they wait for each other instead of competing. `compare` goes last and holds the
GPU and every core while it times them. Logs go to `logs/fields`, which git ignores.
[install.sh](../slurm/install.sh) sets up Slurm on a single machine, with its GPUs. Each study
peaks at 2–3 GB of memory.

```sh
sudo bash scripts/slurm/install.sh             # once
scripts/fields/queue.sh chaos surrogate compare
squeue --me
```

## Solve your own equation

[models.jl](models.jl) holds the shared equations. A model returns the linear and nonlinear
parts of a periodic equation in Fourier space.

```julia
include("scripts/fields/models.jl")
L,n = 22.,64
x = axis(n,L)
t,U = evolve(kuramoto_sivashinsky(),cos.(2π.*x./L).+.1sin.(4π.*x./L),L;T=200.,dt=.05,frames=400)
spacetime_plot(t,x,U;title="Kuramoto–Sivashinsky")
```

For reactions, write the local rates once. They give the nullclines, the Jacobian and the
equation itself, as in `reaction_diffusion(gray_scott,2e-5,1e-5)`. Pass `device=GPU()` to run
the same model on CUDA. [FourierFlows](https://github.com/FourierFlows/FourierFlows.jl)
advances the linear part exactly and the rest explicitly, so halve dt to check a result.

## Test a neural model

Wrap a trained network as a function `step(u)` that returns the next state, then use the
tools that analyze the solver.

```julia
forecast = rollout(step,u0,200;dt=h)                       # iterate the network
field_score(forecast.t,forecast.U,truth)                   # error, horizon, spectrum
tangent_spectrum(step,u0;k=10,blocks=1000,interval=h)      # Lyapunov exponents
distill(forecast.t,x,forecast.U)                           # the equation it learned
```

A network that computes in Float32 needs `delta=5e-3` in `tangent_spectrum`. For a neural ODE
`u′ = f(u,t)`, `simulate` and `lyapunov_spectrum` already accept f.

The [scorecard](../../results/fields/surrogate.csv) compares six networks with one-step
errors between 0.07% and 0.1%. Three also saw states pushed off the attractor during training.
They stayed near it for 4,000 steps, and their leading Lyapunov exponent matches the solver's
within sampling error. The three trained only on the attractor left it within 170 steps, and
all ten of their measured exponents are positive. **One-step error did not reveal the
difference.** None of the networks is a practical gain here. The solver taking one large step
forecasts about as far at about 1% of the cost.

## Data

`julia --project=scripts/fields scripts/fields/data.jl` downloads 3.7 MB of reference solutions from
[PDE-FIND](https://github.com/snagcliffs/PDE-FIND) and [PINNs](https://github.com/maziarraissi/PINNs)
and checks each file's SHA-256. Downloads and trained weights stay in `data/`, which git
ignores. PDE-FIND states no licence, so do not redistribute its files. Delete
`data/surrogate` to train the networks again, which takes about four minutes.

## Read results with care

- **An exact solution is a stronger check than a finer grid.** The table separates them.
- **Chaotic states drift apart.** Compare exponents and spectra after a few Lyapunov times.
- **The landscapes are for finite noise.** They approach the quasipotential only as noise vanishes.
- **[Backend timings](../../results/fields/backends.csv) come from a machine running other jobs.**
  The i7-9700K was faster on small grids and the RTX 4090 on large ones. Repeat them on yours.
