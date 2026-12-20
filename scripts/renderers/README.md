# Compare GR, Plotly and OpenGL

Run from the repository root. This optional environment references VisDyn
by relative path. Each script reads the shared example definitions in
[scenes.jl](scenes.jl). Edit the levels or component colors there to change
all three renderers.

```sh
julia --project=scripts/renderers -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts/renderers scripts/renderers/gr.jl
julia --project=scripts/renderers scripts/renderers/plotly.jl
julia --project=scripts/renderers scripts/renderers/opengl.jl
```

| Backend | Outputs | Use |
|---|---|---|
| GR | [2D](../../results/renderers/gr_2d.png) · [3D](../../results/renderers/gr_3d.png) | Labeled static plots for reports |
| Plotly | [Offline HTML](../../results/renderers/nullclines.html) | Rotate, zoom, toggle layers and adjust opacity |
| OpenGL | [2D](../../results/renderers/opengl_2d.png) · [3D](../../results/renderers/opengl_3d.png) | Headless GPU rasterization of the geometry and orbit |

The Plotly exporter downloads the pinned JavaScript bundle on first use,
checks the SHA-256 digest and caches it in the Julia depot. The exported page
embeds the bundle and data. It can be shared without a Julia installation or
external assets. The first two coordinates in the planar example represent
voltage and recovery. Teal, lavender and orange identify the x, y and z
derivatives. Magma runs from early purple to late yellow along the orbit.

The OpenGL example uses Linux EGL device enumeration, a surfaceless context
and a desktop compatibility profile. It defaults to the first device. Set
`VISDYN_EGL_DEVICE` to another one-based index if needed. Check the renderer
printed by the script. A software renderer such as llvmpipe uses the CPU.
The measured renderer was NVIDIA GeForce RTX 4090, OpenGL 4.6, driver
620.73.04. Julia solves the ODE and extracts geometry on the CPU. OpenGL
draws the layers in component order with alpha blending, followed by the
orbit. The image is a transparent overlay without hidden-line removal.
Overlapping translucent faces can appear different across backends.

## Memory checks

```sh
python3 scripts/renderers/measure.py
# Optional browser check, with Python Playwright and Chromium installed
python3 scripts/renderers/check_html.py
```

The Linux benchmark runs both scenes in each fresh Julia process. It saves
the base outputs and uses a temporary directory for the finer grid. Set
`VISDYN_REFINEMENT=2` on a Julia command above to keep a refined export.
The base grids are 201 × 121 and 41 × 57 × 51. Refinement doubles the
intervals per axis, giving 401 × 241 and 81 × 113 × 101 samples.
Trajectory lengths are unchanged.

[Measured results](../../results/renderers/memory.csv) include startup, compilation
with cached packages, geometry, and export. Peak RSS covers the Julia process.
The time column includes polling and is unsuitable as a GPU speed comparison.
GPU memory is a sampled per-process reading from nvidia-smi about every 0.2 s
and can miss short spikes. Blank values indicate no GPU measurement.
On the test machine, both OpenGL runs sampled 12 MiB of GPU memory. Peak
host RSS ranged from 773 to 991 MiB across the six runs. Higher resolutions,
additional levels and many open browser tabs can increase memory use.

The browser check uses headless Chromium with SwiftShader enabled and
network access disabled. It checks trace counts, the WebGL canvas, triangle
indices and both opacity controls. The base page reported about 53.5 MB of
JavaScript heap after interaction. That reading excludes browser overhead
and graphics buffers. The browser is separate from the Julia export benchmark.
