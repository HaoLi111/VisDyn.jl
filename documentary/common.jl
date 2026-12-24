# Shared palette, colormaps, 2D/3D OpenGL primitives, HUD layout, CSV helpers & chapter runner.

using LinearAlgebra, Printf, Statistics, Colors

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const OUT_DIR   = mkpath(get(ENV, "DOC_OUT", joinpath(REPO_ROOT, "document_results")))
const RESULTS_DIR = joinpath(REPO_ROOT, "results")

# Obsidian Scientific Cinema Palette (RGBA Float32 tuples)
const RGBA = NTuple{4, Float32}

hex_rgba(hex::AbstractString, a::Real=1.0) = begin
    s = startswith(hex, "#") ? hex[2:end] : hex
    (Float32(parse(Int, s[1:2]; base=16) / 255),
     Float32(parse(Int, s[3:4]; base=16) / 255),
     Float32(parse(Int, s[5:6]; base=16) / 255),
     Float32(a))
end

with_alpha(c::RGBA, a::Real) = (c[1], c[2], c[3], Float32(a))

const COL_BG        = hex_rgba("#070B12")
const COL_PANEL     = hex_rgba("#0E1524", 0.92)
const COL_PANEL_ALT = hex_rgba("#111A2C", 0.92)
const COL_BORDER    = hex_rgba("#23304A", 0.95)
const COL_GRID      = hex_rgba("#253452", 0.45)
const COL_AXIS      = hex_rgba("#52668A", 0.90)
const COL_TEXT      = hex_rgba("#F1F5F9")
const COL_MUTED     = hex_rgba("#94A3B8")
const COL_DIM       = hex_rgba("#64748B")
const COL_CYAN      = hex_rgba("#4CE0D2")
const COL_TEAL      = hex_rgba("#2DD4BF")
const COL_VIOLET    = hex_rgba("#A78BFA")
const COL_AMBER     = hex_rgba("#FF9E64")
const COL_CORAL     = hex_rgba("#FB7185")
const COL_PINK      = hex_rgba("#F472B6")
const COL_EMERALD   = hex_rgba("#34D399")
const COL_SKY       = hex_rgba("#38BDF8")
const COL_GOLD      = hex_rgba("#FBBF24")
const COL_WHITE     = (1f0, 1f0, 1f0, 1f0)

# Scientific Colormaps (matching VisDyn's magma early→late convention)
function _ramp(stops::Vector{NTuple{3,Float32}}, t::Real)
    u = clamp(Float32(t), 0f0, 1f0) * (length(stops) - 1)
    i = min(length(stops) - 1, Int(floor(u)) + 1)
    f = u - (i - 1)
    a, b = stops[i], stops[i + 1]
    (a[1] + f * (b[1] - a[1]), a[2] + f * (b[2] - a[2]), a[3] + f * (b[3] - a[3]), 1f0)
end

const MAGMA_STOPS = NTuple{3,Float32}[
    (0.06f0, 0.03f0, 0.17f0),
    (0.32f0, 0.07f0, 0.49f0),
    (0.60f0, 0.18f0, 0.50f0),
    (0.87f0, 0.29f0, 0.41f0),
    (0.99f0, 0.62f0, 0.43f0),
    (0.99f0, 0.99f0, 0.75f0),
]

const VIRIDIS_STOPS = NTuple{3,Float32}[
    (0.267f0, 0.005f0, 0.329f0),
    (0.230f0, 0.322f0, 0.546f0),
    (0.128f0, 0.567f0, 0.551f0),
    (0.369f0, 0.789f0, 0.383f0),
    (0.993f0, 0.906f0, 0.144f0),
]

const INFERNO_STOPS = NTuple{3,Float32}[
    (0.02f0, 0.01f0, 0.08f0),
    (0.26f0, 0.04f0, 0.41f0),
    (0.58f0, 0.15f0, 0.40f0),
    (0.87f0, 0.32f0, 0.23f0),
    (0.99f0, 0.65f0, 0.04f0),
    (0.99f0, 1.00f0, 0.64f0),
]

const DIVERGING_STOPS = NTuple{3,Float32}[
    (0.18f0, 0.52f0, 0.96f0),
    (0.12f0, 0.27f0, 0.50f0),
    (0.06f0, 0.09f0, 0.16f0),
    (0.62f0, 0.20f0, 0.27f0),
    (0.99f0, 0.52f0, 0.29f0),
]

const TURB_STOPS = NTuple{3,Float32}[
    (0.04f0, 0.42f0, 0.72f0),
    (0.15f0, 0.72f0, 0.85f0),
    (0.06f0, 0.09f0, 0.16f0),
    (0.95f0, 0.45f0, 0.30f0),
    (0.99f0, 0.88f0, 0.32f0),
]

magma(t::Real, a::Real=1.0)     = with_alpha(_ramp(MAGMA_STOPS, t), a)
viridis(t::Real, a::Real=1.0)   = with_alpha(_ramp(VIRIDIS_STOPS, t), a)
inferno(t::Real, a::Real=1.0)   = with_alpha(_ramp(INFERNO_STOPS, t), a)
diverging(t::Real, a::Real=1.0) = with_alpha(_ramp(DIVERGING_STOPS, t), a)
turb_cmap(t::Real, a::Real=1.0) = with_alpha(_ramp(TURB_STOPS, t), a)

# Easing functions
smoothstep(t::Real) = (u = clamp(Float64(t), 0.0, 1.0); u * u * (3.0 - 2.0 * u))
ease_out_cubic(t::Real) = (u = 1.0 - clamp(Float64(t), 0.0, 1.0); 1.0 - u^3)
lerp(a::Real, b::Real, t::Real) = a + (b - a) * t

# 2D Primitives in pixel coordinates
function solid_cols(c::RGBA, n::Int)
    cols = Matrix{Float32}(undef, 4, n)
    @inbounds for j in 1:n
        cols[1, j] = c[1]; cols[2, j] = c[2]; cols[3, j] = c[3]; cols[4, j] = c[4]
    end
    cols
end

function draw_rect!(x::Real, y::Real, w::Real, h::Real, c::RGBA)
    xf, yf, wf, hf = Float32(x), Float32(y), Float32(w), Float32(h)
    pts = Float32[xf xf+wf xf+wf xf; yf yf yf+hf yf+hf]
    gl_draw_array(pts, solid_cols(c, 4), GL_QUADS)
end

function draw_rect_gradient_v!(x::Real, y::Real, w::Real, h::Real, c_top::RGBA, c_bot::RGBA)
    xf, yf, wf, hf = Float32(x), Float32(y), Float32(w), Float32(h)
    pts = Float32[xf xf+wf xf+wf xf; yf yf yf+hf yf+hf]
    cols = Float32[c_top[1] c_top[1] c_bot[1] c_bot[1];
                   c_top[2] c_top[2] c_bot[2] c_bot[2];
                   c_top[3] c_top[3] c_bot[3] c_bot[3];
                   c_top[4] c_top[4] c_bot[4] c_bot[4]]
    gl_draw_array(pts, cols, GL_QUADS)
end

function draw_rect_outline!(x::Real, y::Real, w::Real, h::Real, c::RGBA; lw::Real=1.0)
    xf, yf, wf, hf = Float32(x), Float32(y), Float32(w), Float32(h)
    glLineWidth(Float32(lw))
    pts = Float32[xf xf+wf xf+wf xf; yf yf yf+hf yf+hf]
    gl_draw_array(pts, solid_cols(c, 4), GL_LINE_LOOP)
end

function draw_line!(x1::Real, y1::Real, x2::Real, y2::Real, c::RGBA; lw::Real=1.5)
    glLineWidth(Float32(lw))
    pts = Float32[Float32(x1) Float32(x2); Float32(y1) Float32(y2)]
    gl_draw_array(pts, solid_cols(c, 2), GL_LINES)
end

function draw_dashed_line!(x1::Real, y1::Real, x2::Real, y2::Real, c::RGBA; lw::Real=1.2, dash::Real=8.0, gap::Real=5.0)
    dx, dy = Float64(x2 - x1), Float64(y2 - y1)
    L = hypot(dx, dy)
    L < 1e-6 && return
    ux, uy = dx / L, dy / L
    seg = Float32[]
    t = 0.0
    while t < L
        t2 = min(L, t + dash)
        push!(seg, x1 + ux*t, y1 + uy*t, x1 + ux*t2, y1 + uy*t2)
        t += dash + gap
    end
    n = length(seg) ÷ 2
    n == 0 && return
    glLineWidth(Float32(lw))
    gl_draw_array(reshape(seg, 2, n), solid_cols(c, n), GL_LINES)
end

function draw_polyline!(xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real}, c::RGBA; lw::Real=1.8, closed::Bool=false)
    n = length(xs)
    n < 2 && return
    pts = Matrix{Float32}(undef, 2, n)
    @inbounds for i in 1:n
        pts[1, i] = Float32(xs[i]); pts[2, i] = Float32(ys[i])
    end
    glLineWidth(Float32(lw))
    gl_draw_array(pts, solid_cols(c, n), closed ? GL_LINE_LOOP : GL_LINE_STRIP)
end

function draw_polyline_colored!(xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real},
                                cols::Matrix{Float32}; lw::Real=2.0)
    n = length(xs)
    n < 2 && return
    pts = Matrix{Float32}(undef, 2, n)
    @inbounds for i in 1:n
        pts[1, i] = Float32(xs[i]); pts[2, i] = Float32(ys[i])
    end
    glLineWidth(Float32(lw))
    gl_draw_array(pts, cols, GL_LINE_STRIP)
end

function draw_circle!(cx::Real, cy::Real, r::Real, c::RGBA; filled::Bool=true, lw::Real=1.5, segs::Int=36)
    cxf, cyf, rf = Float32(cx), Float32(cy), Float32(r)
    if filled
        pts = Matrix{Float32}(undef, 2, segs + 2)
        pts[1, 1] = cxf; pts[2, 1] = cyf
        for i in 0:segs
            ang = Float32(2π * i / segs)
            pts[1, i + 2] = cxf + rf * cos(ang)
            pts[2, i + 2] = cyf + rf * sin(ang)
        end
        gl_draw_array(pts, solid_cols(c, segs + 2), GL_TRIANGLE_FAN)
    else
        pts = Matrix{Float32}(undef, 2, segs)
        for i in 1:segs
            ang = Float32(2π * (i - 1) / segs)
            pts[1, i] = cxf + rf * cos(ang)
            pts[2, i] = cyf + rf * sin(ang)
        end
        glLineWidth(Float32(lw))
        gl_draw_array(pts, solid_cols(c, segs), GL_LINE_LOOP)
    end
end

function draw_dot_glow!(cx::Real, cy::Real, r::Real, c::RGBA)
    draw_circle!(cx, cy, r * 2.6, with_alpha(c, c[4] * 0.16); segs=20)
    draw_circle!(cx, cy, r * 1.5, with_alpha(c, c[4] * 0.42); segs=20)
    draw_circle!(cx, cy, r, c; segs=18)
end

function draw_arrow!(x1::Real, y1::Real, x2::Real, y2::Real, c::RGBA; lw::Real=1.6, head::Real=7.0)
    dx, dy = Float64(x2 - x1), Float64(y2 - y1)
    L = hypot(dx, dy)
    L < 1e-3 && return
    ux, uy = dx / L, dy / L
    hl = min(Float64(head), L * 0.45)
    hw = hl * 0.48
    bx, by = x2 - ux * hl, y2 - uy * hl
    draw_line!(x1, y1, bx, by, c; lw)
    tri = Float32[x2   bx - uy*hw   bx + uy*hw;
                  y2   by + ux*hw   by - ux*hw]
    gl_draw_array(tri, solid_cols(c, 3), GL_TRIANGLES)
end

function draw_points!(xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real}, c::RGBA; size::Real=3.0)
    n = length(xs)
    n == 0 && return
    pts = Matrix{Float32}(undef, 2, n)
    @inbounds for i in 1:n
        pts[1, i] = Float32(xs[i]); pts[2, i] = Float32(ys[i])
    end
    glPointSize(Float32(size))
    gl_draw_array(pts, solid_cols(c, n), GL_POINTS)
end

function draw_points_colored!(xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real}, cols::Matrix{Float32}; size::Real=3.0)
    n = length(xs)
    n == 0 && return
    pts = Matrix{Float32}(undef, 2, n)
    @inbounds for i in 1:n
        pts[1, i] = Float32(xs[i]); pts[2, i] = Float32(ys[i])
    end
    glPointSize(Float32(size))
    gl_draw_array(pts, cols, GL_POINTS)
end

# Panel abstraction with pixel rect + inner plot box
struct Panel
    x::Float32
    y::Float32
    w::Float32
    h::Float32
    px::Float32  # inner plot left
    py::Float32  # inner plot top
    pw::Float32  # inner plot width
    ph::Float32  # inner plot height
end

function make_panel(x::Real, y::Real, w::Real, h::Real, s::Real;
                    pad_l::Real=16, pad_r::Real=16, pad_t::Real=38, pad_b::Real=26)
    px = Float32(x + pad_l * s)
    py = Float32(y + pad_t * s)
    pw = Float32(max(10, w - (pad_l + pad_r) * s))
    ph = Float32(max(10, h - (pad_t + pad_b) * s))
    Panel(Float32(x), Float32(y), Float32(w), Float32(h), px, py, pw, ph)
end

function draw_panel!(p::Panel, fb::FontBank, title::AbstractString, s::Real;
                     subtitle::AbstractString="", accent::RGBA=COL_CYAN, bg::RGBA=COL_PANEL)
    draw_rect!(p.x, p.y, p.w, p.h, bg)
    draw_rect_outline!(p.x, p.y, p.w, p.h, COL_BORDER; lw=max(1f0, 1.1f0 * s))
    # crisp top accent strip
    draw_rect!(p.x, p.y, min(p.w, 46 * s), max(2f0, 2.2f0 * s), with_alpha(accent, 0.9))
    draw_rect!(p.x, p.y, p.w, max(1f0, 0.8f0 * s), with_alpha(accent, 0.18))
    if !isempty(title)
        draw_text!(fb.card_title, title, p.x + 12 * s, p.y + 10 * s, COL_TEXT)
    end
    if !isempty(subtitle)
        draw_text!(fb.mono_sm, subtitle, p.x + p.w - 12 * s, p.y + 12 * s, with_alpha(accent, 0.95); align=:right)
    end
end

# 2D coordinate mapping inside a panel
struct Plot2D
    p::Panel
    xmin::Float64; xmax::Float64
    ymin::Float64; ymax::Float64
end

map_x(ax::Plot2D, x::Real) = ax.p.px + (Float64(x) - ax.xmin) / (ax.xmax - ax.xmin) * ax.p.pw
map_y(ax::Plot2D, y::Real) = ax.p.py + ax.p.ph - (Float64(y) - ax.ymin) / (ax.ymax - ax.ymin) * ax.p.ph

function draw_axes_2d!(ax::Plot2D, fb::FontBank, s::Real;
                       nx::Int=5, ny::Int=4, xlabel::AbstractString="", ylabel::AbstractString="",
                       show_zero::Bool=false, show_ticks::Bool=true, border::Bool=true,
                       xfmt::Function=v->@sprintf("%.2g", v), yfmt::Function=v->@sprintf("%.2g", v))
    p = ax.p
    for i in 0:nx
        xv = lerp(ax.xmin, ax.xmax, i / nx)
        xp = map_x(ax, xv)
        draw_line!(xp, p.py, xp, p.py + p.ph, COL_GRID; lw=0.8 * s)
        if show_ticks && (i == 0 || i == nx || (nx >= 4 && i % 2 == 0) || nx <= 4)
            draw_text!(fb.small, xfmt(xv), xp, p.py + p.ph + 4 * s, COL_DIM; align=:center)
        end
    end
    for j in 0:ny
        yv = lerp(ax.ymin, ax.ymax, j / ny)
        yp = map_y(ax, yv)
        draw_line!(p.px, yp, p.px + p.pw, yp, COL_GRID; lw=0.8 * s)
        if show_ticks
            draw_text!(fb.small, yfmt(yv), p.px - 5 * s, yp, COL_DIM; align=:right, valign=:middle)
        end
    end
    if show_zero
        if ax.xmin < 0 < ax.xmax
            xz = map_x(ax, 0)
            draw_line!(xz, p.py, xz, p.py + p.ph, with_alpha(COL_AXIS, 0.7); lw=1.0 * s)
        end
        if ax.ymin < 0 < ax.ymax
            yz = map_y(ax, 0)
            draw_line!(p.px, yz, p.px + p.pw, yz, with_alpha(COL_AXIS, 0.7); lw=1.0 * s)
        end
    end
    border && draw_rect_outline!(p.px, p.py, p.pw, p.ph, COL_AXIS; lw=1.0 * s)
    if !isempty(xlabel)
        draw_text!(fb.small, xlabel, p.px + p.pw * 0.5, p.py + p.ph + 15 * s, COL_MUTED; align=:center)
    end
    if !isempty(ylabel)
        draw_text!(fb.small, ylabel, p.px + 4 * s, p.py + 3 * s, COL_MUTED; align=:left)
    end
end

function draw_curve_2d!(ax::Plot2D, xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real},
                        c::RGBA; lw::Real=2.0)
    n = length(xs)
    n < 2 && return
    pts = Matrix{Float32}(undef, 2, n)
    @inbounds for i in 1:n
        pts[1, i] = Float32(map_x(ax, xs[i]))
        pts[2, i] = Float32(map_y(ax, ys[i]))
    end
    glLineWidth(Float32(lw))
    gl_draw_array(pts, solid_cols(c, n), GL_LINE_STRIP)
end

function draw_traj_2d!(ax::Plot2D, xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real};
                       cmap::Function=magma, lw::Real=2.0, alpha::Real=1.0, head::Bool=true,
                       head_r::Real=4.2, color_lo::Real=0.08, color_hi::Real=0.98)
    n = length(xs)
    n < 2 && return
    pts = Matrix{Float32}(undef, 2, n)
    cols = Matrix{Float32}(undef, 4, n)
    denom = max(1, n - 1)
    @inbounds for i in 1:n
        pts[1, i] = Float32(map_x(ax, xs[i]))
        pts[2, i] = Float32(map_y(ax, ys[i]))
        t = lerp(color_lo, color_hi, (i - 1) / denom)
        cc = cmap(t, alpha)
        cols[1, i] = cc[1]; cols[2, i] = cc[2]; cols[3, i] = cc[3]; cols[4, i] = cc[4]
    end
    glLineWidth(Float32(lw))
    gl_draw_array(pts, cols, GL_LINE_STRIP)
    if head
        draw_dot_glow!(pts[1, n], pts[2, n], head_r, COL_WHITE)
    end
end

# Upload a 2D Float64/Float32 matrix (ny, nx) or (nx, ny) as RGBA heatmap bytes (4, nx, ny)
function field_to_rgba!(out::Array{UInt8,3}, M::AbstractMatrix{<:Real}, vmin::Real, vmax::Real,
                        cmap::Function; flip_y::Bool=true)
    ny, nx = size(M)
    inv_span = 1.0 / max(1e-12, Float64(vmax - vmin))
    @inbounds for j in 1:ny
        rj = flip_y ? (ny - j + 1) : j
        for i in 1:nx
            v = clamp((Float64(M[rj, i]) - vmin) * inv_span, 0.0, 1.0)
            c = cmap(v)
            out[1, i, j] = round(UInt8, clamp(c[1], 0f0, 1f0) * 255f0)
            out[2, i, j] = round(UInt8, clamp(c[2], 0f0, 1f0) * 255f0)
            out[3, i, j] = round(UInt8, clamp(c[3], 0f0, 1f0) * 255f0)
            out[4, i, j] = round(UInt8, clamp(c[4], 0f0, 1f0) * 255f0)
        end
    end
    out
end

function draw_colorbar!(x::Real, y::Real, w::Real, h::Real, cmap::Function, fb::FontBank, s::Real;
                        lo::AbstractString="", hi::AbstractString="", horizontal::Bool=true, steps::Int=64)
    if horizontal
        sw = Float32(w) / steps
        for i in 0:steps-1
            draw_rect!(x + i * sw, y, sw + 0.5f0, h, cmap((i + 0.5) / steps))
        end
        draw_rect_outline!(x, y, w, h, COL_AXIS; lw=0.8 * s)
        !isempty(lo) && draw_text!(fb.small, lo, x, y + h + 3 * s, COL_DIM; align=:left)
        !isempty(hi) && draw_text!(fb.small, hi, x + w, y + h + 3 * s, COL_DIM; align=:right)
    else
        sh = Float32(h) / steps
        for i in 0:steps-1
            draw_rect!(x, y + (steps - 1 - i) * sh, w, sh + 0.5f0, cmap((i + 0.5) / steps))
        end
        draw_rect_outline!(x, y, w, h, COL_AXIS; lw=0.8 * s)
        !isempty(hi) && draw_text!(fb.small, hi, x + w + 4 * s, y, COL_DIM; align=:left, valign=:top)
        !isempty(lo) && draw_text!(fb.small, lo, x + w + 4 * s, y + h, COL_DIM; align=:left, valign=:bottom)
    end
end

# Smooth 3D projection into a pixel Panel (azimuth az, elevation el in radians)
struct Cam3D
    p::Panel
    lo::NTuple{3, Float64}
    hi::NTuple{3, Float64}
    az::Float64
    el::Float64
    zoom::Float64
    persp::Float64
end

function project_3d(cam::Cam3D, x::Real, y::Real, z::Real)
    nx = 2.0 * (Float64(x) - cam.lo[1]) / max(1e-12, cam.hi[1] - cam.lo[1]) - 1.0
    ny = 2.0 * (Float64(y) - cam.lo[2]) / max(1e-12, cam.hi[2] - cam.lo[2]) - 1.0
    nz = 2.0 * (Float64(z) - cam.lo[3]) / max(1e-12, cam.hi[3] - cam.lo[3]) - 1.0
    ca, sa = cos(cam.az), sin(cam.az)
    ce, se = cos(cam.el), sin(cam.el)
    xr = ca * nx - sa * ny
    yr = sa * nx + ca * ny
    yp = se * yr + ce * nz
    zp = ce * yr - se * nz
    d = 1.0 / (1.0 + cam.persp * zp)
    rad = min(cam.p.pw, cam.p.ph) * 0.44 * cam.zoom
    cx = cam.p.px + cam.p.pw * 0.5
    cy = cam.p.py + cam.p.ph * 0.52
    (Float32(cx + xr * rad * d), Float32(cy - yp * rad * d), Float32(zp))
end

function draw_box_3d!(cam::Cam3D, s::Real; c::RGBA=with_alpha(COL_AXIS, 0.45), grid::Int=4)
    lo, hi = cam.lo, cam.hi
    corners = [(a == 0 ? lo[1] : hi[1], b == 0 ? lo[2] : hi[2], g == 0 ? lo[3] : hi[3])
               for a in 0:1, b in 0:1, g in 0:1]
    edges = [(1,2),(3,4),(5,6),(7,8),(1,3),(2,4),(5,7),(6,8),(1,5),(2,6),(3,7),(4,8)]
    glLineWidth(Float32(0.9 * s))
    # Subtle floor grid at z = lo[3]
    for i in 1:grid-1
        t = i / grid
        xv = lerp(lo[1], hi[1], t); yv = lerp(lo[2], hi[2], t)
        a = project_3d(cam, xv, lo[2], lo[3]); b = project_3d(cam, xv, hi[2], lo[3])
        draw_line!(a[1], a[2], b[1], b[2], with_alpha(COL_GRID, 0.5); lw=0.7 * s)
        a = project_3d(cam, lo[1], yv, lo[3]); b = project_3d(cam, hi[1], yv, lo[3])
        draw_line!(a[1], a[2], b[1], b[2], with_alpha(COL_GRID, 0.5); lw=0.7 * s)
    end
    for (i, j) in edges
        a = project_3d(cam, corners[i]...); b = project_3d(cam, corners[j]...)
        draw_line!(a[1], a[2], b[1], b[2], c; lw=0.9 * s)
    end
end

function draw_traj_3d!(cam::Cam3D, U::AbstractMatrix{<:Real};
                       cmap::Function=magma, lw::Real=1.8, alpha::Real=1.0,
                       head::Bool=true, head_r::Real=4.0, color_lo::Real=0.08, color_hi::Real=0.98)
    n = size(U, 2)
    n < 2 && return
    pts = Matrix{Float32}(undef, 2, n)
    cols = Matrix{Float32}(undef, 4, n)
    denom = max(1, n - 1)
    @inbounds for i in 1:n
        sx, sy, _ = project_3d(cam, U[1, i], U[2, i], U[3, i])
        pts[1, i] = sx; pts[2, i] = sy
        cc = cmap(lerp(color_lo, color_hi, (i - 1) / denom), alpha)
        cols[1, i] = cc[1]; cols[2, i] = cc[2]; cols[3, i] = cc[3]; cols[4, i] = cc[4]
    end
    glLineWidth(Float32(lw))
    gl_draw_array(pts, cols, GL_LINE_STRIP)
    if head
        draw_dot_glow!(pts[1, n], pts[2, n], head_r, COL_WHITE)
    end
end

function draw_mesh_3d!(cam::Cam3D, verts::AbstractVector, faces::AbstractVector, c::RGBA;
                       wire_alpha::Real=0.0, stride::Int=1)
    nv = length(verts)
    nf = length(faces)
    (nv == 0 || nf == 0) && return
    pv = Matrix{Float32}(undef, 2, nv)
    @inbounds for i in 1:nv
        v = verts[i]
        sx, sy, _ = project_3d(cam, v[1], v[2], v[3])
        pv[1, i] = sx; pv[2, i] = sy
    end
    idx = UInt32[]
    sizehint!(idx, 3 * (nf ÷ max(1, stride) + 1))
    @inbounds for fi in 1:stride:nf
        f = faces[fi]
        push!(idx, UInt32(f[1] - 1), UInt32(f[2] - 1), UInt32(f[3] - 1))
    end
    gl_draw_array(pv, solid_cols(c, nv), GL_TRIANGLES; indices=idx)
    if wire_alpha > 0
        wc = with_alpha(c, wire_alpha)
        glLineWidth(0.6f0)
        glPolygonMode(GL_FRONT_AND_BACK, GL_LINE)
        gl_draw_array(pv, solid_cols(wc, nv), GL_TRIANGLES; indices=idx)
        glPolygonMode(GL_FRONT_AND_BACK, GL_FILL)
    end
end

# Cinematic Frame Header & Footnote Chrome
function draw_chrome!(cfg::GLConfig, fb::FontBank, meta::ChapterMeta, progress::Real;
                      live_tag::AbstractString="", eq_override::AbstractString="")
    s = cfg.scale
    W, H = Float32(cfg.width), Float32(cfg.height)

    # Subtle vertical background gradient
    draw_rect_gradient_v!(0, 0, W, H, hex_rgba("#090E18"), hex_rgba("#060910"))

    # Header bar
    hh = 72f0 * s
    draw_rect!(0, 0, W, hh, hex_rgba("#0B111E", 0.94))
    draw_line!(0, hh, W, hh, COL_BORDER; lw=1.0 * s)

    # Act pill badge
    act_w = measure_text(fb.act, meta.act) + 16f0 * s
    bx, by, bh = 28f0 * s, 11f0 * s, 17f0 * s
    draw_rect!(bx, by, act_w, bh, with_alpha(COL_CYAN, 0.16))
    draw_rect_outline!(bx, by, act_w, bh, with_alpha(COL_CYAN, 0.55); lw=0.9 * s)
    draw_text!(fb.act, meta.act, bx + 8f0 * s, by + bh * 0.5f0, COL_CYAN; valign=:middle)

    # Title
    draw_text!(fb.title, meta.title, 28f0 * s, 32f0 * s, COL_TEXT)

    # Right equation & live parameter pill
    eq = isempty(eq_override) ? meta.equation : eq_override
    draw_text!(fb.mono_sm, eq, W - 28f0 * s, 16f0 * s, with_alpha(COL_AMBER, 0.95); align=:right)
    if !isempty(live_tag)
        draw_text!(fb.mono, live_tag, W - 28f0 * s, 40f0 * s, COL_CYAN; align=:right)
    end

    # Progress bar along header bottom
    pw = W * Float32(clamp(progress, 0.0, 1.0))
    draw_rect!(0, hh - 2.2f0 * s, pw, 2.2f0 * s, COL_CYAN)
    draw_dot_glow!(pw, hh - 1.1f0 * s, 2.6f0 * s, COL_CYAN)

    # Footnote bar (bottom 60s)
    fy = H - 58f0 * s
    draw_rect!(0, fy, W, 58f0 * s, hex_rgba("#090E1A", 0.96))
    draw_line!(0, fy, W, fy, COL_BORDER; lw=1.0 * s)
    draw_rect!(28f0 * s, fy + 10f0 * s, 2.5f0 * s, 38f0 * s, with_alpha(COL_VIOLET, 0.85))
    draw_wrapped_text!(fb.footnote, meta.footnote, 38f0 * s, fy + 9f0 * s, W - 165f0 * s,
                       with_alpha(COL_MUTED, 0.96); line_spacing=1.22, max_lines=3)
    # Chapter index & timestamp on right
    ch_str = @sprintf("%02d / %02d", meta.id, length(CHAPTERS))
    t_str = @sprintf("%.1f / %.0f s", progress * meta.duration, meta.duration)
    draw_text!(fb.card_title, ch_str, W - 28f0 * s, fy + 12f0 * s, COL_TEXT; align=:right)
    draw_text!(fb.mono_sm, t_str, W - 28f0 * s, fy + 33f0 * s, COL_DIM; align=:right)
end

# Smooth fade-in / fade-out vignette (first & last 0.45 s)
function draw_chapter_fade!(cfg::GLConfig, t::Real, duration::Real; fade::Real=0.45)
    a = 0.0
    if t < fade
        a = 1.0 - smoothstep(t / fade)
    elseif t > duration - fade
        a = smoothstep((t - (duration - fade)) / fade)
    end
    a > 1e-3 && draw_rect!(0, 0, cfg.width, cfg.height, (0.02f0, 0.03f0, 0.05f0, Float32(a * 0.92)))
end

# Minimal CSV reader returning header::Vector{String}, cols::Dict{String,Vector{String}}
function read_csv_cols(path::AbstractString)
    lines = readlines(path)
    isempty(lines) && error("Empty CSV: $path")
    hdr = String.(strip.(split(lines[1], ',')))
    cols = Dict{String, Vector{String}}(h => String[] for h in hdr)
    for ln in lines[2:end]
        isempty(strip(ln)) && continue
        parts = split(ln, ',')
        for (i, h) in enumerate(hdr)
            push!(cols[h], i <= length(parts) ? String(strip(parts[i])) : "")
        end
    end
    hdr, cols
end

parse_f64_col(v::Vector{String}) = [isempty(s) ? NaN : parse(Float64, s) for s in v]

# Standard chapter execution wrapper: handles EGL, fonts, video encoding, or poster PNG mode.
function run_chapter(chapter_id::Int, setup_fn::Function, render_fn::Function)
    meta = CHAPTERS[chapter_id]
    cfg = gl_config()
    poster_only = get(ENV, "DOC_POSTER_ONLY", "0") == "1"
    preview_frames = parse(Int, get(ENV, "DOC_MAX_FRAMES", "0"))
    nframes = max(2, round(Int, meta.duration * cfg.fps))
    if preview_frames > 0
        nframes = min(nframes, preview_frames)
    end

    println("\n=== Chapter $(lpad(meta.id, 2, '0')): $(meta.title) ===")
    t0 = time()
    state = setup_fn(cfg)
    println("[Sim] Precomputed in $(round(time() - t0, digits=2)) s")

    out_mp4 = joinpath(OUT_DIR, "$(meta.slug).mp4")
    out_png = joinpath(OUT_DIR, "posters", "$(meta.slug).png")
    write_footnotes_markdown(OUT_DIR)

    with_egl_context(cfg) do renderer
        fb = load_font_bank(cfg.scale)
        try
            if poster_only
                p_frac = parse(Float64, get(ENV, "DOC_POSTER_AT", "0.62"))
                render_fn(cfg, fb, meta, state, p_frac, p_frac * meta.duration)
                save_framebuffer_png(out_png, cfg)
                println("[Poster] Saved $out_png")
            else
                t_ren = time()
                frame_buf = Array{UInt8,3}(undef, 3, cfg.width, cfg.height)
                io = open_video_writer(out_mp4, cfg)
                poster_idx = clamp(round(Int, 0.62 * nframes), 1, nframes)
                try
                    for k in 1:nframes
                        u = (k - 1) / max(1, nframes - 1)
                        t = u * meta.duration
                        render_fn(cfg, fb, meta, state, u, t)
                        draw_chapter_fade!(cfg, t, meta.duration)
                        read_framebuffer_rgb!(frame_buf)
                        write(io, frame_buf)
                        if k == poster_idx
                            mkpath(dirname(out_png))
                            PNGFiles.save(out_png, permutedims(frame_buf[:, :, end:-1:1], (3, 2, 1)))
                        end
                        if k == 1 || k % max(1, cfg.fps * 2) == 0 || k == nframes
                            elapsed = time() - t_ren
                            @printf("[Render] %02d %d/%d (%.0f%%)  %.1f fps\n",
                                    meta.id, k, nframes, 100u, k / max(elapsed, 1e-3))
                            flush(stdout)
                        end
                    end
                finally
                    close(io)
                end
                err = glGetError()
                err == GL_NO_ERROR || @warn "OpenGL error 0x$(string(err, base=16)) after chapter $(meta.id)"
                println("[Done] $out_mp4 ($(round(filesize(out_mp4)/1e6, digits=2)) MB, $(round(time() - t_ren, digits=1)) s)")
            end
        finally
            free_font_bank!(fb)
        end
    end
end
