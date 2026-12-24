# Pure-Julia FreeType2 glyph atlas + OpenGL textured text renderer.
# Supports Unicode math symbols (ρ, μ, α, λ, δ, σ, ω, ψ, φ, Δ, ∇, ∂, ≤, ≥, ≈, →, ⋅, ², ³, ℝ, ∈, ...).

using FreeType2_jll, ModernGL

const FT_LIB = FreeType2_jll.libfreetype
const FT_LOAD_RENDER = Int32(4)

struct FTBitmap
    rows::Cuint
    width::Cuint
    pitch::Cint
    buffer::Ptr{UInt8}
    num_grays::Cushort
    pixel_mode::Cuchar
    palette_mode::Cuchar
    palette::Ptr{Cvoid}
end

struct FTVector
    x::Clong
    y::Clong
end

struct GlyphInfo
    tex::GLuint
    w::Int
    h::Int
    bearing_x::Int
    bearing_y::Int
    advance::Float32
end

mutable struct FontFace
    lib::Ptr{Cvoid}
    face::Ptr{Cvoid}
    px::Int
    ascender::Float32
    descender::Float32
    height::Float32
    cache::Dict{Char, GlyphInfo}
end

function _find_font_path(kind::Symbol)
    candidates = if kind === :bold
        ["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
         "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"]
    elseif kind === :mono
        ["/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
         "/usr/share/fonts/truetype/liberation/LiberationMono-Regular.ttf"]
    elseif kind === :serif
        ["/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
         "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf"]
    elseif kind === :serif_bold
        ["/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf",
         "/usr/share/fonts/truetype/liberation/LiberationSerif-Bold.ttf"]
    else
        ["/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
         "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf"]
    end
    for p in candidates
        isfile(p) && return p
    end
    error("No system font found for $kind")
end

# Platform-accurate offsets inside FT_FaceRec and FT_GlyphSlotRec (64-bit Linux FreeType 2.13)
# Safer approach: query via FT_FaceRec fields or a small struct matching 64-bit Linux ABI.
struct FTGeneric
    data::Ptr{Cvoid}
    finalizer::Ptr{Cvoid}
end

struct FTBBox
    xMin::Clong; yMin::Clong; xMax::Clong; yMax::Clong
end

struct FTFaceRec64
    num_faces::Clong
    face_index::Clong
    face_flags::Clong
    style_flags::Clong
    num_glyphs::Clong
    family_name::Cstring
    style_name::Cstring
    num_fixed_sizes::Cint
    available_sizes::Ptr{Cvoid}
    num_charmaps::Cint
    charmaps::Ptr{Cvoid}
    generic::FTGeneric
    bbox::FTBBox
    units_per_EM::Cushort
    ascender::Cshort
    descender::Cshort
    height::Cshort
    max_advance_width::Cshort
    max_advance_height::Cshort
    underline_position::Cshort
    underline_thickness::Cshort
    glyph::Ptr{Cvoid}
    size::Ptr{Cvoid}
    charmap::Ptr{Cvoid}
end

struct FTGlyphMetrics
    width::Clong
    height::Clong
    horiBearingX::Clong
    horiBearingY::Clong
    horiAdvance::Clong
    vertBearingX::Clong
    vertBearingY::Clong
    vertAdvance::Clong
end

struct FTGlyphSlotRec64
    library::Ptr{Cvoid}
    face::Ptr{Cvoid}
    next::Ptr{Cvoid}
    glyph_index::Cuint
    generic::FTGeneric
    metrics::FTGlyphMetrics
    linearHoriAdvance::Clong
    linearVertAdvance::Clong
    advance::FTVector
    format::Cuint
    bitmap::FTBitmap
    bitmap_left::Cint
    bitmap_top::Cint
end

const _FT_LIB = Ref{Ptr{Cvoid}}(C_NULL)

function _ensure_ft_lib()
    if _FT_LIB[] == C_NULL
        r = Ref{Ptr{Cvoid}}(C_NULL)
        err = ccall((:FT_Init_FreeType, FT_LIB), Cint, (Ref{Ptr{Cvoid}},), r)
        err == 0 || error("FT_Init_FreeType failed with code $err")
        _FT_LIB[] = r[]
    end
    _FT_LIB[]
end

function load_font(kind::Symbol, px::Int)
    lib = _ensure_ft_lib()
    path = _find_font_path(kind)
    fref = Ref{Ptr{Cvoid}}(C_NULL)
    err = ccall((:FT_New_Face, FT_LIB), Cint, (Ptr{Cvoid}, Cstring, Clong, Ref{Ptr{Cvoid}}),
                lib, path, 0, fref)
    err == 0 || error("FT_New_Face failed for $path (code $err)")
    err = ccall((:FT_Set_Pixel_Sizes, FT_LIB), Cint, (Ptr{Cvoid}, Cuint, Cuint), fref[], 0, px)
    err == 0 || error("FT_Set_Pixel_Sizes failed (code $err)")
    rec = unsafe_load(Ptr{FTFaceRec64}(fref[]))
    em = Float32(rec.units_per_EM)
    asc = Float32(rec.ascender) / em * Float32(px)
    desc = Float32(rec.descender) / em * Float32(px)
    ht = Float32(rec.height) / em * Float32(px)
    FontFace(lib, fref[], px, asc, desc, ht, Dict{Char, GlyphInfo}())
end

function _get_glyph!(font::FontFace, ch::Char)
    g = get(font.cache, ch, nothing)
    g !== nothing && return g
    err = ccall((:FT_Load_Char, FT_LIB), Cint, (Ptr{Cvoid}, Culong, Int32),
                font.face, Culong(ch), FT_LOAD_RENDER)
    if err != 0
        # fallback to space
        err = ccall((:FT_Load_Char, FT_LIB), Cint, (Ptr{Cvoid}, Culong, Int32),
                    font.face, Culong(' '), FT_LOAD_RENDER)
    end
    rec = unsafe_load(Ptr{FTFaceRec64}(font.face))
    slot = unsafe_load(Ptr{FTGlyphSlotRec64}(rec.glyph))
    w = Int(slot.bitmap.width)
    h = Int(slot.bitmap.rows)
    adv = Float32(slot.advance.x) / 64f0
    tex = GLuint(0)
    if w > 0 && h > 0 && slot.bitmap.buffer != C_NULL
        rgba = fill(UInt8(255), 4, w, h)
        pitch = Int(slot.bitmap.pitch)
        for row in 1:h
            row_ptr = slot.bitmap.buffer + (row - 1) * pitch
            for col in 1:w
                rgba[4, col, row] = unsafe_load(row_ptr, col)
            end
        end
        tex = make_rgba_texture(rgba; linear=false)
    end
    info = GlyphInfo(tex, w, h, Int(slot.bitmap_left), Int(slot.bitmap_top), adv)
    font.cache[ch] = info
    info
end

function free_font!(font::FontFace)
    for g in values(font.cache)
        delete_texture!(g.tex)
    end
    empty!(font.cache)
    if font.face != C_NULL
        ccall((:FT_Done_Face, FT_LIB), Cint, (Ptr{Cvoid},), font.face)
        font.face = C_NULL
    end
end

function measure_text(font::FontFace, text::AbstractString)
    w = 0f0
    for ch in text
        w += _get_glyph!(font, ch).advance
    end
    w
end

# Draw single-line text at (x, baseline_or_top_y). align ∈ (:left, :center, :right), valign ∈ (:top, :baseline, :middle)
function draw_text!(font::FontFace, text::AbstractString, x::Real, y::Real,
                    col::NTuple{4,Float32}=(0.945f0, 0.961f0, 0.976f0, 1.0f0);
                    align::Symbol=:left, valign::Symbol=:top)
    isempty(text) && return 0f0
    total_w = measure_text(font, text)
    cx = Float32(x)
    if align === :center
        cx -= total_w * 0.5f0
    elseif align === :right
        cx -= total_w
    end
    by = Float32(y)
    if valign === :top
        by += font.ascender
    elseif valign === :middle
        by += (font.ascender + font.descender) * 0.5f0
    end
    r, g, b, a = col
    for ch in text
        gl_info = _get_glyph!(font, ch)
        if gl_info.tex != 0
            gx = round(cx + Float32(gl_info.bearing_x))
            gy = round(by - Float32(gl_info.bearing_y))
            gl_draw_textured_quad(gl_info.tex, gx, gy, Float32(gl_info.w), Float32(gl_info.h), r, g, b, a)
        end
        cx += gl_info.advance
    end
    total_w
end

function wrap_text(font::FontFace, text::AbstractString, max_width::Real)
    lines = String[]
    for para in split(text, '\n')
        words = split(para)
        isempty(words) && (push!(lines, ""); continue)
        cur = String(words[1])
        for w in words[2:end]
            cand = cur * " " * w
            if measure_text(font, cand) <= Float32(max_width)
                cur = cand
            else
                push!(lines, cur)
                cur = String(w)
            end
        end
        push!(lines, cur)
    end
    lines
end

function draw_wrapped_text!(font::FontFace, text::AbstractString, x::Real, y::Real, max_width::Real,
                            col::NTuple{4,Float32}=(0.7f0, 0.76f0, 0.85f0, 1.0f0);
                            line_spacing::Real=1.22, max_lines::Int=4)
    lines = wrap_text(font, text, max_width)
    step = font.height * Float32(line_spacing)
    n = min(length(lines), max_lines)
    for i in 1:n
        draw_text!(font, lines[i], x, y + (i - 1) * step, col; align=:left, valign=:top)
    end
    n
end

struct FontBank
    act::FontFace
    title::FontFace
    subtitle::FontFace
    card_title::FontFace
    body::FontFace
    small::FontFace
    mono::FontFace
    mono_sm::FontFace
    footnote::FontFace
    hero::FontFace
end

function load_font_bank(scale::Float32)
    px(n) = max(9, round(Int, n * scale))
    FontBank(
        load_font(:bold, px(11)),
        load_font(:bold, px(24)),
        load_font(:regular, px(13)),
        load_font(:bold, px(14)),
        load_font(:regular, px(13)),
        load_font(:regular, px(11)),
        load_font(:mono, px(13)),
        load_font(:mono, px(11)),
        load_font(:regular, px(11)),
        load_font(:bold, px(40)),
    )
end

function free_font_bank!(fb::FontBank)
    for f in (fb.act, fb.title, fb.subtitle, fb.card_title, fb.body, fb.small, fb.mono, fb.mono_sm, fb.footnote, fb.hero)
        free_font!(f)
    end
end
