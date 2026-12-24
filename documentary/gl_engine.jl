# Headless EGL + OpenGL 4.x compatibility-profile rendering engine for VisDyn Documentary.
# Works on NVIDIA GPUs (via Slurm --gres=gpu:1) and Mesa llvmpipe (LIBGL_ALWAYS_SOFTWARE=1).

using ModernGL, PNGFiles, ColorTypes, FFMPEG_jll

const EGL_LIB = "libEGL.so.1"
const GL_LIB  = "libGL.so.1"
const GLHandle = Ptr{Cvoid}

const GL_CLIENT_VERTEX_ARRAY = UInt32(0x8074)
const GL_CLIENT_COLOR_ARRAY  = UInt32(0x8076)
const GL_CLIENT_TEXCOORD_ARRAY = UInt32(0x8078)
const GL_MODULATE = Int32(0x2100)
const GL_CLAMP_TO_EDGE = Int32(0x812F)

struct GLConfig
    width::Int
    height::Int
    fps::Int
    crf::Int
    scale::Float32
end

function gl_config()
    w = parse(Int, get(ENV, "DOC_WIDTH", "1280"))
    h = parse(Int, get(ENV, "DOC_HEIGHT", "720"))
    fps = parse(Int, get(ENV, "DOC_FPS", "30"))
    crf = parse(Int, get(ENV, "DOC_CRF", "19"))
    GLConfig(w, h, fps, crf, Float32(h / 720.0))
end

# Create surfaceless EGL OpenGL context and execute draw(renderer_str)
function with_egl_context(draw::Function, cfg::GLConfig)
    query = ccall((:eglGetProcAddress, EGL_LIB), GLHandle, (Cstring,), "eglQueryDevicesEXT")
    query == C_NULL && error("EGL device enumeration unavailable (eglQueryDevicesEXT)")
    dev = Vector{GLHandle}(undef, 16)
    n = Ref{Cint}(0)
    ccall(query, Cint, (Cint, Ptr{GLHandle}, Ref{Cint}), length(dev), dev, n) == 1 ||
        error("EGL device query failed")
    n[] > 0 || error("No EGL devices found")
    idx = parse(Int, get(ENV, "VISDYN_EGL_DEVICE", "1"))
    1 <= idx <= n[] || error("Invalid VISDYN_EGL_DEVICE=$idx (found $(n[]))")

    # EGL_PLATFORM_DEVICE_EXT = 0x313F, EGL_OPENGL_API = 0x30A2
    d = ccall((:eglGetPlatformDisplay, EGL_LIB), GLHandle, (Cint, GLHandle, GLHandle), 0x313F, dev[idx], C_NULL)
    d == C_NULL && error("eglGetPlatformDisplay returned NULL")
    ccall((:eglInitialize, EGL_LIB), Cint, (GLHandle, GLHandle, GLHandle), d, C_NULL, C_NULL) == 1 ||
        error("EGL initialization failed")

    ctx = C_NULL
    fb = Ref{GLuint}(0)
    rb = Ref{GLuint}(0)
    try
        ccall((:eglBindAPI, EGL_LIB), Cint, (Cint,), 0x30A2) == 1 || error("Desktop OpenGL API unavailable")
        ctx = ccall((:eglCreateContext, EGL_LIB), GLHandle, (GLHandle, GLHandle, GLHandle, GLHandle),
                    d, C_NULL, C_NULL, C_NULL)
        ctx == C_NULL && error("Configless EGL context unavailable")
        ccall((:eglMakeCurrent, EGL_LIB), Cint, (GLHandle, GLHandle, GLHandle, GLHandle),
              d, C_NULL, C_NULL, ctx) == 1 || error("Surfaceless EGL makeCurrent failed")

        renderer = unsafe_string(glGetString(GL_RENDERER))
        version = unsafe_string(glGetString(GL_VERSION))
        println("[OpenGL] Device $idx/$(n[]): $renderer | $version | $(cfg.width)x$(cfg.height)@$(cfg.fps)fps")

        glGenFramebuffers(1, fb)
        glBindFramebuffer(GL_FRAMEBUFFER, fb[])
        glGenRenderbuffers(1, rb)
        glBindRenderbuffer(GL_RENDERBUFFER, rb[])
        glRenderbufferStorage(GL_RENDERBUFFER, GL_RGBA8, cfg.width, cfg.height)
        glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_RENDERBUFFER, rb[])
        glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE ||
            error("Incomplete OpenGL framebuffer")

        glViewport(0, 0, cfg.width, cfg.height)
        glEnable(GL_BLEND)
        glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA)
        glEnable(GL_LINE_SMOOTH)
        glHint(GL_LINE_SMOOTH_HINT, GL_NICEST)
        glEnable(GL_POINT_SMOOTH)
        glHint(GL_POINT_SMOOTH_HINT, GL_NICEST)
        glDisable(GL_DEPTH_TEST)
        glPixelStorei(GL_UNPACK_ALIGNMENT, 1)
        glPixelStorei(GL_PACK_ALIGNMENT, 1)

        ccall((:glEnableClientState, GL_LIB), Cvoid, (Cuint,), GL_CLIENT_VERTEX_ARRAY)
        ccall((:glEnableClientState, GL_LIB), Cvoid, (Cuint,), GL_CLIENT_COLOR_ARRAY)

        set_ortho_pixels!(cfg)
        draw(renderer)
    finally
        if rb[] != 0
            glDeleteRenderbuffers(1, rb)
        end
        if fb[] != 0
            glDeleteFramebuffers(1, fb)
        end
        ccall((:eglMakeCurrent, EGL_LIB), Cint, (GLHandle, GLHandle, GLHandle, GLHandle),
              d, C_NULL, C_NULL, C_NULL)
        ctx != C_NULL && ccall((:eglDestroyContext, EGL_LIB), Cint, (GLHandle, GLHandle), d, ctx)
        ccall((:eglTerminate, EGL_LIB), Cint, (GLHandle,), d)
    end
end

# 2D pixel coordinate system: (0,0) top-left, (width, height) bottom-right
function set_ortho_pixels!(cfg::GLConfig)
    glMatrixMode(GL_PROJECTION)
    glLoadIdentity()
    ccall((:glOrtho, GL_LIB), Cvoid, (Cdouble, Cdouble, Cdouble, Cdouble, Cdouble, Cdouble),
          0.0, Float64(cfg.width), Float64(cfg.height), 0.0, -1.0, 1.0)
    glMatrixMode(GL_MODELVIEW)
    glLoadIdentity()
end

function clear_color!(r::Real, g::Real, b::Real, a::Real=1.0)
    glClearColor(Float32(r), Float32(g), Float32(b), Float32(a))
    glClear(GL_COLOR_BUFFER_BIT)
end

# Scissor clip helper in top-left pixel coordinates
function with_clip(f::Function, cfg::GLConfig, x::Real, y::Real, w::Real, h::Real)
    glEnable(GL_SCISSOR_TEST)
    sx = max(0, floor(Int, x))
    sw = max(0, ceil(Int, x + w) - sx)
    sy_top = max(0, floor(Int, y))
    sh = max(0, ceil(Int, y + h) - sy_top)
    sy_gl = max(0, cfg.height - (sy_top + sh))
    glScissor(sx, sy_gl, sw, sh)
    try
        f()
    finally
        glDisable(GL_SCISSOR_TEST)
    end
end

# Core vertex/color client-array draw helper (2D or 3D)
function gl_draw_array(pts::Matrix{Float32}, cols::Matrix{Float32}, mode::UInt32;
                       indices::Union{Nothing,Vector{UInt32}}=nothing)
    n = size(pts, 2)
    n == 0 && return
    size(cols, 2) == n && size(cols, 1) == 4 || error("Invalid color array shape $(size(cols)) for $n pts")
    GC.@preserve pts cols indices begin
        ccall((:glVertexPointer, GL_LIB), Cvoid, (Cint, Cuint, Cint, GLHandle),
              size(pts, 1), GL_FLOAT, 0, pointer(pts))
        ccall((:glColorPointer, GL_LIB), Cvoid, (Cint, Cuint, Cint, GLHandle),
              4, GL_FLOAT, 0, pointer(cols))
        if indices === nothing
            glDrawArrays(mode, 0, n)
        else
            glDrawElements(mode, length(indices), GL_UNSIGNED_INT, pointer(indices))
        end
    end
end

function gl_draw_textured_quad(tex::GLuint, x::Real, y::Real, w::Real, h::Real,
                               r::Real=1f0, g::Real=1f0, b::Real=1f0, a::Real=1f0;
                               u0::Real=0f0, v0::Real=0f0, u1::Real=1f0, v1::Real=1f0)
    x, y, w, h = Float32(x), Float32(y), Float32(w), Float32(h)
    r, g, b, a = Float32(r), Float32(g), Float32(b), Float32(a)
    u0, v0, u1, v1 = Float32(u0), Float32(v0), Float32(u1), Float32(v1)
    glEnable(GL_TEXTURE_2D)
    glBindTexture(GL_TEXTURE_2D, tex)
    pts = Float32[x  x+w  x+w  x;
                  y  y    y+h  y+h]
    uvs = Float32[u0 u1 u1 u0;
                  v0 v0 v1 v1]
    cols = Float32[r r r r;
                   g g g g;
                   b b b b;
                   a a a a]
    ccall((:glEnableClientState, GL_LIB), Cvoid, (Cuint,), GL_CLIENT_TEXCOORD_ARRAY)
    GC.@preserve pts uvs cols begin
        ccall((:glVertexPointer, GL_LIB), Cvoid, (Cint, Cuint, Cint, GLHandle), 2, GL_FLOAT, 0, pointer(pts))
        ccall((:glTexCoordPointer, GL_LIB), Cvoid, (Cint, Cuint, Cint, GLHandle), 2, GL_FLOAT, 0, pointer(uvs))
        ccall((:glColorPointer, GL_LIB), Cvoid, (Cint, Cuint, Cint, GLHandle), 4, GL_FLOAT, 0, pointer(cols))
        glDrawArrays(GL_QUADS, 0, 4)
    end
    ccall((:glDisableClientState, GL_LIB), Cvoid, (Cuint,), GL_CLIENT_TEXCOORD_ARRAY)
    glDisable(GL_TEXTURE_2D)
end

# Create or update an RGBA texture from Matrix/Array{UInt8,3} of shape (4, width, height)
function make_rgba_texture(data::Array{UInt8,3}; linear::Bool=true)
    _, w, h = size(data)
    tex = Ref{GLuint}(0)
    glGenTextures(1, tex)
    glBindTexture(GL_TEXTURE_2D, tex[])
    filt = linear ? Int32(GL_LINEAR) : Int32(GL_NEAREST)
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, filt)
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, filt)
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE)
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE)
    glTexEnvi(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_MODULATE)
    GC.@preserve data begin
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, pointer(data))
    end
    tex[]
end

function update_rgba_texture!(tex::GLuint, data::Array{UInt8,3})
    _, w, h = size(data)
    glBindTexture(GL_TEXTURE_2D, tex)
    GC.@preserve data begin
        glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, w, h, GL_RGBA, GL_UNSIGNED_BYTE, pointer(data))
    end
    nothing
end

function delete_texture!(tex::GLuint)
    tex == 0 && return
    r = Ref{GLuint}(tex)
    glDeleteTextures(1, r)
end

# Read top-down RGB bytes (3, width, height) from current GL framebuffer
function read_framebuffer_rgb!(buf::Array{UInt8,3})
    _, w, h = size(buf)
    glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, buf)
    nothing
end

function save_framebuffer_png(path::AbstractString, cfg::GLConfig)
    raw = Array{UInt8,3}(undef, 3, cfg.width, cfg.height)
    read_framebuffer_rgb!(raw)
    err = glGetError()
    err == GL_NO_ERROR || error("OpenGL error 0x$(string(err, base=16)) while saving PNG")
    mkpath(dirname(path))
    img = permutedims(raw[:, :, end:-1:1], (3, 2, 1))
    PNGFiles.save(path, img)
end

# Stream raw OpenGL frames directly into H.264 MP4 via FFMPEG_jll inside its env block
# (keeps LD_LIBRARY_PATH active for the spawned ffmpeg process; vertical flip via vflip).
function with_video_writer(body::Function, out_path::AbstractString, cfg::GLConfig)
    mkpath(dirname(out_path))
    FFMPEG_jll.ffmpeg() do f
        cmd = Cmd([f, "-y", "-loglevel", "error",
                   "-f", "rawvideo", "-vcodec", "rawvideo",
                   "-pix_fmt", "rgb24",
                   "-s", "$(cfg.width)x$(cfg.height)",
                   "-r", string(cfg.fps),
                   "-i", "-",
                   "-vf", "vflip",
                   "-c:v", "libx264",
                   "-preset", "medium",
                   "-crf", string(cfg.crf),
                   "-pix_fmt", "yuv420p",
                   "-movflags", "+faststart",
                   out_path])
        open(body, cmd, "w")
    end
end
