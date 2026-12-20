# Linux offscreen rendering. EGL selects a device without a window or display server.
include("scenes.jl")
using ModernGL, PNGFiles, ColorTypes

const egl = "libEGL.so.1"
const gl = "libGL.so.1"
const Handle = Ptr{Cvoid}
const width,height = 1200,900

function with_context(draw)
    query = ccall((:eglGetProcAddress,egl),Handle,(Cstring,),"eglQueryDevicesEXT")
    query==C_NULL && error("EGL device enumeration unavailable")
    dev = Vector{Handle}(undef,16)
    n = Ref{Cint}(0)
    ccall(query,Cint,(Cint,Ptr{Handle},Ref{Cint}),length(dev),dev,n)==1 || error("EGL device query failed")
    i = parse(Int,get(ENV,"VISDYN_EGL_DEVICE","1"))
    1<=i<=n[] || error("invalid EGL device index")
    # EGL_PLATFORM_DEVICE_EXT, EGL_OPENGL_API
    d = ccall((:eglGetPlatformDisplay,egl),Handle,(Cint,Handle,Handle),0x313F,dev[i],C_NULL)
    ccall((:eglInitialize,egl),Cint,(Handle,Handle,Handle),d,C_NULL,C_NULL)==1 || error("EGL initialization failed")
    ctx = C_NULL
    try
        ccall((:eglBindAPI,egl),Cint,(Cint,),0x30A2)==1 || error("desktop GL unavailable")
        ctx = ccall((:eglCreateContext,egl),Handle,(Handle,Handle,Handle,Handle),d,C_NULL,C_NULL,C_NULL)
        ctx==C_NULL && error("configless EGL context unavailable")
        ccall((:eglMakeCurrent,egl),Cint,(Handle,Handle,Handle,Handle),d,C_NULL,C_NULL,ctx)==1 ||
            error("surfaceless EGL unavailable")
        println("OpenGL renderer: ",unsafe_string(glGetString(GL_RENDERER)))
        println("OpenGL version: ",unsafe_string(glGetString(GL_VERSION)))
        draw()
    finally
        ccall((:eglMakeCurrent,egl),Cint,(Handle,Handle,Handle,Handle),d,C_NULL,C_NULL,C_NULL)
        ctx!=C_NULL && ccall((:eglDestroyContext,egl),Cint,(Handle,Handle),d,ctx)
        ccall((:eglTerminate,egl),Cint,(Handle,),d)
    end
end

# Desktop compatibility profile client arrays. Draw translucent layers in
# component order, then the orbit, so the entire trajectory remains readable.
function drawarray(points,colors,mode;indices=nothing)
    size(points,2)==size(colors,2) && size(colors,1)==4 || error("invalid color array")
    GC.@preserve points colors indices begin
        ccall((:glVertexPointer,gl),Cvoid,(Cint,Cuint,Cint,Handle),size(points,1),GL_FLOAT,0,pointer(points))
        ccall((:glColorPointer,gl),Cvoid,(Cint,Cuint,Cint,Handle),4,GL_FLOAT,0,pointer(colors))
        if indices===nothing
            glDrawArrays(mode,0,size(points,2))
        else
            glDrawElements(mode,length(indices),GL_UNSIGNED_INT,pointer(indices))
        end
    end
end

function paint(hex,opacity,n)
    rgb = [parse(Int,hex[i:i+1];base=16)/255 for i in (2,4,6)]
    repeat(Float32[rgb...,opacity],1,n)
end

function render(s)
    glClear(GL_COLOR_BUFFER_BIT)
    ccall((:glLoadIdentity,gl),Cvoid,())
    scale = s.d==2 ? (.93,.90,1.) : (.53,.62,.5)
    ccall((:glScaled,gl),Cvoid,(Cdouble,Cdouble,Cdouble),scale[1],scale[2],scale[3])
    if s.d==3
        ccall((:glRotated,gl),Cvoid,(Cdouble,Cdouble,Cdouble,Cdouble),-64,1,0,0)
        ccall((:glRotated,gl),Cvoid,(Cdouble,Cdouble,Cdouble,Cdouble),-37,0,0,1)
    end
    glLineWidth(1)
    for q in -1:.2:1
        grid = Float32[-1 1 q q; q q -1 1; -1 -1 -1 -1]
        drawarray(grid,paint(lavender,.23,4),GL_LINES)
    end
    lo,hi = collect(first.(s.bounds)),collect(last.(s.bounds))
    project(U) = Float32.(2 .* (U .- lo) ./ (hi-lo) .- 1)
    for (;g,color,opacity) in s.layers
        if s.d==2
            glLineWidth(g.level==0 ? 3 : 2)
            for line in g.paths
                drawarray(project(stack(line)),paint(color,opacity,length(line)),GL_LINE_STRIP)
            end
        else
            drawarray(project(stack(g.vertices)),paint(color,opacity,length(g.vertices)),
                      GL_TRIANGLES;indices=UInt32.(stack(g.faces) .- 1))
        end
    end
    colors = stack(Float32[red(c),green(c),blue(c),1] for c in qcMap_def(s.t))
    glLineWidth(2)
    drawarray(project(s.U),colors,GL_LINE_STRIP)
    data = Array{UInt8}(undef,3,width,height)
    glReadPixels(0,0,width,height,GL_RGB,GL_UNSIGNED_BYTE,data)
    glGetError()==GL_NO_ERROR || error("OpenGL drawing failed")
    PNGFiles.save(joinpath(out,"opengl_$(s.d)d.png"),permutedims(data[:,:,end:-1:1],(3,2,1)))
end

with_context() do
    fb,rb = Ref{GLuint}(),Ref{GLuint}()
    glGenFramebuffers(1,fb)
    glBindFramebuffer(GL_FRAMEBUFFER,fb[])
    glGenRenderbuffers(1,rb)
    glBindRenderbuffer(GL_RENDERBUFFER,rb[])
    glRenderbufferStorage(GL_RENDERBUFFER,GL_RGBA8,width,height)
    glFramebufferRenderbuffer(GL_FRAMEBUFFER,GL_COLOR_ATTACHMENT0,GL_RENDERBUFFER,rb[])
    glCheckFramebufferStatus(GL_FRAMEBUFFER)==GL_FRAMEBUFFER_COMPLETE || error("incomplete framebuffer")
    glViewport(0,0,width,height)
    glEnable(GL_BLEND)
    glBlendFunc(GL_SRC_ALPHA,GL_ONE_MINUS_SRC_ALPHA)
    for state in (0x8074,0x8076) # vertex and color client arrays
        ccall((:glEnableClientState,gl),Cvoid,(Cuint,),state)
    end
    for d in (2,3)
        render(scene(d))
    end
    glDeleteRenderbuffers(1,rb)
    glDeleteFramebuffers(1,fb)
end
