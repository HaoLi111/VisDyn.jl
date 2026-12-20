function arrows!(p,fx,fy,points,scale;map_speed=true,log_speed=false,normalize=true)
    x,y = first.(points),last.(points)
    dx,dy = fx.(x,y),fy.(x,y)
    speed = hypot.(dx,dy)
    factor = normalize ? [iszero(v) ? 0. : scale/v for v in speed] : fill(scale,length(speed))
    colors = map_speed ? qcMap_def(log_speed ? log1p.(speed) : speed) : [LAVENDER]
    # Each quiver series has a single stroke color in the GR backend.
    for color in unique(colors)
        ids = map_speed ? findall(==(color),colors) : eachindex(x)
        quiver!(p,x[ids],y[ids];quiver=(dx[ids].*factor[ids],dy[ids].*factor[ids]),
                color,label=false)
    end
    p
end

function plotVF!(p,fx,fy,x,y;kwargs...)
    points = vec(collect(Iterators.product(x,y)))
    arrows!(p,fx,fy,points,0.6*min(abs(x[2]-x[1]),abs(y[2]-y[1]));kwargs...)
end

function plotGradient!(p,f,x;t=0.:1.:5.,kwargs...)
    plotVF!(p,(t,x)->1.,(t,x)->f(x),t,x;kwargs...)
end

function plotNullCline!(p,fx,fy,x,y;tol=0.)
    for (f,c) in ((fx,:coral),(fy,:turquoise))
        contour!(p,x,y,[f(a,b) for b in y,a in x];levels=unique([-abs(tol),abs(tol)] .+ 0.),
                 color=c,linewidth=1.6,colorbar=false)
    end
    p
end

function plotValongCycle!(p,fx,fy,cycle;theta=range(0,2π,length=33),scale=.18,kwargs...)
    points = cycle.(theta)
    plot!(p,first.(points),last.(points);color=LAVENDER,linestyle=:dash,label=false)
    arrows!(p,fx,fy,points,scale;kwargs...)
end

function plotValongCycle!(p,fx,fy;r=1.,center=(0.,0.),scale=.18*r,kwargs...)
    plotValongCycle!(p,fx,fy,θ->circularCycle(θ;center,r);scale,kwargs...)
end

"Plot field arrows, nullclines and accumulated turns along an oriented circle."
function winding_plot(fx,fy; center=(0.,0.),r=1.,direction=1,n=512)
    scan = circle_scan(fx,fy;center,r,direction,n)
    grid(c) = range(c-1.35r,c+1.35r,length=120)
    a = plotInit(title="Field on the circle",aspect_ratio=:equal,xlabel="x",ylabel="y")
    plotNullCline!(a,fx,fy,grid.(center)...)
    plotValongCycle!(a,fx,fy;center,r,theta=range(0,direction*2π,length=41),map_speed=false)
    for (roots,c) in ((scan.xzeros,:coral),(scan.yzeros,:turquoise))
        isempty(roots) || scatter!(a,first.(roots),last.(roots);color=c,markersize=4)
    end
    orientation = direction==1 ? "CCW" : "CW"
    b = plotInit(title="Winding index   $(scan.index)")
    plotTrajectory!(b,abs.(scan.θ)./(2π),scan.turns;xlab="Circuit fraction ($orientation)",
        ylab="Field rotation (turns)",linewidth=3,colorbar=false)
    plot(a,b;layout=(1,2),size=(1060,510),background_color=:black)
end
