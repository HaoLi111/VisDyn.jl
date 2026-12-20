using VisDyn
const out = mkpath(get(ENV,"VISDYN_OUTPUT",joinpath(@__DIR__,"..","..","results","renderers")))
const refinement = parse(Int,get(ENV,"VISDYN_REFINEMENT","1"))
refinement > 0 || error("expected positive refinement")
const lavender = "#eee7ff"
const hues = ("#55caca","#ab8cff","#ff995e")
const magma = ("#51127c","#982d80","#de4968","#fe9f6d","#fcfdbf")

function scene(d)
    if d==2
        f,grid = fitzhugh_nagumo,(-2.5:.025:2.5,-1:.025:2)
        initial,T,dt = [-1.,0.],80.,.04
        levels = ((0.,-.4,.4),(0.,-.06,.06))
        title = "FitzHugh–Nagumo"
    else
        f,grid = lorenz,(-20:1.:20,-28:1.:28,0:1.:50)
        initial,T,dt = ones(3),30.,.01
        levels = ((0.,),(0.,-30.,30.),(0.,))
        title = "Lorenz"
    end
    grid = map(r->range(first(r),last(r),length=1+refinement*(length(r)-1)),grid)
    layers = mapreduce(vcat,1:d) do i
        map(isocontours(f,grid...;component=i,levels=levels[i])) do g
            name = "d$("xyz"[i])/dt = $(isinteger(g.level) ? Int(g.level) : g.level)"
            opacity = d==2 ? (g.level==0 ? .88 : .35) : (g.level==0 ? .24 : .09)
            (;g,color=hues[i],opacity,name)
        end
    end
    t,U = simulate(f,initial,(0,T);dt)
    (;d,title,layers,t,U,bounds=map(extrema,grid))
end
