include("scenes.jl")
import PlotlyBase, JSON, Downloads, SHA

function plotly_bundle()
    version = "2.33.0"
    path = joinpath(first(DEPOT_PATH),"visdyn","plotly-$version.min.js")
    if !isfile(path)
        mkpath(dirname(path))
        Downloads.download(PlotlyBase.cdn_url(plotly_version=version),path)
    end
    bytes = read(path)
    bytes2hex(SHA.sha256(bytes))=="aeed601a83028a17d975f689908e1957576d855af8d186186f953fe1771bbc9d" ||
        error("unexpected Plotly bundle at $path")
    String(bytes)
end

function chart(s)
    traces = Any[]
    for (;g,color,opacity,name) in s.layers
        if s.d==2
            for (j,path) in enumerate(g.paths)
                push!(traces,(;type="scatter",mode="lines",x=first.(path),y=last.(path),
                     line=(;color,width=2),opacity,name,legendgroup=name,showlegend=j==1))
            end
        else
            x,y,z = eachrow(stack(g.vertices))
            i,j,k = eachrow(stack(g.faces) .- 1)
            push!(traces,(;type="mesh3d",x,y,z,i,j,k,color,opacity,name,
                          showlegend=true,hoverinfo="skip",flatshading=false))
        end
    end
    scale = [[(i-1)/(length(magma)-1),c] for (i,c) in enumerate(magma)]
    colors = (;color=collect(s.t),colorscale=scale,showscale=true,
              colorbar=(;title="time",thickness=12,len=.55,y=.31))
    x,y = eachrow(s.U)
    orbit = s.d==2 ? (;type="scatter",mode="lines+markers",line=(color="#ac599a",width=1),marker=(;colors...,size=4)) :
                    (;type="scatter3d",z=s.U[3,:],mode="lines",line=(;colors...,width=4))
    push!(traces,(;orbit...,x,y,name="Orbit"))
    axis(i) = (;title=string("xyz"[i]),range=s.bounds[i],gridcolor="#4d4758",
                zerolinecolor="#746d80",showbackground=false)
    axes = s.d==2 ? (;xaxis=axis(1),yaxis=axis(2)) :
           (;scene=(;camera=(eye=(x=1.35,y=-1.65,z=.85),),xaxis=axis(1),yaxis=axis(2),zaxis=axis(3),bgcolor="black"))
    layout = (;axes...,paper_bgcolor="black",plot_bgcolor="black",font=(;color=lavender),
              margin=(l=55,t=15,b=48,r=10),legend=(;x=1.02,y=1),uirevision="fixed")
    (;traces,layout)
end

bundle = plotly_bundle()
open(joinpath(out,"nullclines.html"),"w") do io
    print(io,"""<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width">
    <title>VisDyn · Nullclines and orbits</title>
    <style>body{background:black;color:#eee7ff;font:16px system-ui;margin:auto;max-width:1180px}
    header,section{padding:12px 20px}section{border-top:1px solid #514961}
    h2{display:inline-block;margin:4px 24px 4px 0}input{accent-color:#ff995e;vertical-align:middle}
    .plot{height:clamp(460px,72vh,820px)}</style>
    <script>""",bundle,"""</script><header><h1>Nullclines and orbits</h1>
    Click a legend entry to toggle a layer. Drag the 3D plot to rotate it.
    Zero levels are nullclines. Color along the orbit tracks time.</header>""")
    for d in (2,3)
        s = scene(d)
        print(io,"""<section><h2>$(s.title)</h2>
        <label>Contour opacity <input id="opacity$d" type="range" min="0" max="100" value="$(d==2 ? 88 : 24)"></label>
        <div class="plot" id="p$d"></div></section>
        <script>{
        const {traces,layout}=$(JSON.json(chart(s)));
        const plot=document.getElementById("p$d"), slider=document.getElementById("opacity$d");
        const factors=traces.slice(0,-1).map(t=>t.opacity/traces[0].opacity);
        Plotly.newPlot(plot,traces,layout,{responsive:true,displaylogo:false}).then(()=>{
          slider.oninput=()=>Plotly.restyle(plot,{opacity:factors.map(v=>v*slider.value/100)},factors.map((_,i)=>i));
          plot.dataset.ready="yes";
        });
        }</script>""")
    end
end
