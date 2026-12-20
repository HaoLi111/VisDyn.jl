using VisDyn
include("plotly_bundle.jl")

"Write a standalone Plotly viewer using the same geometry as cobweb_plot."
function cobweb_html(path,f,g,u0,xgrid,ygrid;steps=512)
    s = cobweb(f,g,u0;steps)
    x,y,F,G = VisDyn.cobweb_sheets(f,g,xgrid,ygrid)
    rows(A) = collect(eachrow(A))
    data = (;x,y,F=rows(F),G=rows(G),xp=rows(s.xpath),yp=rows(s.ypath),
            colors=VisDyn.COBWEB_COLORS)
    mkpath(dirname(abspath(path)))
    open(path,"w") do io
        print(io,"""<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>VisDyn · Coupled cobweb</title>
<style>
body{margin:auto;max-width:1160px;padding:12px 20px;color:#eee7ff;background:#000;font:16px system-ui}
h1{margin:8px 0} #plot{height:clamp(450px,72vh,890px)}
.controls{display:flex;align-items:center;gap:18px;flex-wrap:wrap}
input{accent-color:#ffab55;vertical-align:middle} #step{width:min(34vw,380px)}
#readout{font-variant-numeric:tabular-nums;color:#ffdaac}
</style><script>""",plotly_bundle(),"""</script>
<h1>Coupled cobweb</h1>
<p>Drag to rotate. Click a legend item to hide a layer. Both updates start at the open circle and meet at the solid dot.</p>
<div class="controls">
<label>Step <input id="step" type="range" min="1" max="$steps" value="1"> <output id="count"></output> / $steps</label>
<label><input id="history" type="checkbox"> Show history</label>
<label>Surface opacity <input id="opacity" type="range" min="0" max="100" value="30"></label>
</div><p id="readout"></p><div id="plot"></div>
<script>
const {x,y,F,G,xp,yp,colors}=$(JSON.json(data));
const el=id=>document.getElementById(id), plot=el('plot');
function sheet(z,color,name){
  return {type:'surface',x,y,z,name,opacity:.30,showlegend:true,showscale:false,
          colorscale:[[0,color],[1,color]],hoverinfo:'skip'};
}
function line([x,y,z],name,color,dash='solid'){
  return {type:'scatter3d',mode:'lines',x,y,z,name,line:{color,dash,width:dash==='solid'?6:3}};
}
function update(){
  const n=Number(el('step').value), i=(n-1)*5, j=i+5;
  el('count').value=n;
  const point=k=>'('+xp[0][k].toFixed(5)+', '+xp[1][k].toFixed(5)+')';
  el('readout').textContent=point(i)+' → '+point(j);
  const slice=p=>p.map(v=>v.slice(el('history').checked?0:i,j+1));
  const ends=xp.map(v=>[v[i],v[j]]);
  return [line(slice(xp),'x update',colors[0]),line(slice(yp),'y update',colors[1]),
    {type:'scatter3d',mode:'markers',x:ends[0],y:ends[1],z:ends[2],showlegend:false,
     marker:{color:'white',size:5,symbol:['circle-open','circle']}}];
}
const ext=v=>v.reduce(([lo,hi],a)=>[Math.min(lo,a),Math.max(hi,a)],[0,0]);
const axis=(title,range)=>({title,range,gridcolor:'#524967',zerolinecolor:'#91859d',showbackground:false});
const layout={paper_bgcolor:'black',font:{color:'#eee7ff'},uirevision:'keep',
  margin:{l:0,r:0,t:0,b:0},legend:{orientation:'h',y:1.04},
  scene:{bgcolor:'black',aspectmode:'cube',camera:{eye:{x:1.5,y:-1.6,z:1.1}},
    xaxis:axis('x',ext(x.concat(xp[0]))),yaxis:axis('y',ext(y.concat(yp[1]))),
    zaxis:axis('Update',ext(x.concat(y,xp[2],yp[2],F.flat(),G.flat())))}};
const traces=[sheet(F,colors[0],'f(x,y)'),sheet(G,colors[1],'g(x,y)'),
  line([x,x.map(()=>0),x],'z = x','#eee7ff','dash'),
  line([y.map(()=>0),y,y],'z = y','#eee7ff','dash'),...update()];
Plotly.newPlot(plot,traces,layout,{responsive:true,displaylogo:false}).then(()=>{
  el('step').oninput=el('history').onchange=()=>{
    const paths=update();
    Plotly.restyle(plot,Object.fromEntries(['x','y','z'].map(k=>[k,paths.map(p=>p[k])])),[4,5,6]);
  };
  el('opacity').oninput=()=>Plotly.restyle(plot,{opacity:+el('opacity').value/100},[0,1]);
  plot.dataset.ready='yes';
});
</script>""")
    end
    path
end

if abspath(PROGRAM_FILE)==@__FILE__
    include("../cobweb_maps.jl")
    cobweb_html(joinpath(@__DIR__,"..","..","results","cobweb","coupled.html"),f,g,start,grid,grid)
end
