ENV["GKSwstype"] = "100"
using VisDyn, Plots

function surfaces()
    out = mkpath(joinpath(@__DIR__,"..","results"))
    grid = (-20:1.:20,-28:1.:28,0:1.:50)
    panels = Plots.Plot[]
    open(joinpath(out,"surfaces.csv"),"w") do io
        println(io,"component,vertices,triangles,area,max_vertex_residual,max_centroid_residual")
        for (i,label) in enumerate(("dx/dt","dy/dt","dz/dt"))
            m = nullcline_mesh(lorenz,grid...;component=i)
            write_obj(joinpath(out,"lorenz_nullcline_$i.obj"),m)
            residual(p) = abs(lorenz(p,0.)[i])
            centroid(face) = reduce((a,b)->a .+ b, m.vertices[j] for j in face) ./ 3
            vertex_error = maximum(residual,m.vertices)
            center_error = maximum(face->residual(centroid(face)),m.faces)
            println(io,join((i,length(m.vertices),length(m.faces),m.area,vertex_error,center_error),','))
            push!(panels,mesh_plot(m;title="Lorenz   $label = 0"))
        end
    end
    p = plot(panels...;layout=(1,3),size=(1530,555),background_color=:black)
    savefig(p,joinpath(out,"surfaces.png"))
end
surfaces()
