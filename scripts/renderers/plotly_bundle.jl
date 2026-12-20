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
