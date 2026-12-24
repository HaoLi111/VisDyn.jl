# Concatenate rendered chapter MP4s into one master film and regenerate footnotes.md.
using FFMPEG_jll
include("footnotes.jl")

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const OUT_DIR = mkpath(get(ENV, "DOC_OUT", joinpath(REPO_ROOT, "document_results")))

write_footnotes_markdown(OUT_DIR)

present = filter(c -> isfile(joinpath(OUT_DIR, "$(c.slug).mp4")), CHAPTERS)
isempty(present) && error("No chapter MP4s found in $OUT_DIR")

list_file = joinpath(OUT_DIR, "chapters.txt")
open(list_file, "w") do io
    for c in present
        println(io, "file '$(c.slug).mp4'")
    end
end

master = joinpath(OUT_DIR, "visdyn_documentary.mp4")
FFMPEG_jll.ffmpeg() do f
    cmd = Cmd([f, "-y", "-loglevel", "error",
               "-f", "concat", "-safe", "0",
               "-i", list_file,
               "-c", "copy",
               "-movflags", "+faststart",
               master])
    run(cmd)
end
println("[Assembled] $master ($(length(present))/$(length(CHAPTERS)) chapters, $(round(filesize(master)/1e6, digits=2)) MB)")
println("[Footnotes] $(joinpath(OUT_DIR, "footnotes.md"))")
