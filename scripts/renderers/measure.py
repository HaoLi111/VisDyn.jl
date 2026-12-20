"""Linux benchmark. Launch one Julia process per backend and grid resolution."""
import csv
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

here = Path(__file__).resolve().parent
out = here.parents[1] / "results/renderers"
out.mkdir(parents=True, exist_ok=True)


def measure(backend, refinement, dest):
    env = dict(os.environ, VISDYN_OUTPUT=str(dest), VISDYN_REFINEMENT=str(refinement))
    start = time.monotonic()
    peak = None
    with subprocess.Popen(["julia", f"--project={here}", str(here / f"{backend}.jl")],
                          env=env) as proc:
        while True:
            pid, status, usage = os.wait4(proc.pid, os.WNOHANG)
            if pid:
                proc.returncode = os.waitstatus_to_exitcode(status)
                break
            if backend == "opengl" and shutil.which("nvidia-smi"):
                result = subprocess.run(["nvidia-smi"], capture_output=True, text=True)
                match = re.search(rf"\b{proc.pid}\s+G\s+.*?([0-9]+)MiB", result.stdout)
                if match:
                    peak = max(peak or 0, int(match[1]))
            time.sleep(.2)
        if proc.returncode:
            raise RuntimeError(f"{backend} failed with exit code {proc.returncode}")
    files = ["nullclines.html"] if backend == "plotly" else [f"{backend}_{d}d.png" for d in (2,3)]
    size = sum((dest / f).stat().st_size for f in files)
    return [backend, refinement, round(time.monotonic()-start, 2),
            round(usage.ru_maxrss/1024, 2), peak, size]


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp, (out / "memory.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["backend","grid_refinement","wall_s","peak_rss_mib",
                         "sampled_gpu_mib","output_bytes"])
        for factor in (1,2):
            for backend in ("opengl","gr","plotly"):
                row = measure(backend, factor, out if factor==1 else Path(tmp))
                writer.writerow(row)
                stream.flush()
                print(row, flush=True)
