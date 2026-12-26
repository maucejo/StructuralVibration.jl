"""Build the documentation of StructuralVibration.jl.

    uv run build.py              build the site in _site/
    uv run build.py --serve      build the site, then rebuild on change and serve it
    uv run build.py --force      re-execute all the code chunks

uv provides the Python environment used by Calepin to run the Julia code through
Jupyter. The Julia packages are those of Project.toml.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def run(*cmd):
    try:
        subprocess.run([str(c) for c in cmd], cwd=ROOT, check=True, env=os.environ | {"CALEPIN_PYTHON": sys.executable})
    except subprocess.CalledProcessError as err:
        sys.exit(err.returncode)
    except KeyboardInterrupt:
        sys.exit(0)


def install_kernel(julia):
    """Register the project Julia kernel in the uv environment only."""
    spec = {
        "display_name": "Julia (StructuralVibration docs)",
        "language": "julia",
        "interrupt_mode": "signal",
        "argv": [julia, "-i", "--color=no", f"--project={ROOT}", str(ROOT / "_lib" / "kernel.jl"), "{connection_file}"],
    }
    path = Path(sys.prefix) / "share" / "jupyter" / "kernels" / "julia" / "kernel.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(spec, indent=2), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--serve", action="store_true", help="watch the sources and serve the site")
    parser.add_argument("--force", action="store_true", help="re-execute all the code chunks")
    args = parser.parse_args()

    if Path(sys.prefix) != ROOT / ".venv":
        sys.exit("Run this script with uv: uv run build.py")

    tools = {name: shutil.which(name) for name in ("calepin", "typst", "julia")}
    missing = [name for name, path in tools.items() if path is None]
    if missing:
        sys.exit(f"Not found on PATH: {', '.join(missing)} (see README.md)")

    install_kernel(tools["julia"])
    run(tools["julia"], f"--project={ROOT}", "-e", "using Pkg; Pkg.instantiate()")

    force = ["--force"] if args.force else []
    run(tools["calepin"], "compile", ROOT, "--strict", *force)
    # The site is already built: GitHub Pages does not have to process it with Jekyll
    (ROOT / "_site" / ".nojekyll").touch()
    if args.serve:
        run(tools["calepin"], "watch", ROOT, "--serve", "--open")


if __name__ == "__main__":
    main()
