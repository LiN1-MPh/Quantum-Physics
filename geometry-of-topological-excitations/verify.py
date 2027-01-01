"""Run the finite examples and optionally rebuild the three preprints offline."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
CHECKS = ROOT / "checks"
PAPERS = ("01-geometric-axioms", "02-supported-loops", "03-transparent-charges")
TESTS = ("check_disks", "check_response", "probes", "check_chain",
         "check_flags", "check_extensions")

def run_tests():
    if os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Unset PYTHONOPTIMIZE so that test assertions run.")
    for name in TESTS:
        print("\n" + name.replace("_", " ").title(), flush=True)
        subprocess.run([sys.executable, "-B", name + ".py"], cwd=CHECKS, check=True)
    print("\nAll finite examples passed.", flush=True)

def build(destination):
    engine = shutil.which("pdflatex")
    if not engine:
        raise SystemExit("Install a full TeX Live distribution to build the papers.")
    destination.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as path:
        stage = Path(path)
        for paper in PAPERS:
            print("Building", paper, flush=True)
            for _ in range(3):
                result = subprocess.run(
                    [engine, "-interaction=nonstopmode", "-halt-on-error",
                     "-file-line-error", "-no-shell-escape",
                     "-output-directory=" + str(stage), paper + ".tex"],
                    cwd=SRC, text=True, errors="replace", stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT)
                if result.returncode:
                    raise SystemExit("\n".join(result.stdout.splitlines()[-35:]))
            log = (stage / (paper + ".log")).read_text(errors="replace")
            flagged = [s for s in log.splitlines() if
                       "undefined references" in s or "Overfull" in s or
                       "LaTeX Warning:" in s or "Missing character:" in s]
            if flagged:
                raise SystemExit("\n".join(flagged))
        for paper in PAPERS:
            shutil.copyfile(stage / (paper + ".pdf"), destination / (paper + ".pdf"))
    print("Rebuilt papers in", destination)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", action="store_true", help="Build PDFs after the tests.")
    parser.add_argument("--figures", action="store_true",
                        help="Regenerate the vector figures with ReportLab.")
    parser.add_argument("--out", type=Path, default=ROOT / "build",
                        help="Use this output directory for rebuilt PDFs.")
    args = parser.parse_args()
    run_tests()
    if args.figures:
        subprocess.run([sys.executable, "-B", "figures.py"], cwd=SRC, check=True)
    if args.pdf:
        build(args.out.resolve())

if __name__ == "__main__":
    main()
