"""Reproduce the six TEM-view physics checks."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
DEPS = ROOT / ".dependencies"
KIT = "TEM-view-hackathon-2026"
SIM = "TEM-view"
PINS = {
    KIT: "8cc3755640e0c2b881a4c56113390a2a989ed2cc",
    SIM: "54f8bba11a448ea0872020695580ede2923d27b8",
}
TREES = {
    KIT: "d852ee2910290560eff7b641cefca5357763e5ca",
    SIM: "c69ebe22bfd61582347e727724114a0ff920404a",
}
CHECKS = ("pupil", "haadf", "spatial", "tilt", "coherence", "calibration")


def git(path, *args):
    return subprocess.check_output(["git", "-C", str(path), *args], text=True).strip()


def verify(root):
    for name, pin in PINS.items():
        path = root / name
        if not (path / ".git").is_dir():
            raise SystemExit("Missing dependencies. Run python run.py setup first.")
        if (
            git(path, "rev-parse", "HEAD") != pin
            or git(path, "write-tree") != TREES[name]
            or git(path, "diff", "--name-only")
            or git(path, "ls-files", "--others", "--exclude-standard")
        ):
            raise SystemExit(f"Unexpected checkout or modifications in {path}")
    if (root / KIT / "TEMVIEW_COMMIT").read_text().strip() != PINS[SIM]:
        raise SystemExit("The kit specifies a different simulator revision.")


def setup():
    if not DEPS.exists():
        with tempfile.TemporaryDirectory(dir=ROOT) as temp:
            root = Path(temp) / "download"
            for name, pin in PINS.items():
                target = root / name
                target.mkdir(parents=True)
                print(f"Fetching {name} {pin}", flush=True)
                git(target, "init", "-q")
                git(target, "config", "core.autocrlf", "false")
                git(
                    target,
                    "fetch",
                    "--depth=1",
                    f"https://github.com/Advanced-EM/{name}.git",
                    pin,
                )
                git(target, "checkout", "-q", "--detach", pin)
            for patch in sorted(
                (root / KIT / "kit/temview_kit/patches").glob("*.patch")
            ):
                git(root / SIM, "apply", "--index", str(patch))
            verify(root)
            root.rename(DEPS)
    verify(DEPS)
    print("Both revisions and the official kit patch verified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("setup", help="Download and verify the pinned kit and simulator")
    sub.add_parser("test", help="Run the regression tests")
    audit = sub.add_parser("audit", help="Run all checks or select one")
    audit.add_argument("out", type=Path, help="New output directory")
    audit.add_argument("--only", choices=CHECKS)
    viewer = sub.add_parser(
        "viewer", help="Rebuild the offline viewer from fresh acquisitions"
    )
    viewer.add_argument("out", type=Path, help="New output directory")
    args = parser.parse_args()
    if args.command in ("audit", "viewer") and args.out.exists():
        parser.error("Choose a new output directory.")
    version = subprocess.check_output(
        ["node", "-p", "process.versions.node"], text=True
    ).strip()
    if tuple(map(int, version.split(".")[:2])) < (22, 15):
        parser.error("Use Node.js 22.15 or later (tested with 22.24).")
    if args.command == "setup":
        setup()
        return
    verify(DEPS)
    env = dict(
        os.environ,
        TEMVIEW_ROOT=str(DEPS / SIM),
        PYTHONPATH=os.pathsep.join(map(str, [ROOT / "src", DEPS / KIT / "kit"])),
        PYTHONNOUSERSITE="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    env.pop("NODE_OPTIONS", None)
    command = (
        ["-m", "unittest", "discover", "-v", "-s", "tests"]
        if args.command == "test"
        else [
            "src/viewer.py" if args.command == "viewer" else "src/audit.py",
            str(args.out.resolve()),
            *([args.only] if getattr(args, "only", None) else CHECKS),
        ]
    )
    raise SystemExit(subprocess.call([sys.executable, *command], env=env, cwd=ROOT))


if __name__ == "__main__":
    main()
