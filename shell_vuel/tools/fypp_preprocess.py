#!/usr/bin/env python3
"""tools/fypp_build.py

fpm has no native fypp support: the manifest's [preprocess.fypp] table is
documented but currently ignored. See
https://github.com/fortran-lang/fpm/issues/78.    

This script stand for that missing feature. It expands every .fypp file under
src/ into src/_generated/, mirroring the directory layout (e.g.
src/material/linear.fypp -> src/_generated/material/linear.f90). The output
has to live under src/ because that is fpm.toml's [library] source-dir, and
fpm does not accept a list of source directories. src/_generated/ is
gitignored, wiped on every run so a deleted template leaves no stale module
behind, and removed by `just clean`.

Usage:
    python3 tools/fypp_preprocess.py --materials-json path/to/materials.json

``--materials-json`` is the one flag that varies between a development build
and a simulation build, so the justfile passes it per recipe rather than
exporting it: under ``cmd.exe /c`` an exported variable cannot be overridden
for a single recipe -- each recipe line is its own process, and in a ``&&``
chain cmd expands ``%VAR%`` before a ``set`` on the same line ever runs. The
remaining, invariant flags (``-M``/``-m``/``-I``) still arrive through the
``FYPP_FLAGS`` environment variable.
"""
import argparse
import os
import pathlib
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
FYPP_SRC_DIR = ROOT / "src"
GENERATED_DIR = FYPP_SRC_DIR / "_generated"

def check_fypp_available() -> str:
    """Check if 'fypp' is available on PATH.

    Returns:
        The fypp executable path.
    """
    
    fypp = shutil.which("fypp")
    if fypp is None:
        sys.exit(
            "error: 'fypp' not found on PATH.\n"
            "       install it with: pip install fypp"
        )
    return fypp

def preprocess(fypp_exe: str, extra_flags: list[str]) -> None:
    """Process .fypp files and save them to 'GENERATED_DIR'."""
    shutil.rmtree(GENERATED_DIR, ignore_errors=True)
    fypp_files = sorted(FYPP_SRC_DIR.rglob("*.fypp"))
    if not fypp_files:
        print(
            f"warning: no .fypp files found in {FYPP_SRC_DIR}",
            file=sys.stderr
        )

    for src in fypp_files:
        dst = (GENERATED_DIR / src.relative_to(FYPP_SRC_DIR)).with_suffix(".f90")
        dst.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([fypp_exe, *extra_flags, str(src), str(dst)], check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--materials-json", required=True, type=pathlib.Path,
        help="the materials.json manifest to compile in; expanded to "
            "-DMATERIALS_JSON='<absolute posix path>'"
    )
    parser.add_argument(
        "--fypp-flags", default=os.environ.get("FYPP_FLAGS", ""),
        help="extra flags forwarded to fypp, e.g. --fypp-flags '-DDEBUG=1' "
            "(falls back to the FYPP_FLAGS env var -- multi-word CLI "
            "values don't survive `just`'s cmd.exe quoting on Windows)"
    )
    args = parser.parse_args()

    materials_json = args.materials_json.resolve()
    if not materials_json.is_file():
        sys.exit(f"error: no materials manifest at {materials_json}")
    # as_posix(): fypp evaluates -DMATERIALS_JSON=... as a Python string
    # literal, where a Windows path's backslashes would be escapes.
    define = f"-DMATERIALS_JSON='{materials_json.as_posix()}'"

    fypp_exe = check_fypp_available()
    preprocess(fypp_exe, [define, *args.fypp_flags.split()])

if __name__ == "__main__":
    main()
