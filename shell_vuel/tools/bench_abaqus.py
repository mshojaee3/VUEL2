#!/usr/bin/env python3
"""Time the build Abaqus runs: bench_pann and time_vuel on amalgamated.for.

`just example bench_pann` and `just example time_vuel` time the fpm build:
double precision, the default materials, one module per file. Abaqus compiles
one amalgamated.for with the simulation's materials, usually in single
precision, and inlining across modules happens only there. This script builds
the two timing drivers the way Abaqus builds the subroutine and runs them
pinned to one P-core.

    just bench-abaqus <materials.json> <single|double>

The recipe writes the amalgamated file first, with the given materials, and
loads oneAPI, so ifort is on PATH here. Steps, all in the build directory:

1. Write the vaba_param.inc of the precision. The Abaqus job driver stages the
   matching one next to the source it compiles; kinds.wp takes its kind from
   it.
2. Compile amalgamated.for with the compile line of a job whose abaqus_v6.env
   filters the flags. That is ABAQUS_JOB_FFLAGS, which the justfile exports as
   a copy of that `compile_fortran` minus `/c`, `%P` and `/include:%I`.
3. Compile the drivers from example/ with the same flags and link each against
   amalgamated.obj. Both get stubs for the utilities vexternaldb calls, and
   bench_pann one for xplb_abqerr, which Abaqus provides and amalgamated.obj
   references; time_vuel defines its own xplb_abqerr.
4. Run both with this process's affinity set to one logical processor of a
   P-core. Child processes inherit the affinity mask.
"""

from __future__ import annotations

import argparse
import ctypes
import os
import shlex
import subprocess
import sys
from ctypes import wintypes
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXAMPLE_DIR = ROOT / "example"

#: The bodies of Abaqus's vaba_param_sp.inc and vaba_param_dp.inc.
VABA_PARAM = {
    "single": "      implicit real (a-h,o-z)\n"
              "      parameter (j_sys_Dimension = 1)\n"
              "      parameter( maxblk = 512 )\n",
    "double": "      implicit double precision (a-h,o-z)\n"
              "      parameter (j_sys_Dimension = 2)\n"
              "      parameter( maxblk = 512 )\n",
}

XPLB_ABQERR_STUB = """\
subroutine xplb_abqerr(code, msg, intv, realv, charv)
  !! Stub for the Abaqus message routine, which amalgamated.obj references.
  implicit none
  integer, intent(in) :: code
  character(len=*), intent(in) :: msg
  integer, intent(in) :: intv(*)
  double precision, intent(in) :: realv(*)
  character(len=8), intent(in) :: charv(*)
end subroutine
"""

#: Stubs for the Abaqus utilities vexternaldb in amalgamated.obj references.
#: The drivers never call vexternaldb, so these only have to link.
UTILITY_STUBS = """\
integer function getnumthreads()
  implicit none
  getnumthreads = 1
end function

integer function get_thread_id()
  implicit none
  get_thread_id = 0
end function

subroutine vgetoutdir(outdir, lenoutdir)
  implicit none
  character(len=256), intent(out) :: outdir
  integer, intent(out) :: lenoutdir
  outdir = '.'
  lenoutdir = 1
end subroutine

subroutine vgetjobname(jobname, lenjobname)
  implicit none
  character(len=256), intent(out) :: jobname
  integer, intent(out) :: lenjobname
  jobname = 'bench'
  lenjobname = 5
end subroutine

subroutine vgetrank(kprocessnum)
  implicit none
  integer, intent(out) :: kprocessnum
  kprocessnum = 0
end subroutine
"""

#: Each driver, and the extra sources it is linked with.
DRIVERS = {
    "bench_pann": ["xplb_abqerr_stub.f90", "utility_stubs.f90"],
    "time_vuel": ["utility_stubs.f90"],
}


def compile_flags() -> list[str]:
    """A job's compile line without `/c`, the source and its include dir."""
    flags = os.environ.get("ABAQUS_JOB_FFLAGS")
    if not flags:
        sys.exit("error: ABAQUS_JOB_FFLAGS is not set; run this through `just bench-abaqus`")
    return shlex.split(flags, posix=False)


def run(cmd: list[str], cwd: Path) -> None:
    print("> " + " ".join(cmd), flush=True)
    result = subprocess.run(cmd, cwd=cwd)
    if result.returncode != 0:
        sys.exit(f"error: command failed with exit code {result.returncode}")


def build(build_dir: Path, precision: str) -> None:
    flags = compile_flags()
    (build_dir / "vaba_param.inc").write_text(VABA_PARAM[precision], newline="\n")
    (build_dir / "xplb_abqerr_stub.f90").write_text(XPLB_ABQERR_STUB, newline="\n")
    (build_dir / "utility_stubs.f90").write_text(UTILITY_STUBS, newline="\n")

    # Objects and modules from a build in the other precision must not be
    # picked up.
    for pattern in ("*.obj", "*.mod", "*.exe"):
        for path in build_dir.glob(pattern):
            path.unlink()

    run(["ifort", *flags, "/c", "amalgamated.for"], build_dir)
    for name, extra in DRIVERS.items():
        sources = [str(EXAMPLE_DIR / f"{name}.f90"), *extra]
        run(["ifort", *flags, "/c", *sources], build_dir)
        objects = [f"{name}.obj", "amalgamated.obj",
                   *(Path(s).with_suffix(".obj").name for s in extra)]
        run(["ifort", *flags, *objects, f"/exe:{name}.exe"], build_dir)


class _CpuSet(ctypes.Structure):
    """The CpuSet member of SYSTEM_CPU_SET_INFORMATION."""
    _fields_ = [
        ("Id", wintypes.DWORD),
        ("Group", wintypes.WORD),
        ("LogicalProcessorIndex", ctypes.c_ubyte),
        ("CoreIndex", ctypes.c_ubyte),
        ("LastLevelCacheIndex", ctypes.c_ubyte),
        ("NumaNodeIndex", ctypes.c_ubyte),
        ("EfficiencyClass", ctypes.c_ubyte),
        ("AllFlags", ctypes.c_ubyte),
        ("SchedulingClass", wintypes.DWORD),
        ("AllocationTag", ctypes.c_uint64),
    ]


class _CpuSetInformation(ctypes.Structure):
    _fields_ = [("Size", wintypes.DWORD), ("Type", wintypes.DWORD), ("CpuSet", _CpuSet)]


def performance_cpu() -> int:
    """The lowest-numbered logical processor of a P-core.

    P-cores have the highest EfficiencyClass. The core that holds logical
    processor 0 is skipped, because the OS puts much of its own work there.
    """
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    length = wintypes.ULONG(0)
    kernel32.GetSystemCpuSetInformation(None, 0, ctypes.byref(length), None, 0)
    buffer = ctypes.create_string_buffer(length.value)
    if not kernel32.GetSystemCpuSetInformation(buffer, length, ctypes.byref(length), None, 0):
        raise ctypes.WinError(ctypes.get_last_error())

    cpus = []
    offset = 0
    while offset < length.value:
        info = _CpuSetInformation.from_buffer_copy(buffer, offset)
        if info.CpuSet.Group == 0:
            cpus.append(info.CpuSet)
        offset += info.Size

    fastest = max(c.EfficiencyClass for c in cpus)
    core_of_cpu0 = next(c.CoreIndex for c in cpus if c.LogicalProcessorIndex == 0)
    candidates = sorted((c for c in cpus
                         if c.EfficiencyClass == fastest and c.CoreIndex != core_of_cpu0),
                        key=lambda c: c.LogicalProcessorIndex)
    if not candidates:
        candidates = [c for c in cpus if c.EfficiencyClass == fastest]
    return candidates[0].LogicalProcessorIndex


def pin(cpu: int) -> None:
    """Restrict this process, and so every child it starts, to `cpu`."""
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.GetCurrentProcess.restype = wintypes.HANDLE
    kernel32.SetProcessAffinityMask.argtypes = [wintypes.HANDLE, ctypes.c_size_t]
    if not kernel32.SetProcessAffinityMask(kernel32.GetCurrentProcess(), 1 << cpu):
        raise ctypes.WinError(ctypes.get_last_error())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--build-dir", type=Path, required=True,
                        help="directory holding amalgamated.for; the build goes there too")
    parser.add_argument("--precision", choices=sorted(VABA_PARAM), required=True,
                        help="the Abaqus/Explicit precision to build for")
    parser.add_argument("--cpu", type=int, default=None,
                        help="logical processor to pin to (default: one of a P-core)")
    parser.add_argument("--materials", default="",
                        help="the materials.json compiled in, for the report only")
    args = parser.parse_args(argv)

    build_dir = args.build_dir.resolve()
    if not (build_dir / "amalgamated.for").is_file():
        sys.exit(f"error: {build_dir / 'amalgamated.for'} not found")

    build(build_dir, args.precision)

    cpu = performance_cpu() if args.cpu is None else args.cpu
    pin(cpu)
    print(f"\nmaterials: {args.materials}\nprecision: {args.precision}\n"
          f"pinned to logical processor {cpu}\n", flush=True)
    for name in DRIVERS:
        run([str(build_dir / f"{name}.exe")], build_dir)
        print(flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
