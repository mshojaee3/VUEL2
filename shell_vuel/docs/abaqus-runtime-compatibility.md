# Abaqus / Intel Fortran runtime compatibility

What actually caused the `SemiCyl_VUEL` packager to fail silently, how to
manually diagnose the same class of problem again in the future, where things
stand for Abaqus 2019x, and how to catch this kind of issue before it reaches
Abaqus.

Written after diagnosing and fixing the failure end-to-end (working build
confirmed under Abaqus 2023). Abaqus 2019x is not fixed yet — see [§3](#3-status-and-outlook-for-abaqus-2019x).

## Contents

1. [What actually went wrong](#1-what-actually-went-wrong)
2. [How to manually diagnose this again](#2-how-to-manually-diagnose-this-again)
3. [Status and outlook for Abaqus 2019x](#3-status-and-outlook-for-abaqus-2019x)
4. [Catching this before running Abaqus](#4-catching-this-before-running-abaqus)
5. [Symbol cheat sheet](#5-symbol-cheat-sheet)

---

## 1. What actually went wrong

### 1.1 The symptom

`abaqus job=... user=...dist\amalgamated.for` would compile and link the user
subroutine DLL without error, then fail immediately in the next stage:

```
Begin Abaqus/Explicit Packager
Run package_dp.exe
Abaqus Error: Abaqus/Explicit Packager exited with an error - Please see the
status file for possible error messages if the file exists.
```

No `.sta` file was created. No message reached `.dat`, `.log`, or any other
job output file. No Windows "Application Error" event was logged, and no
`.dmp` crash dump was produced. Every lead that would normally explain a
crash — a bad input, a bug in `VUEL`, a bug in the material-loading code —
turned out to be a dead end: the failure reproduced identically with the PANN
material disabled, with `/QaxAVX` removed, and with a guaranteed-safe
`fatal()` rewrite. Nothing in `shell_vuel`'s own logic was ever reached.

### 1.2 The real mechanism: a DLL that fails to *load*, not a crash

`package_dp.exe` was never crashing. It was failing an entirely ordinary
`LoadLibrary` call on the freshly built `explicitU-D.dll`, before either of
its entry points (`VUEL`, `VEXTERNALDB`) ever ran. This was confirmed
directly: capturing the exact DLL Abaqus built (Abaqus deletes it from the
job directory within seconds of using it — see
[§2 step 2](#step-2-capture-the-dll-abaqus-deletes-it-almost-immediately))
and loading it with `kernel32!LoadLibrary` from a plain script reproduced
`ERROR_PROC_NOT_FOUND` (Win32 error 127) outside of Abaqus entirely.

That failure mode — the *whole DLL* refusing to load because of *one missing
function inside one of its dependencies* — is a direct consequence of how
Windows resolves a loaded module's own dependencies:

> When a process loads a DLL, and that DLL itself depends on other DLLs (by
> filename, e.g. `libifcoremd.dll`), Windows searches for each of those
> dependencies starting with **the directory the loading executable lives
> in**, before it ever looks at `PATH`.

`package_dp.exe` lives inside Abaqus's own installation (`.../code/bin/`),
and Abaqus ships its **own bundled copies** of the Intel Fortran runtime DLLs
in that exact directory — `libifcoremd.dll`, `libmmd.dll`,
`libifportmd.dll`. Those filenames are identical to the ones your compiler's
own redistributable copies use. Windows always finds Abaqus's own copies
first, **regardless of what's on `PATH`**, regardless of what compiler built
`explicitU-D.dll`, and regardless of any `abaqus_v6.env` override.

The versions genuinely differ:

| Runtime source | `libifcoremd.dll` / `libifportmd.dll` version |
|---|---|
| Abaqus 2019x, bundled | **16.0** |
| Abaqus 2023, bundled | **19.0** |
| Intel oneAPI 2021.6.0 (this project's compiler) | **20.0** |

A DLL built with a *newer* compiler generation can reference runtime
entry points that simply don't exist in an *older* bundled runtime, and vice
versa isn't the concern — Abaqus's own copy is always what actually gets
loaded. The fix has nothing to do with "your code is wrong"; it's a pure
binary-compatibility question between the compiler used to build the
subroutine DLL and whichever Abaqus release will load it.

### 1.3 The two things that fixed the linking step (necessary, not sufficient)

Before any of the above was diagnosed, an *earlier*, more obvious failure —
`LNK2005: for_allocate already defined ... libifcoremt.lib ... LIBIFCOREMD.LIB`
— was fixed by adding to `compile_fortran` in `simulations/*/abaqus_v6.env`:

```
/threads /libs:dll
```

This forces ifort to request the **dynamic** Fortran runtime, matching what
Abaqus's own `link_sl` already hardcodes (`/DEFAULTLIB:LIBIFCOREMD.LIB`).
Without it, ifort's default (for this compiler generation) is to link the
*static* runtime, which conflicts with `link_sl`'s forced dynamic linkage —
a link-time error, distinct from (and a prerequisite to reaching) the
load-time problem described above.

**This flag is still required and should stay.** It just isn't sufficient by
itself: it gets you a DLL that *links* successfully, but doesn't guarantee it
*loads* successfully in a given Abaqus release.

### 1.4 What was actually missing, concretely

Diffing the compiled DLL's needed imports against what Abaqus's own bundled
runtime DLLs actually export (method in [§2](#2-how-to-manually-diagnose-this-again))
turned up four missing symbols, in two unrelated categories:

| Symbol | Missing from | Caused by |
|---|---|---|
| `for_error_stop_quiet` | 2019x, 2023 | any `error stop`, however phrased |
| `for_stop_core_quiet` | 2019x, 2023 | any `stop`, however phrased (incl. `stop 1`, added while debugging) |
| `TRACEBACKQQ` | 2019x, 2023 | `use ifcore, only: tracebackqq` (in a library's exception handler) |
| `for_realloc_lhs` | 2019x **only** | automatic reallocation on assignment, i.e. plain `allocatable_var = expr` |

The first three were fixed by removing `stop`/`error stop`/`tracebackqq`
from every place they occurred in the amalgamated build.

`for_realloc_lhs` is qualitatively different and is why Abaqus 2019x is
**not yet fixed** — see [§3](#3-status-and-outlook-for-abaqus-2019x).

### 1.5 Why Windows never reported any of this

Two things made this failure look like a total black box at first:

- **Import binding is eager, not lazy.** Windows resolves *every* entry in a
  DLL's import table when the DLL is loaded, not on first call. A `stop`
  statement sitting in a branch that would never actually execute (an
  internal "this should be impossible" assertion, say) is still enough to
  block the entire DLL from loading, because the *symbol reference* exists
  in the compiled code even though the *code path* never runs.
- **Abaqus swallows the `LoadLibrary` failure itself.** It doesn't propagate
  as an unhandled Windows exception (confirmed via the Windows Event Log:
  no "Application Error" entry was ever logged for `package_dp.exe`), so
  there's no crash dump, no stack trace, nothing for Abaqus's own error
  reporting to describe beyond "exited with an error."

---

## 2. How to manually diagnose this again

If a compiled subroutine DLL links successfully but Abaqus (packager,
precompiler, or solver — any stage that has to load it) fails immediately
afterward with a generic, message-less error and no `.sta`/`.msg` content,
suspect this exact failure class before anything else. Here is the method,
in order of how cheap each step is.

### Step 0 — recognize the symptom

- Compile and link both succeeded (check the `.log`).
- The failing stage fails **within about a second** of starting.
- No `.sta` file is created (or it stops mid-write with nothing useful).
- No `.dmp` / `fort.*` crash artifacts appear (check the job directory
  immediately — Abaqus/CAE crashes *do* leave these; a DLL-load failure
  doesn't).
- Windows Event Viewer → Application log has no "Application Error" entry
  for the failing `.exe` around that timestamp:
  ```powershell
  Get-WinEvent -FilterHashtable @{LogName='Application'; StartTime=(Get-Date).AddMinutes(-5)} |
      Where-Object { $_.ProviderName -match 'Application Error' }
  ```
  All four together is close to a fingerprint for "DLL failed to load," not
  "code crashed."

### Step 1 — get the *real*, expanded link command

`abaqus info=environment` only shows the raw `link_sl` template
(`%E`/%F`/`%A`/`%L`/`%B` still literal placeholders). To see what Abaqus
actually substitutes, intercept the linker with a one-line wrapper and point
`link_sl` at it from a local `abaqus_v6.env`:

```bat
@echo off
echo %* >> "%~dp0linkargs.log"
"C:\Program Files\Microsoft Visual Studio\<version>\...\link.exe" %*
```

```
link_sl = ('C:\path\to\linkwrap.bat'
           ' /nologo /NOENTRY /INCREMENTAL:NO /subsystem:console /machine:AMD64'
           ' /NODEFAULTLIB:LIBC.LIB /NODEFAULTLIB:LIBCMT.LIB /DEFAULTLIB:OLDNAMES.LIB'
           ' /DEFAULTLIB:LIBIFCOREMD.LIB /DEFAULTLIB:LIBIFPORTMD.LIB /DEFAULTLIB:LIBMMD.LIB'
           ' /DEFAULTLIB:kernel32.lib /DEFAULTLIB:user32.lib /DEFAULTLIB:advapi32.lib'
           ' /FIXED:NO /dll /def:%E /out:%U %F %A %L %B'
           ' oldnames.lib user32.lib ws2_32.lib netapi32.lib advapi32.lib msvcrt.lib vcruntime.lib ucrt.lib')
```

(Copy the base string from `abaqus info=environment`'s own `link_sl` output
for whichever Abaqus version you're targeting — only the program name at the
front changes.) Resubmit the job; `linkargs.log` now has the fully expanded
command, including what `%A`/`%L`/`%E` actually resolved to (Abaqus's own
support libraries and the generated `.def` file).

### Step 2 — capture the DLL (Abaqus deletes it almost immediately)

Extend the same wrapper to copy the linker's output somewhere persistent
right after linking:

```bat
"C:\...\link.exe" %*
copy /y explicitU-D.dll "C:\somewhere\persistent\captured.dll"
```

### Step 3 — test loading it directly, outside Abaqus

```powershell
Add-Type -Namespace Win32 -Name Native -MemberDefinition @'
[DllImport("kernel32.dll", SetLastError=true, CharSet=CharSet.Ansi)]
public static extern IntPtr LoadLibrary(string lpFileName);
[DllImport("kernel32.dll")]
public static extern uint GetLastError();
'@
$env:PATH = "C:\path\to\Abaqus\code\bin;" + $env:PATH   # match Abaqus's own search order
$h = [Win32.Native]::LoadLibrary("C:\somewhere\persistent\captured.dll")
if ($h -eq [IntPtr]::Zero) { "FAILED, GetLastError=$([Win32.Native]::GetLastError())" }
else { "loaded OK" }
```

**Prepend Abaqus's own `bin` directory to `PATH` before testing** — this
matters. Without it you may get `ERROR_MOD_NOT_FOUND` (126, a whole
dependency file not found at all) instead of the real
`ERROR_PROC_NOT_FOUND` (127, a file *was* found but is missing a specific
export), because your session's `PATH` won't have Abaqus's bundled runtime
on it the way `package_dp.exe`'s own process does.

- **126 / `ERROR_MOD_NOT_FOUND`**: an entire dependency DLL can't be found.
  Check `dumpbin /dependents captured.dll` and make sure each one is
  reachable from wherever the real Abaqus process would look.
- **127 / `ERROR_PROC_NOT_FOUND`**: a dependency *was* found, but doesn't
  export something the DLL needs. This is the interesting case — go to
  Step 4.

### Step 4 — find the exact missing symbol

```powershell
dumpbin /dependents captured.dll        # which DLLs does it need?
dumpbin /imports captured.dll           # ...and which functions from each?
dumpbin /exports "C:\...\Abaqus\code\bin\libifcoremd.dll"   # what does Abaqus's own copy actually have?
```

Extract the function-name column from each (the last whitespace-separated
field on lines shaped like `123  45  0060AB00  symbol_name`), then diff:

```bash
comm -23 <(sort -u needed.txt) <(sort -u have.txt)
```

Whatever's left is genuinely missing. Three or four symbols, typically —
this is a precise, short list, not a mystery.

### Step 5 — map the symbol name to a Fortran construct

See the [cheat sheet](#5-symbol-cheat-sheet) below. Intel's runtime symbol
names are systematic enough to reverse-engineer which language feature
generated the call.

### Step 6 — find it in the *amalgamated* source, not just `src/`

```bash
grep -n "error stop\|^\s*stop \|TRACEBACKQQ" -i dist/amalgamated.for
```

Check the amalgamated file, not only your own `src/` — the fypp-generated
sources under `src/_generated/` end up in it too, and because import binding
is eager (§1.5), it doesn't matter whether that code path is ever actually
reached at runtime.

§4 shows how to run steps 4–6 against the amalgamated source without
submitting an Abaqus job at all.

---

## 3. Status and outlook for Abaqus 2019x

**Current state:** confirmed working end-to-end under **Abaqus 2023**
(`abq2023`) — full 20-frame explicit run of `SemiCyl_VUEL` completed
successfully. **Not yet working under Abaqus 2019x**, which is the actual
target platform. The one remaining blocker is `for_realloc_lhs`.

### Why this one is different from the other three

`for_error_stop_quiet` / `for_stop_core_quiet` / `TRACEBACKQQ` all trace back
to a handful of explicit statements (`stop`, `error stop`,
`use ifcore, only: tracebackqq`) that could be found and removed. Automatic
reallocation on assignment is not a statement you opt into — it's standard
Fortran 2003 semantics that the compiler applies to *every* plain assignment
into an `allocatable` variable when the shapes might differ:

```fortran
character(len=:), allocatable :: msg
msg = 'something'              ! <- this. Every time, implicitly.
```

This pattern appears constantly in `shell_vuel`'s own source (every
`ok`/`msg` error-reporting routine). It is not confined to three or four call
sites the way `error stop` was — eliminating it project-wide would mean
replacing essentially every allocatable assignment with manual
`allocate` + element-wise copy. That's not a reasonable patch; it would be
closer to a rewrite.

### Options, roughly in order of practicality

1. **Build with a compiler generation whose runtime matches what Abaqus
   2019x bundles (v16.0).** This is the actually-supported path — Abaqus
   publishes a certified compiler version per release (SIMULIA's own
   "Site Certification" / hardware-and-software matrix, on the 3DS support
   portal; not something bundled locally with the install, so it needs
   checking there directly). Whatever that certified version is for 2019x on
   Windows, it predates `for_realloc_lhs` (or generates equivalent inline
   code some other way) and would not have this problem in the first place.
   This is the only option that doesn't require choosing between "rewrite
   large parts of the codebase" and "target 2023 instead."
2. **Check whether Abaqus 2019x has a compiler-support update.** Some Abaqus
   releases got later patches that bundle a newer bundled runtime for
   exactly this kind of forward-compatibility reason. Worth a specific
   question to SIMULIA support before assuming 2019x is permanently stuck at
   v16.0.
3. **Target Abaqus 2023 (or newer) instead**, if that's organizationally
   possible. Already confirmed working, with no further code changes needed.
   Only worth ruling out explicitly if 2019x is truly required (license
   terms, site validation, a downstream tool that only accepts a 2019x
   `.odb`, etc.) — the "ultimate goal" framing suggests it might be, in
   which case this is a fallback, not the answer.
4. **Ask Intel/upstream whether an older ifort's calling convention for
   allocatable reassignment can be forced from a newer compiler** (e.g. some
   `/Qauto`/ABI-compatibility flag), so a modern compiler could be told to
   never emit `for_realloc_lhs` calls. Not confirmed to exist; would need
   testing against Intel's own documentation for the exact oneAPI version in
   use. Listed for completeness, not as a recommendation — flags that change
   core assignment semantics are exactly the kind of thing worth being
   suspicious of if found.

None of these are things this session could resolve alone (they need either
an old compiler install or a SIMULIA support answer this environment doesn't
have). As soon as either a matching compiler or an updated bundled runtime is
available, the object-file check in §4 confirms whether the remaining gap is
closed — no need to repeat the full diagnosis from §2.

---

## 4. Catching this before running Abaqus

There is no automated check in the repository any more. Two layers still
catch most of it before a job is ever submitted.

### `just test`: fast everyday feedback

The justfile's `FPM_FFLAGS` mirror Abaqus's own `compile_fortran` line, minus
the three tokens fpm cannot take (`/c`, `%P`, `/include:%I`) and plus
`/libs:dll /threads` for the same reason as §1.3. So `just test` builds and
tests `shell_vuel` with (almost) the flags Abaqus uses, and an accidental
`stop` or similarly risky construct tends to surface during normal
development, long before amalgamation.

It is not a full substitute for the check below, though. `fpm test` compiles
`src/` file by file, links against your compiler's own Intel runtime rather
than Abaqus's bundled copy, and does not use Abaqus's `link_sl`/`.def`-based
link step. A build that passes `just test` can still reference a runtime
symbol Abaqus does not export.

### Checking the amalgamated object file by hand

This runs §2 steps 4–6 against the file that actually ships, without an
Abaqus job. From a cmd window in the project root (`tools\env.bat` puts both
`ifort` and `dumpbin` on `PATH`):

```cmd
just amalgamate
call tools\env.bat
ifort /c /fpp /extend-source /DABQ_WIN86_64 /DABQ_FORTRAN /iface:cref /recursive /Qauto /align:array64byte /Qpc64 /Qprec-div /Qprec-sqrt /Qfma- /fp:precise /Qimf-arch-consistency:true /Qfp-speculation:safe /Qprotect-parens /Qfp-stack-check /reentrancy:threaded /threads /libs:dll /Qinit=snan /Qinit=arrays /QxSSE3 /QaxAVX /include:include /Fo:dist\amalgamated.obj dist\amalgamated.for
```

These are the `compile_fortran` flags from `simulations/*/abaqus_v6.env`;
`/include:include` picks up the double-precision `include/vaba_param.inc`.
Then start PowerShell from that same window (`powershell`, so `dumpbin` stays
on `PATH`), list the Intel runtime routines the object needs, and compare them
with what the target Abaqus release's bundled runtime exports:

```powershell
$needed = dumpbin /symbols dist\amalgamated.obj |
    Where-Object { $_ -match '\bUNDEF\b.*External\s*\|' } |
    ForEach-Object { ($_ -split '\|')[-1].Trim() } |
    Where-Object { $_ -match '^(for_|__for_|f_lanint|TRACEBACKQQ$)' } |
    Sort-Object -Unique

$bin = "C:\path\to\AbaqusInstall\...\code\bin"
$have = foreach ($dll in 'libifcoremd.dll','libmmd.dll','libifportmd.dll') {
    dumpbin /exports (Join-Path $bin $dll) |
        Select-String -Pattern '^\s+\d+\s+[0-9A-Fa-f]+\s+[0-9A-Fa-f]+\s+\S+' |
        ForEach-Object { ($_ -split '\s+')[-1] }
}

$needed | Where-Object { $_ -notin $have }   # anything printed is missing
```

Anything printed would make the DLL fail to load under that release; trace it
with the [cheat sheet](#5-symbol-cheat-sheet). Two limits: this only catches
missing **Intel Fortran runtime** symbols, not a symbol that exists but
behaves differently, and it does not perform Abaqus's real link step. A real
`abaqus job=...` run is still the final word.

`tools/check_abaqus_runtime.ps1` used to automate exactly this against
checked-in export snapshots before it was removed. To recover it, find the
commit that deleted it with
`git log --diff-filter=D -- tools/check_abaqus_runtime.ps1` and run
`git show <that commit>^:shell_vuel/tools/check_abaqus_runtime.ps1`.

---

## 5. Symbol cheat sheet

A quick reference for mapping an Intel Fortran runtime symbol name (as
found via `dumpbin`) back to the Fortran construct that generates a call to
it. Not exhaustive — extend it as new cases are found.

| Symbol pattern | Fortran construct |
|---|---|
| `for_stop_core`, `for_stop_core_quiet` | `stop` (with/without an argument — this compiler always uses the `_quiet` form) |
| `for_error_stop`, `for_error_stop_quiet` | `error stop` (same `_quiet` note) |
| `TRACEBACKQQ` | `use ifcore, only: tracebackqq` — Intel-specific, often pulled in by a library's own error handler, not just direct use |
| `for_alloc_allocatable`, `for_dealloc_allocatable` | an `allocatable` **component of a derived type**, or a polymorphic `class(...), allocatable` variable, being allocated/deallocated |
| `for_allocate`, `for_deallocate`, `for_deallocate_all` | plain `allocate`/`deallocate` on an allocatable array/variable |
| `for_realloc_lhs` | automatic reallocation on assignment: `allocatable_var = expr` where the shape may differ (Fortran 2003 semantics, applies even without an explicit `allocate`) |
| `for_open`, `for_close`, `for_inquire`, `for_backspace`, `for_rewind` | file I/O statements (`open`, `close`, `inquire`, ...) |
| `for_read_seq*`, `for_write_seq*` | formatted/list-directed `read`/`write` |
| `for_cpystr`, `for_cpstr`, `for_concat`, `for_trim`, `for_adjustl`, `for_adjustr`, `for_len_trim`, `for_f90_index`, `for_f90_scan`, `for_f90_verify` | character/string intrinsics and assignment on deferred-length (`character(len=:), allocatable`) strings |
| `for_finalize` | a derived type with a `final` procedure going out of scope |
| `__for_ieee_*` | IEEE arithmetic intrinsics (`ieee_arithmetic` module) |

When in doubt: grep the amalgamated source (`dist/amalgamated.for`) for the
plain-English construct implied by the symbol name, not just your own
`src/` — see [§2 step 6](#step-6-find-it-in-the-amalgamated-source-not-just-src).
