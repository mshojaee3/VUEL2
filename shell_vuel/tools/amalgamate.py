#!/usr/bin/env python3
"""Join Fortran sources into one Abaqus user-subroutine file.

Abaqus compiles exactly one user file, so every module has to be concatenated
ahead of its users and the bare entry-point subroutines (``vuel``,
``vexternaldb``, ...) have to come last.  This script works that order out by
parsing ``module`` / ``use`` statements, so adding a source file never needs an
edit here.  Only the sources the entry points transitively use are emitted.

    python tools/amalgamate.py --src src --out dist/amalgamated.for

``.fypp`` templates are not read: run ``tools/fypp_preprocess.py`` first, which
writes their ``.f90`` expansions to ``src/_generated/``.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

FREE_SUFFIXES = {".f90", ".f95", ".f03", ".f08"}
FIXED_SUFFIXES = {".f", ".for", ".ftn"}

#: Modules supplied by the compiler.  A plain ``use`` of one of these is not a
#: missing source file.
INTRINSIC_MODULES = {
    "iso_fortran_env",
    "iso_c_binding",
    "ieee_arithmetic",
    "ieee_exceptions",
    "ieee_features",
}

RE_MODULE = re.compile(r"^\s*module\s+([a-z_]\w*)\s*$", re.I)
RE_USE = re.compile(
    r"^\s*use\b\s*(?:,\s*(intrinsic|non_intrinsic)\s*)?(?:::)?\s*([a-z_]\w*)", re.I
)
RE_PROGRAM = re.compile(r"^\s*program\s+[a-z_]\w*", re.I)
RE_FORM_DIRECTIVE = re.compile(r"^\s*!dir\$\s+(no)?freeform\b", re.I)


class AmalgamateError(RuntimeError):
    """A problem the caller has to fix in the sources."""


def display_path(path: Path) -> str:
    """``path`` relative to the repository root where possible."""
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return path.as_posix()


def read_text(path: Path) -> str:
    raw = path.read_bytes()
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("latin-1")


def strip_comment(line: str) -> str:
    """Drop a trailing ``!`` comment, respecting character literals."""
    quote = None
    for i, ch in enumerate(line):
        if quote is not None:
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
        elif ch == "!":
            return line[:i]
    return line


def code_lines(text: str, fixed: bool) -> tuple[list[str], bool]:
    """Return the lines that can start a statement, comments removed, and
    whether ``text`` ends in fixed form.

    ``fixed`` is the form implied by the file suffix.  ``!DIR$ NOFREEFORM`` and
    ``!DIR$ FREEFORM`` switch it, as in the mixed-form files this project uses.
    """
    lines = []
    for line in text.splitlines():
        directive = RE_FORM_DIRECTIVE.match(line)
        if directive:
            fixed = directive.group(1) is not None
            continue
        if fixed:
            if not line.strip() or line[0] in "cCdD*":
                continue
            # A non-blank, non-zero column 6 marks a continuation line, which
            # cannot start a new statement.
            if len(line) > 5 and line[5] not in " 0":
                continue
        stripped = strip_comment(line).rstrip()
        if stripped.strip():
            lines.append(stripped)
    return lines, fixed


class Source:
    """One Fortran file and the modules it defines and uses."""

    def __init__(self, path: Path):
        self.path = path
        self.name = display_path(path)
        self.text = read_text(path)
        self.provides: set[str] = set()
        self.uses: set[str] = set()
        self.has_program = False

        lines, self.ends_fixed = code_lines(self.text, path.suffix.lower() in FIXED_SUFFIXES)
        for line in lines:
            if m := RE_MODULE.match(line):
                self.provides.add(m.group(1).lower())
            elif m := RE_USE.match(line):
                if (m.group(1) or "").lower() != "intrinsic":
                    self.uses.add(m.group(2).lower())
            elif RE_PROGRAM.match(line):
                self.has_program = True
        self.uses -= self.provides | INTRINSIC_MODULES

    @property
    def is_entry(self) -> bool:
        """True for a file of bare external subroutines -- the Abaqus hooks."""
        return not self.provides


def discover(roots: list[Path]) -> list[Source]:
    sources = []
    for root in roots:
        if not root.is_dir():
            raise AmalgamateError(f"source directory not found: {root}")
        for path in sorted(root.rglob("*")):
            if path.is_file() and path.suffix.lower() in FREE_SUFFIXES | FIXED_SUFFIXES:
                sources.append(Source(path))
    if not sources:
        raise AmalgamateError("no Fortran sources found under " + ", ".join(map(str, roots)))
    return sources


def build_provider_map(sources: list[Source]) -> dict[str, Source]:
    provider: dict[str, Source] = {}
    for source in sources:
        for module in source.provides:
            if module in provider:
                raise AmalgamateError(
                    f"module '{module}' is defined twice: "
                    f"{provider[module].name} and {source.name}"
                )
            provider[module] = source
    return provider


def prune(sources: list[Source], provider: dict[str, Source]) -> list[Source]:
    """Keep only the sources the entry points transitively use."""
    stack = [s for s in sources if s.is_entry]
    if not stack:
        raise AmalgamateError("no entry-point file (a source defining no module) found")
    keep: set[Source] = set()
    while stack:
        source = stack.pop()
        if source not in keep:
            keep.add(source)
            stack.extend(provider[m] for m in source.uses if m in provider)
    return [s for s in sources if s in keep]


def toposort(sources: list[Source], provider: dict[str, Source]) -> list[Source]:
    """Order ``sources`` so every module comes before the files that use it."""
    order: list[Source] = []
    done: set[Source] = set()

    def visit(source: Source, stack: list[Source]) -> None:
        if source in done:
            return
        if source in stack:
            chain = " -> ".join(s.name for s in stack[stack.index(source):] + [source])
            raise AmalgamateError(f"circular module dependency: {chain}")
        for module in sorted(source.uses):
            if module in provider:
                visit(provider[module], stack + [source])
        done.add(source)
        order.append(source)

    # Visiting every module file before any entry file guarantees the bare
    # external subroutines land at the end: a module can never `use` them.
    for source in sorted(sources, key=lambda s: (s.is_entry, s.name)):
        visit(source, [])
    return order


def render(order: list[Source], roots: list[Path], out_name: str) -> str:
    rule = "!" + "=" * 70
    lines = [
        rule,
        "!  GENERATED FILE -- DO NOT EDIT",
        "!",
        "!  Produced by tools/amalgamate.py from "
        + ", ".join(display_path(r) + "/" for r in roots),
        "!",
        "!  Concatenation order (resolved from module/use statements):",
    ]
    width = max(len(s.name) for s in order)
    for i, source in enumerate(order, 1):
        what = ", ".join(sorted(source.provides)) or "entry points"
        lines.append(f"!    {i:2d}. {source.name:<{width}}  [{what}]")
    lines += ["!", f"!  Build:  abaqus job=<job> user={out_name}", rule, ""]

    # Abaqus/CAE only accepts a user subroutine named .f, .for or .obj -- it
    # rejects .f90 before it ever reaches the compiler, even though the
    # command-line driver takes it. Writing to a fixed-form suffix therefore
    # has to switch the compiler back to free form on the first line; !DIR$ in
    # column 1 is how a directive is spelled in fixed form.
    if Path(out_name).suffix.lower() in FIXED_SUFFIXES:
        lines += ["!DIR$ FREEFORM", ""]

    for source in order:
        lines += ["", "! " + "-" * 69, f"! {source.name}", "! " + "-" * 69]
        lines += source.text.splitlines()
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--src", type=Path, action="append", metavar="DIR",
                        help="directory to scan recursively for Fortran sources "
                             "(default: src; repeatable)")
    parser.add_argument("--out", type=Path, default=ROOT / "dist" / "amalgamated.for",
                        help="output file (default: dist/amalgamated.for)")
    args = parser.parse_args(argv)

    roots = [p.resolve() for p in (args.src or [ROOT / "src"])]
    sources = discover(roots)
    provider = build_provider_map(sources)
    order = toposort(prune(sources, provider), provider)

    for source in order:
        for module in sorted(source.uses - provider.keys()):
            print(f"warning: {source.name} uses module '{module}', "
                  "which no source defines", file=sys.stderr)
        if source.ends_fixed:
            print(f"warning: {source.name} ends in fixed form; "
                  "the next file would be parsed as fixed form", file=sys.stderr)
        if source.has_program:
            print(f"warning: {source.name} contains a PROGRAM unit", file=sys.stderr)

    out = args.out.resolve()
    out_name = display_path(out)
    text = render(order, roots, out_name)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    print(f"wrote {out_name}  ({len(order)} sources, {len(text.splitlines())} lines)")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AmalgamateError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(2)
