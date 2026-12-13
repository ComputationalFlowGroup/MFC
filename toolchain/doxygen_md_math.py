#!/usr/bin/env python3
"""Doxygen input filter: rewrite GitHub math in Markdown to Doxygen math.

The documentation's Markdown is written with GitHub's math syntax, so it renders on the repository's
file pages: `$...$` inline, and a fenced ```math block for display. Doxygen reads neither. This filter
is wired in through FILTER_PATTERNS in docs/Doxyfile.in and converts, on the way in only:

    $...$              ->  \\f$...\\f$
    ```math ... ```    ->  \\f[ ... \\f]

Nothing on disk changes. Text already written in Doxygen's own syntax is left alone, so the generated
pages (parameters.md, case_constraints.md), which come from the toolchain's own \\f$ strings, still work.
Code fences other than `math`, and inline code spans, are passed through untouched, so a shell example
that holds a $ is not mistaken for math.
"""

import re
import sys

INLINE = re.compile(r"(?<!\\)\$([^$\n]+?)(?<!\\)\$")


def _protect(line: str, pattern: re.Pattern, spans: list[str]) -> tuple[str, list[str]]:
    """Replace every match with a placeholder, so the math rules never read inside it."""

    def take(m: re.Match) -> str:
        spans.append(m.group(0))
        return f"\x00{len(spans) - 1}\x00"

    return pattern.sub(take, line), spans


def _protect_code_spans(line: str) -> tuple[str, list[str]]:
    """Replace inline code spans with placeholders so their $ is never read as math."""
    return _protect(line, re.compile(r"`[^`\n]*`"), [])


def _restore(line: str, spans: list[str]) -> str:
    for i, span in enumerate(spans):
        line = line.replace(f"\x00{i}\x00", span)
    return line


DOXY_MATH = re.compile(r"\\f\$.*?\\f\$|\\f\[.*?\\f\]", re.S)


def convert(text: str) -> str:
    out: list[str] = []
    fence: str | None = None  # the info string of the fence we are inside, if any

    for line in text.split("\n"):
        stripped = line.strip()

        if fence is None and stripped.startswith("```"):
            fence = stripped[3:].strip().lower()
            out.append("\\f[" if fence == "math" else line)
            continue

        if fence is not None:
            if stripped.startswith("```"):
                out.append("\\f]" if fence == "math" else line)
                fence = None
            else:
                out.append(line)
            continue

        held, spans = _protect_code_spans(line)
        # Text already in Doxygen's own syntax is masked first: \f$...\f$ holds two $ of its own, so the
        # inline rule would otherwise wrap it a second time. This is what keeps the generated pages, whose
        # math comes from the toolchain's \f$ strings, working through the same filter.
        held, doxy = _protect(held, DOXY_MATH, spans)
        held = INLINE.sub(lambda m: "\\f$" + m.group(1).strip() + "\\f$", held)
        out.append(_restore(held, doxy))

    return "\n".join(out)


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: doxygen_md_math.py <file>", file=sys.stderr)
        return 2
    with open(sys.argv[1], encoding="utf-8") as f:
        sys.stdout.write(convert(f.read()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
