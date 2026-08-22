#!/usr/bin/env python3
"""Validate the project Wiki and its README entry point."""

from __future__ import annotations

import argparse
import re
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote, urlsplit

_MARKDOWN_LINK = re.compile(r"\[[^\]]*\]\(([^)]+)\)")
_FENCE_PREFIXES = ("```", "~~~")


@dataclass(frozen=True)
class CheckIssue:
    path: Path
    line: int
    kind: str
    message: str

    def render(self, root: Path) -> str:
        try:
            display = self.path.relative_to(root)
        except ValueError:
            display = self.path
        return f"{display}:{self.line}: {self.kind}: {self.message}"


def markdown_files(root: Path) -> tuple[Path, ...]:
    """Return the README and Wiki Markdown files in deterministic order."""
    return (root / "README.md", *sorted((root / "docs" / "wiki").glob("*.md")))


def _destination(raw: str) -> str:
    value = raw.strip()
    if not value:
        return ""
    if value.startswith("<") and ">" in value:
        return value[1 : value.index(">")]
    return value.split(maxsplit=1)[0]


def _line_number(text: str, offset: int) -> int:
    return text.count("\n", 0, offset) + 1


def check_markdown(path: Path, root: Path) -> list[CheckIssue]:
    """Check one Markdown file for stable formatting and local links."""
    issues: list[CheckIssue] = []
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as error:
        return [CheckIssue(path, 1, "unreadable", str(error))]

    if not text.endswith("\n"):
        issues.append(
            CheckIssue(
                path,
                max(1, len(text.splitlines())),
                "final-newline",
                "file must end with one newline",
            )
        )
    elif text.endswith("\n\n"):
        issues.append(
            CheckIssue(
                path,
                max(1, len(text.splitlines())),
                "final-blank-line",
                "remove the blank line at end of file",
            )
        )

    for line_number, line in enumerate(text.splitlines(), 1):
        if line.rstrip(" \t") != line:
            issues.append(
                CheckIssue(
                    path,
                    line_number,
                    "trailing-whitespace",
                    "remove trailing spaces or tabs",
                )
            )

    fence_count = sum(
        line.lstrip().startswith(_FENCE_PREFIXES) for line in text.splitlines()
    )
    if fence_count % 2:
        issues.append(
            CheckIssue(
                path,
                1,
                "unbalanced-fence",
                "fenced code blocks are not balanced",
            )
        )

    for match in _MARKDOWN_LINK.finditer(text):
        destination = _destination(match.group(1))
        parsed = urlsplit(destination)
        if parsed.scheme or parsed.netloc or not parsed.path:
            continue
        relative = Path(unquote(parsed.path))
        target = (
            root / str(relative).lstrip("/")
            if relative.is_absolute()
            else path.parent / relative
        ).resolve()
        if not target.exists():
            issues.append(
                CheckIssue(
                    path,
                    _line_number(text, match.start()),
                    "missing-link",
                    f"local target does not exist: {destination}",
                )
            )
    return issues


def check_repository(root: Path) -> tuple[tuple[Path, ...], tuple[CheckIssue, ...]]:
    """Check every maintained Wiki entry point under ``root``."""
    files = markdown_files(root)
    issues: list[CheckIssue] = []
    if not (root / "docs" / "wiki").is_dir():
        issues.append(
            CheckIssue(
                root / "docs" / "wiki",
                1,
                "missing-wiki",
                "Wiki directory does not exist",
            )
        )
    for path in files:
        issues.extend(check_markdown(path, root))
    return files, tuple(issues)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="repository root (defaults to the script's parent repository)",
    )
    args = parser.parse_args(argv)
    root = args.root.resolve()
    files, issues = check_repository(root)
    print(f"checked {len(files)} Markdown files; issues={len(issues)}")
    for issue in issues:
        print(issue.render(root))
    return 1 if issues else 0


if __name__ == "__main__":
    raise SystemExit(main())
