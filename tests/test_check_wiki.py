from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from scripts.check_wiki import check_repository


class WikiCheckTests(unittest.TestCase):
    def _root(self) -> tuple[tempfile.TemporaryDirectory[str], Path]:
        temporary = tempfile.TemporaryDirectory()
        root = Path(temporary.name)
        (root / "docs" / "wiki").mkdir(parents=True)
        return temporary, root

    def test_valid_readme_and_wiki_links_pass(self) -> None:
        temporary, root = self._root()
        self.addCleanup(temporary.cleanup)
        (root / "README.md").write_text(
            "# Project\n\n[Wiki](docs/wiki/README.md)\n", encoding="utf-8"
        )
        (root / "docs" / "wiki" / "README.md").write_text(
            "# Wiki\n\n[Claims](claims.md)\n", encoding="utf-8"
        )
        (root / "docs" / "wiki" / "claims.md").write_text(
            "# Claims\n", encoding="utf-8"
        )

        files, issues = check_repository(root)

        self.assertEqual(len(files), 3)
        self.assertEqual(issues, ())

    def test_missing_links_and_formatting_errors_are_reported(self) -> None:
        temporary, root = self._root()
        self.addCleanup(temporary.cleanup)
        (root / "README.md").write_text(
            "# Project  \n\n[Missing](docs/wiki/missing.md)\n\n```text\n",
            encoding="utf-8",
        )
        (root / "docs" / "wiki" / "README.md").write_text(
            "# Wiki", encoding="utf-8"
        )

        _files, issues = check_repository(root)
        kinds = {issue.kind for issue in issues}

        self.assertEqual(
            kinds,
            {"final-newline", "missing-link", "trailing-whitespace", "unbalanced-fence"},
        )

    def test_trailing_blank_line_is_reported(self) -> None:
        temporary, root = self._root()
        self.addCleanup(temporary.cleanup)
        (root / "README.md").write_text("# Project\n\n", encoding="utf-8")
        (root / "docs" / "wiki" / "README.md").write_text(
            "# Wiki\n", encoding="utf-8"
        )

        _files, issues = check_repository(root)

        self.assertEqual({issue.kind for issue in issues}, {"final-blank-line"})


if __name__ == "__main__":
    unittest.main()
