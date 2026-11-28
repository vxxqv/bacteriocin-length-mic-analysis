"""Check that the archive metadata and packaged source are intact."""

import ast
import json
from pathlib import Path
import tokenize
import unittest


ROOT = Path(__file__).resolve().parents[1]


class ArchiveTest(unittest.TestCase):
    def test_deposit_metadata_and_companion_files(self):
        deposit = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
        self.assertTrue(deposit["title"].strip())
        self.assertTrue(deposit["creators"])
        self.assertEqual(deposit["license"].lower(), "mit")
        for relative_path in ("LICENSE.txt", "CITATION.cff", "analysis_package/expanded_cohorts/README.md"):
            with self.subTest(path=relative_path):
                self.assertGreater((ROOT / relative_path).stat().st_size, 0)

    def test_packaged_python_files_parse(self):
        sources = sorted((ROOT / "analysis_package").rglob("*.py"))
        self.assertTrue(sources)
        for path in sources:
            with self.subTest(path=path.relative_to(ROOT)):
                with tokenize.open(path) as source:
                    ast.parse(source.read(), filename=str(path))
