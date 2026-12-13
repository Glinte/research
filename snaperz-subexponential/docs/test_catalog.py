"""Check topic membership, cross-references and stale page detection."""

import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import catalog
else:
    import catalog


class CatalogTests(unittest.TestCase):
    def test_reading_order_and_conflicts(self):
        names = ("rank-a", "rank-b", "rank-c", "fresh")
        notes = {name: Path(name + ".md") for name in names}
        topics = {"packed": {"notes": "rank-b rank-*"}}
        groups, missing = catalog.classify(topics, notes)
        self.assertEqual(list(groups["packed"]), ["rank-b", "rank-a", "rank-c"])
        self.assertEqual(missing, ["fresh"])
        topics["duplicate"] = {"notes": "rank-a"}
        with self.assertRaisesRegex(ValueError, "both|occurs in"):
            catalog.classify(topics, notes)

    def test_associations(self):
        notes = {"one": Path("one.md"), "two": Path("docs/notes/two.md")}
        contents = {notes["one"]: "See [code](two.py) and run helper_tests.",
                    notes["two"]: "See also manual.cpp."}
        assets = {Path(p) for p in ("two.py", "test_two.py", "two_test.py",
                                    "helper.py", "helper_tests.py", "manual.cpp",
                                    "two_audit.py", "results/two.json", "unused.py")}
        related, missing = catalog.associate(notes, contents, assets, {"one": "manual"})
        self.assertEqual(missing, [Path("unused.py")])
        self.assertEqual([p.name for p in related["one"]],
                         ["helper.py", "helper_tests.py", "manual.cpp"])
        self.assertEqual(set(related["two"]), assets - set(related["one"] + missing))

    def test_relative_paths_and_math(self):
        note = Path("docs/notes/pulses/example.md")
        contents = {note: "[code](../../../path.py#anchor) and [z](1+x)",
                    Path("docs/topics/test.md"): catalog.link(note, "example")}
        with tempfile.TemporaryDirectory() as tmp:
            errors = list(catalog.broken_links(contents, Path(tmp)))
        self.assertEqual(errors, [f"Missing link in {note} to ../../../path.py"])

    def test_section_references(self):
        contents = {Path("first.md"): "[valid](second.md#3-next-step-1) [old](second.md#3-next)",
                    Path("second.md"): "## 3. Next step\n## 3. [Next step](#3-next-step)"}
        self.assertEqual(list(catalog.broken_links(contents)),
                         ["Missing section in first.md linking to second.md#3-next"])

    def test_refresh_and_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            docs = root / "docs"
            docs.mkdir()
            (docs / "topics.toml").write_text('[packed]\ntitle="Packed"\nnotes="counting-results"')
            files = {Path("README.md"), Path("docs/README.md"), Path("counting-results.md")}
            for name in files:
                (root / name).write_text("# Example")
            output = io.StringIO()
            with (patch.object(catalog, "PROJECT", root), patch.object(catalog, "DOCS", docs),
                  patch.object(catalog, "tracked", return_value=files), redirect_stdout(output)):
                with patch.object(sys, "argv", ["catalog.py", "--write"]):
                    self.assertEqual(catalog.main(), 0)
                with patch.object(sys, "argv", ["catalog.py", "--check"]):
                    self.assertEqual(catalog.main(), 0)
                    (root / "counting-results.md").write_text("# Different")
                    self.assertEqual(catalog.main(), 1)
                    self.assertIn("Stale page", output.getvalue())
                    self.assertIn("Example", (docs / "topics/packed.md").read_text())
