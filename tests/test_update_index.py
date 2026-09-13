from __future__ import annotations

import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock


MODULE_PATH = Path(__file__).parents[1] / "scripts" / "update_index.py"
SPEC = importlib.util.spec_from_file_location("update_index", MODULE_PATH)
assert SPEC and SPEC.loader
update_index = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = update_index
SPEC.loader.exec_module(update_index)

RENDER_MODULE_PATH = Path(__file__).parents[1] / "render-readme-index.py"
RENDER_SPEC = importlib.util.spec_from_file_location("render_readme_index", RENDER_MODULE_PATH)
assert RENDER_SPEC and RENDER_SPEC.loader
render_readme_index = importlib.util.module_from_spec(RENDER_SPEC)
sys.modules[RENDER_SPEC.name] = render_readme_index
RENDER_SPEC.loader.exec_module(render_readme_index)


class UpdateIndexTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        subprocess.run(["git", "init", "-b", "main"], cwd=self.root, check=True, capture_output=True)
        subprocess.run(
            ["git", "remote", "add", "origin", "git@github.com:Glinte/research.git"],
            cwd=self.root,
            check=True,
        )

    def tearDown(self) -> None:
        self.tempdir.cleanup()

    def test_discovers_inline_projects_and_submodules(self) -> None:
        inline = self.root / "small-test"
        inline.mkdir()
        (inline / "README.md").write_text("# Small test\n", encoding="utf-8")
        standalone = self.root / "standalone"
        standalone.mkdir()
        (standalone / "README.md").write_text("# Useful standalone\n", encoding="utf-8")
        (self.root / ".gitmodules").write_text(
            '[submodule "standalone"]\n'
            "\tpath = standalone\n"
            "\turl = git@github.com:Glinte/standalone.git\n",
            encoding="utf-8",
        )

        projects = {project.name: project for project in update_index.discover_projects(self.root)}

        self.assertEqual(set(projects), {"small-test", "standalone"})
        self.assertEqual(
            projects["small-test"].url,
            "https://github.com/Glinte/research/tree/main/small-test#readme",
        )
        self.assertEqual(projects["standalone"].url, "https://github.com/Glinte/standalone")
        self.assertTrue(projects["standalone"].is_submodule)

    def test_cached_summary_avoids_model_command(self) -> None:
        project_dir = self.root / "cached"
        project_dir.mkdir()
        (project_dir / "README.md").write_text("# Cached project\n", encoding="utf-8")
        cache_dir = self.root / ".summaries"
        cache_dir.mkdir()
        (cache_dir / "cached.md").write_text("Already summarized.\n", encoding="utf-8")
        project = update_index.discover_projects(self.root)[0]

        summary = update_index.project_summary(
            self.root, project, generate=True, command="command-that-must-not-run"
        )

        self.assertEqual(summary, "Already summarized.")

    def test_generated_summary_is_cached_in_parent_repository(self) -> None:
        project_dir = self.root / "standalone"
        project_dir.mkdir()
        (project_dir / "README.md").write_text("# Standalone\nDetails.\n", encoding="utf-8")
        project = update_index.Project(
            name="standalone",
            path=project_dir,
            title="Standalone",
            url="https://github.com/Glinte/standalone",
            created_at=update_index.datetime.now(update_index.timezone.utc),
            is_submodule=True,
        )

        with mock.patch.object(
            update_index.subprocess,
            "run",
            return_value=SimpleNamespace(returncode=0, stdout="A useful summary.\n", stderr=""),
        ) as run:
            summary = update_index.project_summary(
                self.root, project, generate=True, command="llm -s"
            )

        self.assertEqual(summary, "A useful summary.")
        self.assertEqual(
            (self.root / ".summaries" / "standalone.md").read_text(encoding="utf-8"),
            "A useful summary.\n",
        )
        self.assertFalse((project_dir / "_summary.md").exists())
        self.assertEqual(run.call_args.kwargs["input"], "# Standalone\nDetails.\n")

    def test_replace_index_requires_one_marker_pair(self) -> None:
        readme = "before\n<!-- BEGIN PROJECT INDEX -->\nold\n<!-- END PROJECT INDEX -->\nafter\n"

        result = update_index.replace_index(readme, "new")

        self.assertEqual(
            result,
            "before\n<!-- BEGIN PROJECT INDEX -->\nnew\n<!-- END PROJECT INDEX -->\nafter\n",
        )
        with self.assertRaises(RuntimeError):
            update_index.replace_index("no markers", "new")


class RenderReadmeTests(unittest.TestCase):
    def test_title_is_extracted_and_escaped(self) -> None:
        title = render_readme_index.title_from_markdown("# Research & experiments\n")
        page = render_readme_index.page_template(title, "<p>Body</p>")

        self.assertIn("<title>Research &amp; experiments</title>", page)
        self.assertIn("<p>Body</p>", page)


if __name__ == "__main__":
    unittest.main()
