#!/usr/bin/env python3
"""Generate the README project index and cache LLM-written summaries."""

from __future__ import annotations

import argparse
import configparser
import os
import re
import shlex
import subprocess
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path


INDEX_START = "<!-- BEGIN PROJECT INDEX -->"
INDEX_END = "<!-- END PROJECT INDEX -->"
SUMMARY_PROMPT = """Summarize this research project concisely. Write one paragraph of 3-5 sentences followed by an optional short bullet list for key findings. Vary the opening and do not start with 'This report' or 'This research'. Be specific, include useful Markdown links already present in the report, and do not use emoji. Return only the summary."""
IGNORED_DIRECTORIES = {".git", ".github", ".summaries", "_site", "scripts", "tests"}


@dataclass(frozen=True)
class Project:
    name: str
    path: Path
    title: str
    url: str
    created_at: datetime
    is_submodule: bool


def run_git(root: Path, *args: str) -> str | None:
    result = subprocess.run(
        ["git", *args], cwd=root, capture_output=True, text=True, check=False
    )
    if result.returncode != 0 or not result.stdout.strip():
        return None
    return result.stdout.strip()


def normalize_github_url(url: str) -> str:
    if url.startswith("git@github.com:"):
        url = "https://github.com/" + url.removeprefix("git@github.com:")
    return url.removesuffix(".git")


def submodules(root: Path) -> dict[str, str]:
    modules_file = root / ".gitmodules"
    if not modules_file.exists():
        return {}

    parser = configparser.ConfigParser()
    parser.read(modules_file, encoding="utf-8")
    modules = {}
    for section in parser.sections():
        if not section.startswith("submodule "):
            continue
        path = parser.get(section, "path")
        modules[path] = normalize_github_url(parser.get(section, "url"))
    return modules


def read_title(readme: Path, fallback: str) -> str:
    if readme.exists():
        for line in readme.read_text(encoding="utf-8").splitlines():
            if line.startswith("# "):
                return line[2:].strip()
    return fallback


def project_date(root: Path, project_path: Path, is_submodule: bool) -> datetime:
    history_path = str(project_path if is_submodule else project_path / "README.md")
    output = run_git(root, "log", "--follow", "--format=%aI", "--reverse", "--", history_path)
    if output:
        return datetime.fromisoformat(output.splitlines()[0].replace("Z", "+00:00"))

    fallback = project_path / "README.md"
    if not fallback.exists():
        fallback = project_path
    return datetime.fromtimestamp(fallback.stat().st_mtime, tz=timezone.utc)


def repository_url(root: Path) -> str:
    override = os.environ.get("GITHUB_REPOSITORY")
    if override:
        return f"https://github.com/{override}"
    origin = run_git(root, "remote", "get-url", "origin")
    return normalize_github_url(origin) if origin else "https://github.com/Glinte/research"


def discover_projects(root: Path) -> list[Project]:
    module_urls = submodules(root)
    candidates = {
        path.name: path
        for path in root.iterdir()
        if path.is_dir()
        and path.name not in IGNORED_DIRECTORIES
        and not path.name.startswith(".")
        and (path / "README.md").exists()
    }
    for module_path in module_urls:
        path = root / module_path
        if path.parent == root:
            candidates[path.name] = path

    base_url = repository_url(root)
    branch = os.environ.get("GITHUB_DEFAULT_BRANCH", "main")
    projects = []
    for name, path in candidates.items():
        readme = path / "README.md"
        is_submodule = name in module_urls
        url = module_urls[name] if is_submodule else f"{base_url}/tree/{branch}/{name}#readme"
        projects.append(
            Project(
                name=name,
                path=path,
                title=read_title(readme, name),
                url=url,
                created_at=project_date(root, path, is_submodule),
                is_submodule=is_submodule,
            )
        )
    return sorted(projects, key=lambda item: item.created_at, reverse=True)


def generate_summary(project: Project, command: str) -> str:
    readme = project.path / "README.md"
    if not readme.exists():
        raise RuntimeError(
            f"{project.name} has no README.md; initialize its submodule before generating"
        )
    result = subprocess.run(
        [*shlex.split(command), SUMMARY_PROMPT],
        input=readme.read_text(encoding="utf-8"),
        capture_output=True,
        text=True,
        timeout=180,
        check=False,
    )
    if result.returncode != 0:
        detail = result.stderr.strip() or "no error output"
        raise RuntimeError(f"summary command failed for {project.name}: {detail}")
    summary = result.stdout.strip()
    if not summary:
        raise RuntimeError(f"summary command returned no output for {project.name}")
    return summary


def project_summary(
    root: Path, project: Project, *, generate: bool, command: str
) -> str:
    cache = root / ".summaries" / f"{project.name}.md"
    if cache.exists() and cache.read_text(encoding="utf-8").strip():
        return cache.read_text(encoding="utf-8").strip()
    if not generate:
        return "_Summary pending._"

    summary = generate_summary(project, command)
    cache.parent.mkdir(exist_ok=True)
    cache.write_text(summary + "\n", encoding="utf-8")
    return summary


def render_index(root: Path, *, generate: bool, command: str) -> str:
    projects = discover_projects(root)
    noun = "project" if len(projects) == 1 else "projects"
    lines = [f"## {len(projects)} research {noun}", ""]
    for project in projects:
        timestamp = project.created_at.astimezone(timezone.utc).strftime("%Y-%m-%d %H:%M")
        kind = " · standalone repository" if project.is_submodule else ""
        lines.extend(
            [
                f"### [{project.title}]({project.url}) ({timestamp} UTC{kind})",
                "",
                project_summary(root, project, generate=generate, command=command),
                "",
            ]
        )
    return "\n".join(lines).rstrip()


def replace_index(readme: str, index: str) -> str:
    pattern = re.compile(
        rf"{re.escape(INDEX_START)}.*?{re.escape(INDEX_END)}", re.DOTALL
    )
    replacement = f"{INDEX_START}\n{index}\n{INDEX_END}"
    updated, count = pattern.subn(replacement, readme)
    if count != 1:
        raise RuntimeError("README.md must contain exactly one project index marker pair")
    return updated


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--no-generate",
        action="store_true",
        help="update the index without generating missing summaries",
    )
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    readme_path = root / "README.md"
    index = render_index(
        root,
        generate=not args.no_generate,
        command=os.environ.get("SUMMARY_CMD") or "llm -s",
    )
    readme_path.write_text(
        replace_index(readme_path.read_text(encoding="utf-8"), index),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
