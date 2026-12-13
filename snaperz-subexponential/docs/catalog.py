"""Build the topic guide from tracked notes, programs and saved outputs."""

import argparse
import os
import re
import subprocess
import tomllib
from collections import defaultdict
from fnmatch import fnmatchcase
from pathlib import Path

DOCS = Path(__file__).resolve().parent
PROJECT = DOCS.parent
PAGES = Path("docs/topics")
# Match the repository's inline local links. Exclude expressions like [z](1+x).
LINK = re.compile(r"\]\(([^\s)#]+(?:/|\.[a-z][a-z0-9]*))?(?:#([^\s)]+))?\)")
MENTION = re.compile(
    r"(?<![\w.-])(?:[\w.-]+\.(?:py|cpp|h|csv|jsonl?|txt)"
    r"|test_\w+|\w+_(?:test|tests|audit))\b"
)


def tracked():
    names = subprocess.check_output(["git", "ls-files", "-z"], cwd=PROJECT)
    return {Path(name.decode()) for name in names.split(b"\0") if name}


def is_note(path):
    return (path.suffix == ".md" and path.name != "README.md"
            and (path.parent == Path(".") or path.is_relative_to("docs/notes")))


def is_asset(path):
    if path.parent == Path("."):
        return path.suffix in {".py", ".cpp", ".h", ".csv"}
    return path.parts[0] in {"results", "certificates", "data"} and path.suffix != ".md"


def stem(path):
    """Match a paper to its implementation, tests, audit and data."""
    name = path.stem
    if path.suffix == ".py":
        name = re.sub(r"^test_|_(?:tests?|audit)$", "", name)
    elif path.suffix in {".json", ".jsonl", ".csv"}:
        name = re.sub(r"^(round\d+)-.*", r"\1", name)
    return name.replace("_", "-")


def classify(topics, notes):
    grouped, seen = {}, {}
    for slug, topic in topics.items():
        page = {}
        for pattern in topic["notes"].split():
            matches = sorted(name for name in notes if fnmatchcase(name, pattern))
            if not matches:
                raise ValueError(f"{slug} has an unused pattern {pattern}")
            for name in matches:
                if seen.setdefault(name, slug) != slug:
                    raise ValueError(f"{name} occurs in {seen[name]} and {slug}")
                page[name] = notes[name]
        grouped[slug] = page
    return grouped, sorted(notes.keys() - seen.keys())


def associate(notes, contents, assets, aliases):
    """Prefer a declared association, then a matching stem, then citations."""
    owner = {stem(path): name for name, path in notes.items()}
    files = {path.name: path for path in assets}
    if len(files) != len(assets):
        raise ValueError("Two files share a basename. Use distinct names for citations.")
    if len(owner) != len(notes):
        raise ValueError("Two note stems match after replacing underscores with hyphens.")
    references = defaultdict(set)
    families = defaultdict(set)
    for name, path in notes.items():
        for match in MENTION.finditer(contents[path]):
            token = match.group()
            item = files.get(token) or files.get(token + ".py")
            if item:
                references[item].add(name)
                families[stem(item)].add(name)
    known = {stem(f) for f in assets}
    for name, keys in aliases.items():
        if name not in notes:
            raise ValueError(f"Unknown note in aliases {name}")
        for key in keys.split():
            if key not in known:
                raise ValueError(f"{name} has an unused alias {key}")
            if key in owner:
                raise ValueError(f"{key} already belongs to {owner[key]}")
            owner[key] = name
    related, missing = defaultdict(list), []
    for path in sorted(assets):
        key = stem(path)
        matches = [owner[key]] if key in owner else references[path] or families[key]
        if not matches:
            missing.append(path)
        for name in matches:
            related[name].append(path)
    return related, missing


def link(path, label):
    return f"[{label}]({os.path.relpath(path, PAGES)})"


def file_links(paths):
    """Group tests, audit scripts and stored output separately from programs."""
    sections = defaultdict(list)
    for path in paths:
        if path.name.startswith("test_") or path.stem.endswith(("_test", "_tests")):
            section = "Tests"
        elif "audit" in path.stem.split("_"):
            section = "Audit"
        elif path.suffix in {".py", ".cpp", ".h"}:
            section = "Code"
        else:
            section = "Data"
        sections[section].append(link(path, f"`{path.name}`"))
    return [f"- {label} · " + ", ".join(sections[label])
            for label in ("Code", "Tests", "Audit", "Data") if label in sections]


def render(topics, grouped, related, contents):
    nav = "[Guide](../README.md) · [Current results](../../counting-results.md)"
    catalog = ["# Research topics", "", nav, "",
               "Each page groups notes with related source files, checks and saved data.",
               "Run commands from the [project directory](../../README.md).", "",
               "| Topic | Notes | Start here |", "| --- | ---: | --- |"]
    pages = {}
    for slug, notes in grouped.items():
        title = topics[slug]["title"]
        labels = {path: contents[path].splitlines()[0].removeprefix("# ")
                  for path in notes.values()}
        start = next(iter(notes.values()))
        catalog.append(f"| [{title}]({slug}.md) | {len(notes)} | "
                       f"{link(start, labels[start])} |")
        page = [f"# {title}", "", f"[All topics](README.md) · {nav}"]
        for name, path in notes.items():
            files = file_links(related[name])
            page.extend(["", "## " + link(path, labels[path])])
            if files:
                page.extend(["", *files])
        pages[PAGES / f"{slug}.md"] = "\n".join(page) + "\n"
    pages[PAGES / "README.md"] = "\n".join(catalog) + "\n"
    return pages


def headings(content):
    """Local section identifiers for the ATX headings used in these notes."""
    seen = set()
    for title in re.findall(r"^#{1,6} +(.+)$", content, re.MULTILINE):
        title = re.sub(r"\[(.*?)\]\(.*?\)", r"\1", title.strip())
        slug = re.sub(r"[^\w -]", "", title.lower()).replace(" ", "-")
        name = slug
        i = 1
        while name in seen:
            name = f"{slug}-{i}"
            i += 1
        seen.add(name)
    return seen


def broken_links(contents, root=PROJECT):
    identifiers = {}
    for path, content in contents.items():
        for match in LINK.finditer(content):
            target, anchor = match.groups()
            if not target:
                target = path.name
            if ":" in target:
                continue
            resolved = Path(os.path.normpath(path.parent / target))
            if resolved not in contents and not (root / resolved).exists():
                yield f"Missing link in {path} to {target}"
            elif anchor and resolved in contents:
                if resolved not in identifiers:
                    identifiers[resolved] = headings(contents[resolved])
                if anchor not in identifiers[resolved]:
                    yield f"Missing section in {path} linking to {target}#{anchor}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="check the guide (default)")
    mode.add_argument("--write", action="store_true", help="refresh the topic pages")
    args = parser.parse_args()
    settings = tomllib.loads((DOCS / "topics.toml").read_text())
    aliases = settings.pop("aliases", {})
    paths = tracked()
    contents = {p: (PROJECT / p).read_text() for p in paths
                if p.suffix == ".md" and (PROJECT / p).is_file() and p.parent != PAGES}
    notes = {p.stem: p for p in contents if is_note(p)}
    if len(notes) != sum(map(is_note, contents)):
        parser.error("Two notes share a filename")
    assets = {p for p in paths if is_asset(p) and (PROJECT / p).is_file()}
    try:
        grouped, missing_notes = classify(settings, notes)
        related, missing_assets = associate(notes, contents, assets, aliases)
    except ValueError as error:
        parser.error(str(error))
    errors = [f"Unassigned note {notes[name]}" for name in missing_notes]
    errors.extend(f"Unassigned file {path}" for path in missing_assets)
    if not errors:
        pages = render(settings, grouped, related, contents)
        if args.write:
            (PROJECT / PAGES).mkdir(exist_ok=True)
        for path, expected in pages.items():
            target = PROJECT / path
            if target.is_file() and target.read_text() == expected:
                continue
            if args.write:
                target.write_text(expected)
                print(f"Wrote {path}")
            else:
                errors.append(f"Stale page {path}")
        for path in paths - pages.keys():
            if path.parent == PAGES and path.suffix == ".md" and (PROJECT / path).exists():
                errors.append(f"Obsolete page {path}")
        errors.extend(broken_links(contents | pages, PROJECT))
    for error in sorted(errors):
        print(error)
    print(f"{len(notes)} notes, {len(assets)} related files, "
          f"{len(grouped)} topics, {len(errors)} issues")
    return int(bool(errors))


if __name__ == "__main__":
    raise SystemExit(main())
