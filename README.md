# Research projects

Small investigations live directly in this repository. Selected projects that
grow into useful standalone work are kept in their own repositories and linked
here as Git submodules.

This workflow is adapted from [simonw/research](https://github.com/simonw/research)
and the approach described in [Code research projects with async coding agents
like Claude Code and Codex](https://simonwillison.net/2025/Nov/6/async-code-research/).

Reports are generally produced with the help of an LLM. A report containing
`<!-- not-ai-generated -->` was written by a human.

_Times shown are in UTC._

<!-- BEGIN PROJECT INDEX -->
## 1 research project

### [Snaperz P=12](https://github.com/Glinte/snaperz-p12) (2026-09-11 04:10 UTC · standalone repository)

_Summary pending._
<!-- END PROJECT INDEX -->

## Clone

Clone the complete workspace, including selected standalone projects, with:

```sh
git clone --recurse-submodules https://github.com/Glinte/research.git
```

For an existing clone, initialize them with:

```sh
git submodule update --init --recursive
```

## Updating the index

The project index and its LLM-written summaries are updated automatically after
changes land on `main`. Summaries are cached in `.summaries/`; delete a project's
cached file to regenerate it on the next run.

Automatic generation requires an `OPENAI_API_KEY` Actions secret. The optional
`SUMMARY_CMD` repository variable selects another command or model; it defaults
to `llm -s`.

Run the update locally with:

```sh
uv run --with-requirements requirements.txt python scripts/update_index.py
```

The summarizer can be changed with `SUMMARY_CMD`. It must read a project README
from standard input and accept the summary prompt as its final argument:

```sh
SUMMARY_CMD="llm -m gpt-5-mini -s" \
  uv run --with-requirements requirements.txt python scripts/update_index.py
```

## Publishing

GitHub Actions publishes the generated index and project files to
<https://glinte.github.io/research/>.
