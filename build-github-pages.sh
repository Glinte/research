#!/usr/bin/env bash
set -euo pipefail

site_dir="_site"

bash ./run-github-pages-hooks.sh

rm -rf "$site_dir"
mkdir -p "$site_dir"

rsync -a ./ "$site_dir"/ \
  --exclude .git \
  --exclude .github/ \
  --exclude .summaries/ \
  --exclude "$site_dir"/ \
  --exclude scripts/ \
  --exclude tests/ \
  --exclude __pycache__/ \
  --exclude .pytest_cache/ \
  --exclude AGENTS.md \
  --exclude requirements.txt \
  --exclude build-github-pages.sh \
  --exclude run-github-pages-hooks.sh \
  --exclude render-readme-index.py

python3 render-readme-index.py README.md "$site_dir/index.html"
touch "$site_dir/.nojekyll"
