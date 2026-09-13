#!/usr/bin/env bash
set -euo pipefail

scripts=()
for script in ./*/github-pages.sh; do
  if [[ -f "$script" ]]; then
    scripts+=("$script")
  fi
done

if (( ${#scripts[@]} == 0 )); then
  echo "No project GitHub Pages hooks found"
fi

for script in "${scripts[@]}"; do
  directory="$(dirname "$script")"
  echo "::group::${script#./}"
  (cd "$directory" && bash ./github-pages.sh)
  echo "::endgroup::"
done
