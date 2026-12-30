#!/usr/bin/env bash
set -euo pipefail

source ~/repos/basecamp/lib/basecamp_functions.sh

REPOS=(rna-seq)

REPO_DIR=~/repos/rna-seq
README_ORG="$REPO_DIR/rna-seq.org"
README_NODE=6bb1e360-3346-43ea-9865-a4abb96b7681
README_EXPORT=~/repos/html/scripts/emacs_export_header_to_markdown.py

save_in_emacs() {
  if command -v emacsclient >/dev/null 2>&1 && emacsclient -e "(progn t)" >/dev/null 2>&1; then
    emacsclient -e "(save-some-buffers t)" >/dev/null
  fi
}

update_exports() {
  pushd "$REPO_DIR" >/dev/null
  python3 "$README_EXPORT" --org_file "$README_ORG" --node_id "$README_NODE"
  popd >/dev/null
}

tangle_repo_org() {
  local repo=$1
  local org_file=~/repos/"$repo"/"$repo".org
  if [[ -f "$org_file" ]]; then
    tangle "$org_file" || { echo "tangle failed for $repo"; return 1; }
  fi
}

git_update_repo() {
  local repo=$1
  pushd ~/repos/"$repo" >/dev/null || return 1
  if ! output=$(git_wkflow_up 2>&1); then
    echo "$output"
  else
    echo -e "$(date)\n$output"
  fi
  popd >/dev/null
}

main() {
  save_in_emacs
  for repo in "${REPOS[@]}"; do
    tangle_repo_org "$repo" || true
  done
  update_exports
  save_in_emacs
  for repo in "${REPOS[@]}"; do
    git_update_repo "$repo" || true
  done
}

main "$@"
