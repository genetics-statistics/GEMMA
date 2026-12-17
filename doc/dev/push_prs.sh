#!/usr/bin/env bash
# Push branches prepared by Claude Code and open their pull requests.
#
# Only needed if `git push` / `gh` do not work inside the YCRC Claude module.
# Run from the repository root in a normal shell on the Bouchet login node (not inside
# Claude), where your GitHub credentials are available:
#
#     module load miniconda
#     conda activate ~/project_pi_xz735/xz735/claude_work/gemma/envs/gemma-dev
#     gh auth login && gh auth setup-git     # first time only (HTTPS pushes use gh)
#     cd ~/project_pi_xz735/xz735/claude_work/gemma/GEMMA
#     bash doc/dev/push_prs.sh --dry-run     # show what would happen
#     bash doc/dev/push_prs.sh               # push and open PRs
#
# Each file in pr-queue/*.md describes one PR:
#     line 1: branch: <branch name>
#     line 2: title: <PR title>
#     line 3: labels: <comma-separated labels, may be empty>
#     line 4: (blank)
#     line 5+: PR body (markdown)
# Processed files are moved to pr-queue/done/.

set -euo pipefail

DRY_RUN=0
[[ "${1:-}" == "--dry-run" ]] && DRY_RUN=1

QUEUE=pr-queue
BASE=master
mkdir -p "$QUEUE/done"

shopt -s nullglob
files=("$QUEUE"/*.md)
if [[ ${#files[@]} -eq 0 ]]; then
  echo "No PRs queued in $QUEUE/."
  exit 0
fi

for f in "${files[@]}"; do
  branch=$(sed -n '1s/^branch: *//p' "$f")
  title=$(sed -n '2s/^title: *//p' "$f")
  labels=$(sed -n '3s/^labels: *//p' "$f")

  if [[ -z "$branch" || -z "$title" ]]; then
    echo "SKIP $f: missing 'branch:' or 'title:' line" >&2
    continue
  fi
  if ! git rev-parse --verify --quiet "refs/heads/$branch" >/dev/null; then
    echo "SKIP $f: local branch '$branch' not found" >&2
    continue
  fi

  echo "==> $branch: $title"
  if [[ $DRY_RUN -eq 1 ]]; then
    echo "    would push '$branch' and open PR against $BASE (labels: ${labels:-none})"
    continue
  fi

  git push -u origin "$branch"

  if gh pr view "$branch" >/dev/null 2>&1; then
    echo "    PR already exists; branch updated."
  else
    body=$(mktemp)
    tail -n +5 "$f" > "$body"
    args=(--base "$BASE" --head "$branch" --title "$title" --body-file "$body")
    if [[ -n "$labels" ]]; then
      IFS=',' read -ra label_list <<< "$labels"
      for l in "${label_list[@]}"; do
        l=$(echo "$l" | xargs)              # trim spaces
        [[ -z "$l" ]] && continue
        gh label create "$l" >/dev/null 2>&1 || true   # create if missing
        args+=(--label "$l")
      done
    fi
    gh pr create "${args[@]}"
    rm -f "$body"
  fi
  mv "$f" "$QUEUE/done/"
done
