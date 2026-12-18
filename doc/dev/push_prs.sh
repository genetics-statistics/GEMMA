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
# Each file in pr-queue/*.md describes one PR (files are processed in name order, so a
# stacked PR's base is pushed before it):
#     line 1: branch: <branch name>
#     line 2: title: <PR title>
#     line 3: labels: <comma-separated labels, may be empty>
#     line 4: base: <base branch>       (optional; default master)
#     then a blank line, then the PR body (markdown)
# A branch that already exists on GitHub is updated with --force-with-lease (it refuses
# if the remote branch changed since it was last fetched). An existing PR gets its base
# updated if it differs, its body replaced by the queue file's body, and the queue
# file's labels added. Processed files are moved to pr-queue/done/.

set -euo pipefail

DRY_RUN=0
[[ "${1:-}" == "--dry-run" ]] && DRY_RUN=1

QUEUE=pr-queue
DEFAULT_BASE=master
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
  base=$(sed -n '4s/^base: *//p' "$f")
  base=${base:-$DEFAULT_BASE}
  # body: everything after the first blank line
  body_start=$(awk 'NF == 0 { print NR + 1; exit }' "$f")

  if [[ -z "$branch" || -z "$title" || -z "$body_start" ]]; then
    echo "SKIP $f: missing 'branch:' or 'title:' line, or no blank line before the body" >&2
    continue
  fi
  if ! git rev-parse --verify --quiet "refs/heads/$branch" >/dev/null; then
    echo "SKIP $f: local branch '$branch' not found" >&2
    continue
  fi

  remote_sha=$(git ls-remote --heads origin "refs/heads/$branch" | cut -f1)
  echo "==> $branch -> $base: $title"
  if [[ $DRY_RUN -eq 1 ]]; then
    if [[ -n "$remote_sha" ]]; then
      echo "    would update existing remote branch with --force-with-lease (remote ${remote_sha:0:7})"
    else
      echo "    would push new branch"
    fi
    echo "    would open PR against $base, or update the existing PR's body/base (labels: ${labels:-none})"
    continue
  fi

  if [[ -n "$remote_sha" ]]; then
    # lease against what we last fetched; fetch first if there is no tracking ref yet
    if ! git rev-parse --verify --quiet "refs/remotes/origin/$branch" >/dev/null; then
      git fetch origin "refs/heads/$branch:refs/remotes/origin/$branch"
    fi
    git push --force-with-lease="refs/heads/$branch:refs/remotes/origin/$branch" \
      -u origin "$branch"
  else
    git push -u origin "$branch"
  fi

  if [[ "$base" != "$DEFAULT_BASE" ]] && [[ -z "$(git ls-remote --heads origin "refs/heads/$base")" ]]; then
    echo "    base '$base' is not on GitHub (merged and deleted?); PR not created, file kept" >&2
    continue
  fi

  body=$(mktemp)
  tail -n +"$body_start" "$f" > "$body"
  label_args=()
  if [[ -n "$labels" ]]; then
    IFS=',' read -ra label_list <<< "$labels"
    for l in "${label_list[@]}"; do
      l=$(echo "$l" | xargs)              # trim spaces
      [[ -z "$l" ]] && continue
      gh label create "$l" >/dev/null 2>&1 || true   # create if missing
      label_args+=(--label "$l")
    done
  fi
  if gh pr view "$branch" >/dev/null 2>&1; then
    current=$(gh pr view "$branch" --json baseRefName -q .baseRefName)
    edit=(--body-file "$body")
    for ((k = 1; k < ${#label_args[@]}; k += 2)); do edit+=(--add-label "${label_args[k]}"); done
    if [[ "$current" != "$base" ]]; then
      edit+=(--base "$base")
      echo "    PR already exists; branch updated, base changed $current -> $base, body updated."
    else
      echo "    PR already exists; branch and body updated."
    fi
    gh pr edit "$branch" "${edit[@]}"
  else
    gh pr create --base "$base" --head "$branch" --title "$title" --body-file "$body" "${label_args[@]}"
  fi
  rm -f "$body"
  mv "$f" "$QUEUE/done/"
done
